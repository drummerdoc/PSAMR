"""Read-only access to AMReX plotfiles (HyperCLaw-V1.1), pure numpy.

Reads box by box, and only the components an expression needs, so the
finest level of a 3-D run never has to fit in memory at once.

Expressions are numpy expressions over the plotfile's component names, for
example  "alpha1_rho1"  or  "alpha_1 < 0.02 and e1 < -160e3".
Also available in an expression:
  x, y, z         cell-centre coordinates [m]
  i, j, k         cell indices on the cell's own level
  vol             cell volume (2 pi r dr dz for r-z plotfiles)
  derived PSAMR fields, when their inputs are in the plotfile:
    ke  = 0.5 |u|^2                          [J/kg]
    e1  = alpha1_rho1_E1/alpha1_rho1 - ke    [J/kg]
    e2  = alpha2_rho2_E2/alpha2_rho2 - ke    [J/kg]
    rho1 = alpha1_rho1/alpha_1,  rho2 = alpha2_rho2/(1 - alpha_1)
  functions: abs sqrt exp log log10 isfinite isnan minimum maximum where
  f("any name") for a component whose name is not a Python identifier.
'and', 'or', 'not' work elementwise.
"""
import ast
import mmap
import os
import re

import numpy as np

# --------------------------------------------------------------------------
# Expressions


_FUNCS = {
    'abs': np.abs, 'sqrt': np.sqrt, 'exp': np.exp, 'log': np.log,
    'log10': np.log10, 'isfinite': np.isfinite, 'isnan': np.isnan,
    'minimum': np.minimum, 'maximum': np.maximum, 'where': np.where,
}
_GEOM = {'x', 'y', 'z', 'i', 'j', 'k', 'vol'}

# derived name -> (inputs, function of a dict of arrays)
_VEL = ('x_velocity', 'y_velocity', 'z_velocity')


def _ke(F):
    return 0.5 * sum(F[c] ** 2 for c in _VEL if c in F)


_DERIVED = {
    'ke': (_VEL, _ke),
    'e1': (('alpha1_rho1_E1', 'alpha1_rho1') + _VEL,
           lambda F: F['alpha1_rho1_E1'] / F['alpha1_rho1'] - _ke(F)),
    'e2': (('alpha2_rho2_E2', 'alpha2_rho2') + _VEL,
           lambda F: F['alpha2_rho2_E2'] / F['alpha2_rho2'] - _ke(F)),
    'rho1': (('alpha1_rho1', 'alpha_1'), lambda F: F['alpha1_rho1'] / F['alpha_1']),
    'rho2': (('alpha2_rho2', 'alpha_1'), lambda F: F['alpha2_rho2'] / (1.0 - F['alpha_1'])),
}


class ExprError(ValueError):
    pass


class _Rewrite(ast.NodeTransformer):
    """and/or/not -> elementwise; f("name") -> a plain name lookup."""

    def visit_BoolOp(self, node):
        self.generic_visit(node)
        fn = 'logical_and' if isinstance(node.op, ast.And) else 'logical_or'
        out = node.values[0]
        for v in node.values[1:]:
            out = ast.Call(func=ast.Name(id='__' + fn, ctx=ast.Load()), args=[out, v], keywords=[])
        return out

    def visit_UnaryOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Not):
            return ast.Call(func=ast.Name(id='__logical_not', ctx=ast.Load()), args=[node.operand], keywords=[])
        return node

    def visit_Compare(self, node):
        # a < b < c  ->  (a < b) & (b < c), elementwise
        self.generic_visit(node)
        if len(node.ops) == 1:
            return node
        parts, left = [], node.left
        for op, right in zip(node.ops, node.comparators):
            parts.append(ast.Compare(left=left, ops=[op], comparators=[right]))
            left = right
        return self.visit_BoolOp(ast.BoolOp(op=ast.And(), values=parts))


_ALLOWED = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Compare, ast.Call, ast.Name,
            ast.Load, ast.Constant, ast.operator, ast.unaryop, ast.cmpop, ast.BoolOp,
            ast.boolop)


class Expr:
    """A checked expression and the plotfile components it needs."""

    def __init__(self, text, names):
        self.text = text
        try:
            tree = ast.parse(text, mode='eval')
        except SyntaxError as e:
            raise ExprError('cannot parse %r: %s' % (text, e.msg))
        # f("name") -> Name('name') before checking
        for node in ast.walk(tree):
            for field, val in ast.iter_fields(node):
                if isinstance(val, ast.Call) and isinstance(val.func, ast.Name) and val.func.id == 'f':
                    if len(val.args) != 1 or not isinstance(val.args[0], ast.Constant):
                        raise ExprError('f() takes one quoted component name')
                    setattr(node, field, ast.Name(id=val.args[0].value, ctx=ast.Load()))
        if isinstance(tree.body, ast.Call) and isinstance(tree.body.func, ast.Name) and tree.body.func.id == 'f':
            tree.body = ast.Name(id=tree.body.args[0].value, ctx=ast.Load())
        for node in ast.walk(tree):
            if not isinstance(node, _ALLOWED):
                raise ExprError('not allowed in an expression: %s' % type(node).__name__)
            if isinstance(node, ast.Call):
                if not (isinstance(node.func, ast.Name) and node.func.id in _FUNCS) or node.keywords:
                    raise ExprError('only these functions: %s' % ', '.join(sorted(_FUNCS)))
            if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float, bool)):
                raise ExprError('only numeric constants')
        used = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} - set(_FUNCS)
        comps, self.derived, self.geom = set(), [], set()
        for n in used:
            if n in names:
                comps.add(n)
            elif n in _GEOM:
                self.geom.add(n)
            elif n in _DERIVED:
                need = [c for c in _DERIVED[n][0] if c in names]
                missing = [c for c in _DERIVED[n][0] if c not in names and c not in _VEL]
                if missing:
                    raise ExprError('%s needs %s, not in this plotfile' % (n, ', '.join(missing)))
                comps.update(need)
                self.derived.append(n)
            else:
                raise ExprError('unknown name %r; components are: %s' % (n, ', '.join(names)))
        self.comps = sorted(comps)
        tree = ast.fix_missing_locations(_Rewrite().visit(tree))
        self._code = compile(tree, '<expr>', 'eval')

    def __call__(self, F):
        env = dict(F)
        for n in self.derived:
            with np.errstate(all='ignore'):
                env[n] = _DERIVED[n][1](F)
        env.update(_FUNCS)
        env['__logical_and'] = np.logical_and
        env['__logical_or'] = np.logical_or
        env['__logical_not'] = np.logical_not
        with np.errstate(all='ignore'):
            return eval(self._code, {'__builtins__': {}}, env)


# --------------------------------------------------------------------------
# Plotfile


def _box3(m_lo, m_hi):
    lo = [int(v) for v in m_lo.split(',')]
    hi = [int(v) for v in m_hi.split(',')]
    return tuple(lo + [0] * (3 - len(lo))), tuple(hi + [0] * (3 - len(hi)))


_BOX_RE = re.compile(r'\(\(([\-\d,]+)\) \(([\-\d,]+)\) \(([\d,]+)\)\)')


class Plotfile:
    def __init__(self, path):
        self.path = os.path.abspath(path.rstrip('/'))
        hfile = os.path.join(self.path, 'Header')
        if not os.path.isfile(hfile):
            raise FileNotFoundError('not a plotfile (no Header): %s' % self.path)
        h = open(hfile).read().split('\n')
        self.version = h[0].strip()
        nv = int(h[1])
        self.names = [s.strip() for s in h[2:2 + nv]]
        p = 2 + nv
        self.dim = int(h[p]); self.time = float(h[p + 1]); self.finest = int(h[p + 2])
        self.prob_lo = [float(v) for v in h[p + 3].split()]
        self.prob_hi = [float(v) for v in h[p + 4].split()]
        self.ref_ratio = [int(v) for v in h[p + 5].split()]
        self.domain = [_box3(m.group(1), m.group(2)) for m in _BOX_RE.finditer(h[p + 6])]
        self.steps = [int(v) for v in h[p + 7].split()]
        self.dx = [[float(v) for v in h[p + 8 + L].split()] for L in range(self.finest + 1)]
        q = p + 8 + self.finest + 1
        self.coord = int(h[q])
        self.dx3 = [d + [1.0] * (3 - len(d)) for d in self.dx]
        self.lo3 = self.prob_lo + [0.0] * (3 - len(self.prob_lo))
        self.levels = [self._cell_h(L) for L in range(self.finest + 1)]
        self._covered_cache = {}

    # -- layout ------------------------------------------------------------

    def _cell_h(self, L):
        d = os.path.join(self.path, 'Level_%d' % L)
        lines = open(os.path.join(d, 'Cell_H')).read().split('\n')
        boxes = []
        for ln in lines:
            m = _BOX_RE.fullmatch(ln.strip())
            if m:
                boxes.append(_box3(m.group(1), m.group(2)))
        fods = [(os.path.join(d, ln.split()[1]), int(ln.split()[2]))
                for ln in lines if ln.startswith('FabOnDisk:')]
        if len(fods) != len(boxes):
            raise ValueError('Cell_H of level %d: %d boxes, %d FabOnDisk' % (L, len(boxes), len(fods)))
        return list(zip(boxes, fods))

    def info(self):
        lev = []
        for L in range(self.finest + 1):
            bx = [b for b, _ in self.levels[L]]
            ncell = sum((hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1) for lo, hi in bx)
            dom = self.domain[L]
            dcell = (dom[1][0] - dom[0][0] + 1) * (dom[1][1] - dom[0][1] + 1) * (dom[1][2] - dom[0][2] + 1)
            lev.append({'level': L, 'boxes': len(bx), 'cells': ncell,
                        'fraction_of_domain': round(ncell / dcell, 6),
                        'domain': [list(dom[0][:self.dim]), list(dom[1][:self.dim])],
                        'dx': self.dx[L], 'step': self.steps[L] if L < len(self.steps) else None})
        return {'path': self.path, 'time': self.time, 'dim': self.dim,
                'coord_sys': {0: 'cartesian', 1: 'r-z', 2: 'spherical'}.get(self.coord, self.coord),
                'finest_level': self.finest, 'ref_ratio': self.ref_ratio,
                'prob_lo': self.prob_lo, 'prob_hi': self.prob_hi,
                'components': self.names, 'derived': [n for n in _DERIVED if self._has_derived(n)],
                'levels': lev}

    def _has_derived(self, n):
        return all(c in self.names for c in _DERIVED[n][0] if c not in _VEL)

    # -- data --------------------------------------------------------------

    def read_box(self, L, b, comps, _maps=None):
        """The named components of box b on level L, as arrays indexed [i, j, k]."""
        (lo, hi), (fname, off) = self.levels[L][b]
        maps = _maps if _maps is not None else {}
        if fname not in maps:
            maps.clear()
            with open(fname, 'rb') as fh:
                maps[fname] = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        mm = maps[fname]
        eol = mm.find(b'\n', off)
        hdr = mm[off:eol].decode()
        order = '>' if '(1 2 3 4 5 6 7 8)' in hdr else '<'
        if not hdr.replace(' ', '').startswith('FAB((8,'):
            raise ValueError('only 8-byte reals are supported: %s' % hdr)
        ncomp_fab = int(hdr.split()[-1])
        if ncomp_fab != len(self.names):
            raise ValueError('FAB holds %d components, Header names %d' % (ncomp_fab, len(self.names)))
        n = [hi[d] - lo[d] + 1 for d in range(3)]
        nc = n[0] * n[1] * n[2]
        q = eol + 1
        out = {}
        for c in comps:
            s = q + 8 * nc * self.names.index(c)
            a = np.frombuffer(mm, dtype=order + 'f8', count=nc, offset=s)
            out[c] = a.reshape(n[::-1]).transpose(2, 1, 0)
        return out

    def covered(self, L, b):
        """Boolean [i, j, k] mask of the cells of box b on level L under a level L+1 box."""
        key = (L, b)
        if key in self._covered_cache:
            return self._covered_cache[key]
        lo, hi = self.levels[L][b][0]
        n = [hi[d] - lo[d] + 1 for d in range(3)]
        m = np.zeros(n, dtype=bool)
        if L < self.finest:
            r = self.ref_ratio[L]
            rr = [r if d < self.dim else 1 for d in range(3)]
            if not hasattr(self, '_fine_arr'):
                self._fine_arr = {}
            if L not in self._fine_arr:
                fb = np.array([[fl[d] // rr[d] for d in range(3)] + [fh[d] // rr[d] for d in range(3)]
                               for (fl, fh), _ in self.levels[L + 1]])
                self._fine_arr[L] = fb
            fb = self._fine_arr[L]
            ov = np.all(fb[:, 0:3] <= np.array(hi), axis=1) & np.all(fb[:, 3:6] >= np.array(lo), axis=1)
            for row in fb[ov]:
                a = [max(row[d], lo[d]) - lo[d] for d in range(3)]
                z = [min(row[3 + d], hi[d]) - lo[d] + 1 for d in range(3)]
                m[a[0]:z[0], a[1]:z[1], a[2]:z[2]] = True
        if len(self._covered_cache) > 4096:
            self._covered_cache.clear()
        self._covered_cache[key] = m
        return m

    def geom(self, L, lo, hi, which):
        n = [hi[d] - lo[d] + 1 for d in range(3)]
        dx = self.dx3[L]
        out = {}
        idx = [np.arange(lo[d], hi[d] + 1).reshape([-1 if e == d else 1 for e in range(3)]) for d in range(3)]
        cen = [self.lo3[d] + (idx[d] + 0.5) * dx[d] for d in range(3)]
        for w, a in (('i', idx[0]), ('j', idx[1]), ('k', idx[2]), ('x', cen[0]), ('y', cen[1]), ('z', cen[2])):
            if w in which:
                out[w] = np.broadcast_to(a, n)
        if 'vol' in which:
            if self.coord == 1:
                out['vol'] = np.broadcast_to(2.0 * np.pi * np.abs(cen[0]) * dx[0] * dx[1], n)
            else:
                v = dx[0] * (dx[1] if self.dim > 1 else 1.0) * (dx[2] if self.dim > 2 else 1.0)
                out['vol'] = np.full(n, v)
        return out

    def boxes(self, comps, levels=None, composite=True, geom=(), region=None):
        """Yield (L, lo, hi, fields, valid) box by box.

        composite: valid excludes cells covered by the next finer level.
        region: (lo_xyz, hi_xyz) physical box; only cells whose centre lies in it are valid.
        """
        levels = range(self.finest + 1) if levels is None else levels
        geom = set(geom) | ({'x', 'y', 'z'} if region else set())
        for L in levels:
            maps = {}
            for b, ((lo, hi), _) in enumerate(self.levels[L]):
                if region is not None and not self._box_hits(L, lo, hi, region):
                    continue
                F = self.read_box(L, b, comps, maps)
                F.update(self.geom(L, lo, hi, geom))
                valid = ~self.covered(L, b) if composite else np.ones([hi[d] - lo[d] + 1 for d in range(3)], bool)
                if region is not None:
                    for d, c in enumerate('xyz'[:self.dim]):
                        valid &= (F[c] >= region[0][d]) & (F[c] <= region[1][d])
                yield L, lo, hi, F, valid

    def _box_hits(self, L, lo, hi, region):
        for d in range(self.dim):
            blo = self.lo3[d] + lo[d] * self.dx3[L][d]
            bhi = self.lo3[d] + (hi[d] + 1) * self.dx3[L][d]
            if bhi < region[0][d] or blo > region[1][d]:
                return False
        return True

    def locate(self, L, i, j, k):
        for b, ((lo, hi), _) in enumerate(self.levels[L]):
            if lo[0] <= i <= hi[0] and lo[1] <= j <= hi[1] and lo[2] <= k <= hi[2]:
                return b
        return None

    def index_of(self, L, point):
        p = list(point) + [0.0] * (3 - len(point))
        return tuple(int(np.floor((p[d] - self.lo3[d]) / self.dx3[L][d])) if d < self.dim else 0 for d in range(3))
