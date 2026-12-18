"""The analyses behind the MCP tools.  Each returns a JSON-ready dict.

Kept apart from the server so they can be run and tested from plain Python:
    from ops import stats; stats('plt00100', 'Temp', where='alpha_1 > 0.02')
"""
import fnmatch
import glob
import math
import os
import re

import numpy as np

from plotfile import Expr, Plotfile

# --------------------------------------------------------------------------
# helpers


def _num(v):
    """A float or int fit for JSON (NaN and inf as strings)."""
    if isinstance(v, (np.integer, int)):
        return int(v)
    v = float(v)
    if math.isnan(v):
        return 'nan'
    if math.isinf(v):
        return 'inf' if v > 0 else '-inf'
    return v


def _cell_rec(P, L, i, j, k):
    c = [P.lo3[d] + (idx + 0.5) * P.dx3[L][d] for d, idx in enumerate((i, j, k))]
    rec = {'level': int(L), 'ijk': [int(i), int(j), int(k)][:P.dim], 'xyz': [round(v, 9) for v in c[:P.dim]]}
    if L > 0:
        r = 1
        for l in range(L):
            r *= P.ref_ratio[l]
        rec['level0_parent'] = [int(i) // r, int(j) // r, int(k) // r][:P.dim]
    return rec


def _levels(P, level):
    """level None -> composite over all levels; an int -> that level, every cell."""
    if level is None:
        return None, True
    if level < 0 or level > P.finest:
        raise ValueError('level %d not in 0..%d' % (level, P.finest))
    return [level], False


def _region(P, region):
    if region is None:
        return None
    lo, hi = region.get('lo'), region.get('hi')
    if lo is None or hi is None or len(lo) != P.dim or len(hi) != P.dim:
        raise ValueError('region needs lo and hi with %d coordinates each' % P.dim)
    return (list(lo), list(hi))


def _prep(P, exprs, where, region):
    E = [Expr(e, P.names) for e in exprs]
    W = Expr(where, P.names) if where else None
    comps = sorted(set().union(*[e.comps for e in E], W.comps if W else []))
    geom = set().union(*[e.geom for e in E], W.geom if W else set())
    return E, W, comps, geom


def _arr(v, shape):
    v = np.asarray(v)
    return np.broadcast_to(v, shape) if v.shape != tuple(shape) else v


# --------------------------------------------------------------------------
# tools


def list_plotfiles(directory, pattern='plt*', recursive=False, limit=200):
    directory = os.path.abspath(os.path.expanduser(directory))
    if recursive:
        cands = []
        for root, dirs, _ in os.walk(directory):
            for d in dirs:
                if fnmatch.fnmatch(d, pattern):
                    cands.append(os.path.join(root, d))
            dirs[:] = [d for d in dirs if not d.startswith('Level_')]
    else:
        cands = [p for p in glob.glob(os.path.join(directory, pattern)) if os.path.isdir(p)]
    out = []
    for p in cands:
        h = os.path.join(p, 'Header')
        if not os.path.isfile(h):
            continue
        try:
            lines = open(h).read(4096).split('\n')
            nv = int(lines[1])
            out.append({'path': p, 'name': os.path.relpath(p, directory), 'time': float(lines[3 + nv]),
                        'dim': int(lines[2 + nv]), 'finest_level': int(lines[4 + nv]),
                        'step': int(lines[9 + nv].split()[0])})
        except (ValueError, IndexError):
            out.append({'path': p, 'name': os.path.relpath(p, directory), 'error': 'unreadable Header'})
    out.sort(key=lambda r: (r.get('time', -1), r['name']))
    return {'directory': directory, 'count': len(out), 'shown': min(len(out), limit), 'plotfiles': out[:limit]}


def info(path):
    return Plotfile(path).info()


def stats(path, expr, where=None, level=None, region=None):
    P = Plotfile(path)
    levels, composite = _levels(P, level)
    (E,), W, comps, geom = _prep(P, [expr], where, region)
    geom = geom | {'vol'}
    per = {}
    for L, lo, hi, F, valid in P.boxes(comps, levels, composite, geom, _region(P, region)):
        shape = valid.shape
        v = _arr(E(F), shape).astype(float)
        m = valid & _arr(W(F), shape).astype(bool) if W else valid
        if not m.any():
            continue
        s = per.setdefault(L, {'count': 0, 'nonfinite': 0, 'sum': 0.0, 'vsum': 0.0, 'vol': 0.0,
                               'min': (np.inf, None), 'max': (-np.inf, None)})
        vm = v[m]
        fin = np.isfinite(vm)
        s['count'] += int(m.sum())
        s['nonfinite'] += int((~fin).sum())
        if not fin.any():
            continue
        idx = np.argwhere(m)[fin]
        vf = vm[fin]
        vol = _arr(F['vol'], shape)[m][fin]
        s['sum'] += float(vf.sum()); s['vsum'] += float((vf * vol).sum()); s['vol'] += float(vol.sum())
        a, b = int(np.argmin(vf)), int(np.argmax(vf))
        if vf[a] < s['min'][0]:
            s['min'] = (float(vf[a]), (L,) + tuple(int(idx[a][d]) + lo[d] for d in range(3)))
        if vf[b] > s['max'][0]:
            s['max'] = (float(vf[b]), (L,) + tuple(int(idx[b][d]) + lo[d] for d in range(3)))

    def fin(s):
        n = s['count'] - s['nonfinite']
        r = {'count': s['count'], 'nonfinite': s['nonfinite']}
        if n:
            r.update({'min': _num(s['min'][0]), 'min_at': _cell_rec(P, *s['min'][1]),
                      'max': _num(s['max'][0]), 'max_at': _cell_rec(P, *s['max'][1]),
                      'mean': _num(s['sum'] / n), 'volume_mean': _num(s['vsum'] / s['vol']) if s['vol'] else None})
        return r

    out = {'path': P.path, 'time': P.time, 'expr': expr, 'where': where,
           'scope': 'composite (each place from the finest level covering it)' if composite else 'level %d, every cell' % level,
           'levels': {str(L): fin(s) for L, s in sorted(per.items())}}
    if per:
        tot = {'count': 0, 'nonfinite': 0, 'sum': 0.0, 'vsum': 0.0, 'vol': 0.0,
               'min': (np.inf, None), 'max': (-np.inf, None)}
        for s in per.values():
            for kk in ('count', 'nonfinite', 'sum', 'vsum', 'vol'):
                tot[kk] += s[kk]
            if s['min'][1] and s['min'][0] < tot['min'][0]:
                tot['min'] = s['min']
            if s['max'][1] and s['max'][0] > tot['max'][0]:
                tot['max'] = s['max']
        out['all'] = fin(tot)
    else:
        out['all'] = {'count': 0}
    return out


def integrate(path, expr, where=None, level=None, region=None):
    P = Plotfile(path)
    levels, composite = _levels(P, level)
    (E,), W, comps, geom = _prep(P, [expr], where, region)
    tot, per, cells, nonfin = 0.0, {}, 0, 0
    for L, lo, hi, F, valid in P.boxes(comps, levels, composite, geom | {'vol'}, _region(P, region)):
        shape = valid.shape
        m = valid & _arr(W(F), shape).astype(bool) if W else valid
        if not m.any():
            continue
        v = _arr(E(F), shape)[m] * _arr(F['vol'], shape)[m]
        ok = np.isfinite(v)
        nonfin += int((~ok).sum())
        s = float(v[ok].sum())
        per[str(L)] = per.get(str(L), 0.0) + s
        tot += s
        cells += int(m.sum())
    return {'path': P.path, 'time': P.time, 'expr': expr, 'where': where,
            'scope': 'composite' if composite else 'level %d, every cell' % level,
            'integral': _num(tot), 'by_level': {k: _num(v) for k, v in per.items()},
            'cells': cells, 'nonfinite_skipped': nonfin,
            'note': 'integral of expr * cell volume' + (' (r-z: 2 pi r dr dz)' if P.coord == 1 else '')}


def find_cells(path, where, sort_by=None, descending=True, limit=20, level=None,
               show=None, region=None):
    P = Plotfile(path)
    levels, composite = _levels(P, level)
    show = list(show or [])
    exprs = ([sort_by] if sort_by else []) + show
    E, W, comps, geom = _prep(P, exprs, where, region)
    limit = max(1, min(int(limit), 500))
    count, per, bb, cand = 0, {}, {}, []
    for L, lo, hi, F, valid in P.boxes(comps, levels, composite, geom, _region(P, region)):
        shape = valid.shape
        m = valid & _arr(W(F), shape).astype(bool)
        n = int(m.sum())
        if not n:
            continue
        count += n
        per[str(L)] = per.get(str(L), 0) + n
        idx = np.argwhere(m) + np.array(lo)
        b = bb.setdefault(L, [idx.min(0), idx.max(0)])
        b[0] = np.minimum(b[0], idx.min(0)); b[1] = np.maximum(b[1], idx.max(0))
        vals = [_arr(e(F), shape)[m].astype(float) for e in E]
        if sort_by:
            key = vals[0].copy()
            key[~np.isfinite(key)] = -np.inf if descending else np.inf
            order = np.argsort(-key if descending else key, kind='stable')[:limit]
        else:
            order = np.arange(min(n, limit))
        for s in order:
            cand.append((L, idx[s], [float(v[s]) for v in vals]))
    if sort_by:
        sgn = -1 if descending else 1
        cand.sort(key=lambda c: sgn * (c[2][0] if np.isfinite(c[2][0]) else -sgn * np.inf))
    cells = []
    for L, ijk, vals in cand[:limit]:
        rec = _cell_rec(P, L, *ijk)
        rec['values'] = {e.text: _num(v) for e, v in zip(E, vals)}
        cells.append(rec)
    return {'path': P.path, 'time': P.time, 'where': where, 'sort_by': sort_by,
            'scope': 'composite' if composite else 'level %d, every cell' % level,
            'count': count, 'by_level': per,
            'index_range': {str(L): {'lo': [int(v) for v in b[0][:P.dim]], 'hi': [int(v) for v in b[1][:P.dim]]}
                            for L, b in sorted(bb.items())},
            'shown': len(cells), 'cells': cells}


def cell(path, level=None, ijk=None, point=None):
    P = Plotfile(path)
    if (ijk is None) == (point is None):
        raise ValueError('give either ijk (with level) or point')
    if point is not None:
        Ls = [level] if level is not None else range(P.finest, -1, -1)
        for L in Ls:
            i, j, k = P.index_of(L, point)
            b = P.locate(L, i, j, k)
            if b is not None:
                break
        else:
            raise ValueError('point %s is in no box' % (point,))
    else:
        if level is None:
            raise ValueError('ijk needs a level')
        L = level
        i, j, k = (list(ijk) + [0, 0])[:3]
        b = P.locate(L, i, j, k)
        if b is None:
            raise ValueError('cell %s is in no box on level %d' % (ijk, L))
    (lo, hi), (fname, off) = P.levels[L][b]
    F = P.read_box(L, b, P.names)
    at = (i - lo[0], j - lo[1], k - lo[2])
    vals = {c: _num(F[c][at]) for c in P.names}
    der = {}
    for n in ('ke', 'e1', 'e2', 'rho1', 'rho2'):
        if P._has_derived(n):
            der[n] = _num(Expr(n, P.names)(F)[at])
    rec = _cell_rec(P, L, i, j, k)
    rec.update({'path': P.path, 'time': P.time, 'covered_by_finer': bool(P.covered(L, b)[at]),
                'box': [list(lo[:P.dim]), list(hi[:P.dim])], 'fab': os.path.relpath(fname, P.path),
                'values': vals, 'derived': der})
    return rec


def compare(path_a, path_b, components=None, level=None, top=3):
    A, B = Plotfile(path_a), Plotfile(path_b)
    comps = components or [c for c in A.names if c in B.names]
    for c in comps:
        if c not in A.names or c not in B.names:
            raise ValueError('component %r not in both plotfiles' % c)
    out = {'a': A.path, 'b': B.path, 'time_a': A.time, 'time_b': B.time,
           'only_in_a': [c for c in A.names if c not in B.names],
           'only_in_b': [c for c in B.names if c not in A.names]}
    if A.dim != B.dim:
        raise ValueError('dimensions differ: %d vs %d' % (A.dim, B.dim))
    levels = range(min(A.finest, B.finest) + 1) if level is None else [level]
    out['finest_level'] = [A.finest, B.finest]
    res, layout_same, bitwise = {}, True, True
    for L in levels:
        ba = [b for b, _ in A.levels[L]]
        bbx = [b for b, _ in B.levels[L]]
        same = ba == bbx
        layout_same &= same
        barr = np.array([list(lo) + list(hi) for lo, hi in bbx])
        acc = {c: {'max_abs': 0.0, 'max_rel': 0.0, 'amax': 0.0, 'ndiff': 0, 'nan_mismatch': 0, 'worst': []} for c in comps}
        ncomp_cells, mapsA, mapsB = 0, {}, {}
        for ia, (lo, hi) in enumerate(ba):
            FA = A.read_box(L, ia, comps, mapsA)
            ov = np.nonzero(np.all(barr[:, 0:3] <= np.array(hi), axis=1) & np.all(barr[:, 3:6] >= np.array(lo), axis=1))[0]
            for ib in ov:
                blo, bhi = barr[ib, 0:3], barr[ib, 3:6]
                s = [max(lo[d], blo[d]) for d in range(3)]
                e = [min(hi[d], bhi[d]) for d in range(3)]
                FB = B.read_box(L, ib, comps, mapsB)
                sa = tuple(slice(s[d] - lo[d], e[d] - lo[d] + 1) for d in range(3))
                sb = tuple(slice(s[d] - blo[d], e[d] - blo[d] + 1) for d in range(3))
                ncomp_cells += int(np.prod([e[d] - s[d] + 1 for d in range(3)]))
                for c in comps:
                    a, b = FA[c][sa], FB[c][sb]
                    r = acc[c]
                    with np.errstate(all='ignore'):
                        am = np.nanmax(np.abs(a)) if a.size else 0.0
                    if np.isfinite(am):
                        r['amax'] = max(r['amax'], float(am))
                    na, nb = np.isnan(a), np.isnan(b)
                    neq = ~((a == b) | (na & nb))
                    if not neq.any():
                        continue
                    r['nan_mismatch'] += int((na ^ nb).sum())
                    r['ndiff'] += int(neq.sum())
                    with np.errstate(all='ignore'):
                        d = np.abs(a - b)
                        rel = d / np.maximum(np.abs(a), np.abs(b))
                    d = np.where(neq & np.isfinite(d), d, 0.0)
                    rel = np.where(neq & np.isfinite(rel), rel, 0.0)
                    if d.max() > r['max_abs']:
                        r['max_abs'] = float(d.max())
                    r['max_rel'] = max(r['max_rel'], float(rel.max()))
                    flat = np.argsort(d, axis=None)[::-1][:top]
                    for f in flat:
                        w = np.unravel_index(f, d.shape)
                        r['worst'].append((float(d[w]), [s[q] + int(w[q]) for q in range(3)], float(a[w]), float(b[w])))
        lev = {'same_boxes': same, 'cells_compared': ncomp_cells, 'components': {}}
        for c in comps:
            r = acc[c]
            if r['ndiff']:
                bitwise = False
                r['worst'].sort(key=lambda x: -x[0])
                lev['components'][c] = {
                    'ndiff': r['ndiff'], 'max_abs': _num(r['max_abs']),
                    'rel_to_level_max': _num(r['max_abs'] / r['amax']) if r['amax'] else None,
                    'max_pointwise_rel': _num(r['max_rel']),
                    'nan_mismatch': r['nan_mismatch'],
                    'worst': [dict(_cell_rec(A, L, *w[1]), a=_num(w[2]), b=_num(w[3]), abs_diff=_num(w[0]))
                              for w in r['worst'][:top]]}
        lev['identical_components'] = [c for c in comps if not acc[c]['ndiff']]
        res[str(L)] = lev
    out['levels'] = res
    out['same_box_layout'] = layout_same and A.finest == B.finest
    out['bitwise_identical'] = bitwise and out['same_box_layout'] and A.time == B.time
    return out


def series(paths=None, directory=None, pattern='plt*', expr='density', reduce='integral',
           where=None, level=None, region=None):
    if paths is None:
        if directory is None:
            raise ValueError('give paths or directory')
        paths = [r['path'] for r in list_plotfiles(directory, pattern)['plotfiles'] if 'time' in r]
    rows = []
    for p in paths:
        try:
            if reduce == 'integral':
                r = integrate(p, expr, where, level, region)
                v = r['integral']
            elif reduce == 'count':
                r = stats(p, expr, where, level, region)
                v = r['all'].get('count', 0)
            elif reduce in ('min', 'max', 'mean', 'volume_mean'):
                r = stats(p, expr, where, level, region)
                v = r['all'].get(reduce)
            else:
                raise ValueError('reduce is integral, count, min, max, mean or volume_mean')
            rows.append({'path': p, 'time': r['time'], 'value': v})
        except Exception as e:  # one bad plotfile should not lose the rest
            rows.append({'path': p, 'error': str(e)})
    return {'expr': expr, 'reduce': reduce, 'where': where, 'rows': rows}
