#!/usr/bin/env python3
"""J5: order 2 against order 4 on the 3-D jet (docs/PLAN_jet3d.md section 8).

  j5_compare.py pairs --o2 DIR --o4 PLT [PLT ...] [--floor-dir DIR]
      For each order-4 plotfile, the order-2 plotfile in DIR nearest in time
      (the gap is printed), and the measures of section 8 for both:
        head     largest x on the axis where u_x > 5 % of its axis maximum [m]
        dPdx     largest |dP/dx| along the axis, and where [Pa/m, m]
        shear    at x = 0.25, 0.5, 1.0 m: the radial distance from 90 % to
                 10 % of the line's largest u_x, on the y and z lines through
                 the axis, both sides, in finest-level cells (3.9 mm)
        e1       min and max liquid energy where alpha_1 > 0.02 on the finest
                 level [kJ/kg] (Independent liquid only)
        inv      liquid mass, the integral of alpha1_rho1 on level 0 (which
                 holds the average of the finer levels) [kg]
      The noise floor: if a plotfile named like the order-4 one with plt_on
      replaced by plt_off exists (in --floor-dir, or beside it), its
      measures are printed too, and |on - off| is the floor.
  j5_compare.py cost LOG [LOG ...]
      Wall seconds per level-0 step of each run log (Run time w/o init over
      the steps it took).

Pure numpy.  Lines are assembled from every level, each place from the
finest level covering it; only the boxes the lines cross are read, and the
whole finest level only one box at a time.
"""
import sys, os, re, glob, numpy as np

SHEAR_X = (0.25, 0.5, 1.0)
A_INDEP = 0.02


class Plt:
    def __init__(self, p):
        self.p = p.rstrip('/')
        h = open(self.p + '/Header').read().split('\n')
        nv = int(h[1]); self.names = h[2:2 + nv]
        self.dim = int(h[2 + nv]); self.t = float(h[3 + nv])
        self.finest = int(h[4 + nv])
        self.lo = [float(x) for x in h[5 + nv].split()]
        self.hi = [float(x) for x in h[6 + nv].split()]
        self.n = []
        for m in re.finditer(r'\(\(([\d,\-]+)\) \(([\d,\-]+)\)', h[8 + nv]):
            self.n.append([int(b) - int(a) + 1 for a, b in zip(m.group(1).split(','), m.group(2).split(','))])
        self.dx = [[float(x) for x in h[10 + nv + L].split()] for L in range(self.finest + 1)]
        self.boxes = [self._cell_h(L) for L in range(self.finest + 1)]

    def _cell_h(self, L):
        d = '%s/Level_%d' % (self.p, L)
        lines = open(d + '/Cell_H').read().split('\n')
        bx = []
        for ln in lines:
            m = re.match(r'\(\(([\-\d,]+)\) \(([\-\d,]+)\) \(([\d,]+)\)\)\s*$', ln.strip())
            if m:
                bx.append((tuple(int(x) for x in m.group(1).split(',')), tuple(int(x) for x in m.group(2).split(','))))
        fod = [(d + '/' + l.split()[1], int(l.split()[2])) for l in lines if l.startswith('FabOnDisk:')]
        assert len(fod) == len(bx), self.p
        return list(zip(bx, fod))

    def _fab(self, f, off, lo, hi, comps):
        """The named components of one box, as arrays indexed (i, j, k)."""
        f.seek(off); hdr = f.readline().decode()
        assert '(8 7 6 5 4 3 2 1)' in hdr or '(1 2 3 4 5 6 7 8)' in hdr, hdr
        bo = '>' if '(1 2 3 4 5 6 7 8)' in hdr else '<'
        q = f.tell(); n = [hi[d] - lo[d] + 1 for d in range(3)]; nc = n[0] * n[1] * n[2]
        out = {}
        for c in comps:
            f.seek(q + 8 * nc * self.names.index(c))
            a = np.frombuffer(f.read(8 * nc), dtype=bo + 'f8').reshape(n[::-1])
            out[c] = a.transpose(2, 1, 0)
        return out

    def region(self, L, rlo, rhi, comps):
        """comps on level L over the index box [rlo, rhi]; NaN where L has no box."""
        shp = [rhi[d] - rlo[d] + 1 for d in range(3)]
        out = {c: np.full(shp, np.nan) for c in comps}
        files = {}
        for (lo, hi), (fn, off) in self.boxes[L]:
            a = [max(lo[d], rlo[d]) for d in range(3)]; b = [min(hi[d], rhi[d]) for d in range(3)]
            if any(a[d] > b[d] for d in range(3)):
                continue
            f = files.setdefault(fn, open(fn, 'rb'))
            fab = self._fab(f, off, lo, hi, comps)
            src = tuple(slice(a[d] - lo[d], b[d] - lo[d] + 1) for d in range(3))
            dst = tuple(slice(a[d] - rlo[d], b[d] - rlo[d] + 1) for d in range(3))
            for c in comps:
                out[c][dst] = fab[c][src]
        for f in files.values():
            f.close()
        return out

    def each_box(self, L, comps):
        files = {}
        for (lo, hi), (fn, off) in self.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            yield self._fab(f, off, lo, hi, comps)
        for f in files.values():
            f.close()


def line(P, axis, fixed, comps):
    """A line along `axis` (0 = x, 1 = y, 2 = z) at the physical position
    `fixed` = {other axis: coordinate}.  A coordinate on a cell face (the jet
    axis y = z = 0.5) averages the two cells either side.  Returns the
    centres, each comp's values and the level, each place from the finest
    level that covers it, sorted along the line."""
    per = []
    for L in range(P.finest + 1):
        n, dx = P.n[L], P.dx[L]
        rlo, rhi, pairs = [0, 0, 0], [0, 0, 0], {}
        for d in range(3):
            if d == axis:
                rlo[d], rhi[d] = 0, n[d] - 1
                continue
            s = (fixed[d] - P.lo[d]) / dx[d]; i = int(np.floor(s + 1e-9))
            if abs(s - round(s)) < 1e-9 and 0 < round(s) < n[d]:
                rlo[d], rhi[d] = int(round(s)) - 1, int(round(s))
            else:
                rlo[d] = rhi[d] = min(max(i, 0), n[d] - 1)
        R = P.region(L, rlo, rhi, comps)
        oth = tuple(d for d in range(3) if d != axis)
        vals = {c: np.moveaxis(R[c], axis, 0).reshape(n[axis], -1).mean(axis=1) for c in comps}
        ok = np.all(np.isfinite(np.stack([vals[c] for c in comps])), axis=0)
        per.append((vals, ok))
    keep = [None] * (P.finest + 1)
    covered_fine = None
    for L in range(P.finest, -1, -1):
        vals, ok = per[L]
        k = ok.copy()
        if covered_fine is not None:
            k &= ~(covered_fine[0::2] | covered_fine[1::2])
        keep[L] = k
        cov = ok.copy() if covered_fine is None else (ok | covered_fine[0::2] | covered_fine[1::2])
        covered_fine = cov
    xs, lv, out = [], [], {c: [] for c in comps}
    for L in range(P.finest + 1):
        vals, _ = per[L]; idx = np.nonzero(keep[L])[0]
        xs.append(P.lo[axis] + (idx + 0.5) * P.dx[L][axis]); lv.append(np.full(len(idx), L))
        for c in comps:
            out[c].append(vals[c][idx])
    x = np.concatenate(xs); o = np.argsort(x)
    return x[o], {c: np.concatenate(out[c])[o] for c in comps}, np.concatenate(lv)[o]


def crossing(r, u, lev, ref, dxf):
    """Outward from the axis on one side (r > 0, sorted): the last r with
    u >= 0.9 ref, then the first r beyond it with u <= 0.1 ref, linearly
    interpolated; the thickness in finest cells and the coarsest level used."""
    hi = np.nonzero(u >= 0.9 * ref)[0]
    if len(hi) == 0:
        return np.nan, -1
    a = hi[-1]
    lo = np.nonzero(u[a:] <= 0.1 * ref)[0]
    if len(lo) == 0:
        return np.nan, -1
    b = a + lo[0]
    def interp(i, level):
        if i + 1 >= len(r) or u[i] == u[i + 1]:
            return r[i]
        return r[i] + (level - u[i]) * (r[i + 1] - r[i]) / (u[i + 1] - u[i])
    r90 = interp(a, 0.9 * ref)
    r10 = interp(b - 1, 0.1 * ref) if b > 0 else r[b]
    return (r10 - r90) / dxf, int(lev[a:b + 1].min())


def measures(p):
    P = Plt(p); c = [0.5 * (P.lo[d] + P.hi[d]) for d in range(3)]
    dxf = P.dx[P.finest][1]
    x, v, lev = line(P, 0, {1: c[1], 2: c[2]}, ['x_velocity', 'pressure'])
    u, pr = v['x_velocity'], v['pressure']
    umax = np.nanmax(u)
    head = float(x[np.nonzero(u > 0.05 * umax)[0][-1]]) if umax > 0 else np.nan
    g = np.abs(np.diff(pr) / np.diff(x)); kg = int(np.argmax(g))
    M = dict(t=P.t, head=head, umax=float(umax), dPdx=float(g[kg]), dPdx_x=float(0.5 * (x[kg] + x[kg + 1])),
             head_lev=int(lev[np.nonzero(u > 0.05 * umax)[0][-1]]) if umax > 0 else -1)
    for xs in SHEAR_X:
        row = {}
        for ax, other in ((1, 2), (2, 1)):
            r, w, lv = line(P, ax, {0: xs, other: c[other]}, ['x_velocity'])
            uu = w['x_velocity']; ref = np.nanmax(uu)
            if not (xs < head and ref > 0.05 * umax):
                row[ax] = (np.nan, np.nan, -1); continue
            rr = r - c[ax]
            sp, lp = crossing(rr[rr > 0], uu[rr > 0], lv[rr > 0], ref, dxf)
            sm, lm = crossing(-rr[rr < 0][::-1], uu[rr < 0][::-1], lv[rr < 0][::-1], ref, dxf)
            row[ax] = (sp, sm, min(lp, lm))
        M['shear%.2f' % xs] = row
    emin, emax, ncell, at = np.inf, -np.inf, 0, None
    for F in P.each_box(P.finest, ['alpha_1', 'alpha1_rho1', 'alpha1_rho1_E1', 'x_velocity', 'y_velocity', 'z_velocity', 'Temp', 'pressure']):
        m = (F['alpha_1'] > A_INDEP) & (F['alpha1_rho1'] > 0)
        if not m.any():
            continue
        ke = 0.5 * (F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
        e1 = (F['alpha1_rho1_E1'][m] / F['alpha1_rho1'][m] - ke[m]) / 1e3
        k = int(np.argmin(e1))
        if e1[k] < emin:
            at = (F['alpha_1'][m][k], F['alpha1_rho1'][m][k] / F['alpha_1'][m][k], F['Temp'][m][k], F['pressure'][m][k])
        emin, emax, ncell = min(emin, e1.min()), max(emax, e1.max()), ncell + int(m.sum())
    M['e1'] = (emin, emax, ncell); M['e1_at'] = at
    inv = 0.0
    for F in P.each_box(0, ['alpha1_rho1']):
        inv += F['alpha1_rho1'].sum()
    M['inv'] = inv * P.dx[0][0] * P.dx[0][1] * P.dx[0][2]
    return M


def headers_times(d):
    out = []
    for h in sorted(glob.glob(d.rstrip('/') + '/plt*/Header')):
        try:
            s = open(h).read().split('\n'); nv = int(s[1])
            out.append((float(s[3 + nv]), os.path.dirname(h)))
        except (OSError, ValueError, IndexError):
            pass
    return out


def fmt_shear(row):
    s = []
    for ax, nm in ((1, 'y'), (2, 'z')):
        a, b, l = row[ax]
        s.append('%s %5.1f %5.1f' % (nm, a, b) + ('' if l < 0 else ' L%d' % l))
    return '  '.join(s)


def mean_shear(row):
    v = [row[a][k] for a in (1, 2) for k in (0, 1)]
    v = [x for x in v if np.isfinite(x)]
    return float(np.mean(v)) if v else np.nan


def report(tag, M):
    e = M['e1']
    print('    %-5s t %.6e  head %.4f m (L%d)  umax %8.2f  dPdx %.3e at x %.4f  e1 [%9.2f, %9.2f] kJ/kg on %d cells  inv %.6e kg'
          % (tag, M['t'], M['head'], M['head_lev'], M['umax'], M['dPdx'], M['dPdx_x'], e[0], e[1], e[2], M['inv']))
    if M['e1_at']:
        print('          coldest Independent liquid: alpha_1 %.3f  rho_1 %.1f kg/m3  mixture T %.2f K  P %.4e Pa' % M['e1_at'])
    for xs in SHEAR_X:
        print('          shear x=%.2f: %s   mean %.1f cells' % (xs, fmt_shear(M['shear%.2f' % xs]), mean_shear(M['shear%.2f' % xs])))


def pairs(argv):
    o2 = argv[argv.index('--o2') + 1]
    fl = argv[argv.index('--floor-dir') + 1] if '--floor-dir' in argv else None
    i = argv.index('--o4') + 1; o4 = []
    while i < len(argv) and not argv[i].startswith('--'):
        o4.append(argv[i]); i += 1
    T2 = headers_times(o2)
    assert T2, 'no plotfiles in ' + o2
    dxb = None
    for p in o4:
        t4 = Plt(p).t
        if t4 <= 0.0:
            print('SKIP %s: time 0, nothing to measure' % os.path.basename(p.rstrip('/')))
            continue
        t2, p2 = min(T2, key=lambda z: abs(z[0] - t4))
        print('PAIR %s (o4)  %s (o2)  gap %.2e s' % (os.path.basename(p.rstrip('/')), os.path.basename(p2), abs(t2 - t4)))
        A, B = measures(p), measures(p2)
        if dxb is None:
            dxb = Plt(p).dx[0][0]
        report('o4', A); report('o2', B)
        off = os.path.basename(p.rstrip('/')).replace('plt_on', 'plt_off')
        cand = os.path.join(fl if fl else os.path.dirname(p.rstrip('/')), off)
        C = measures(cand) if off != os.path.basename(p.rstrip('/')) and os.path.isdir(cand) else None
        if C:
            report('off', C)
        d = lambda k: abs(A[k] - C[k]) if C else np.nan
        print('    diff  head o4-o2 %+.4f m = %+.2f base cells (floor %.4f)   dPdx o4/o2 %.3f (floor %.3f)   inv (o4-o2)/o2 %+.3e (floor %.1e)'
              % (A['head'] - B['head'], (A['head'] - B['head']) / dxb, d('head'), A['dPdx'] / B['dPdx'] if B['dPdx'] > 0 else np.nan,
                 (abs(A['dPdx'] - C['dPdx']) / A['dPdx']) if C else np.nan, (A['inv'] - B['inv']) / B['inv'],
                 (abs(A['inv'] - C['inv']) / A['inv']) if C else np.nan))
        for xs in SHEAR_X:
            k = 'shear%.2f' % xs; a, b = mean_shear(A[k]), mean_shear(B[k])
            f = abs(a - mean_shear(C[k])) if C else np.nan
            print('          shear x=%.2f o4 %.1f o2 %.1f cells, o4-o2 %+.1f (floor %.1f)' % (xs, a, b, a - b, f))
        sys.stdout.flush()


def cost(argv):
    for L in argv:
        s = open(L, errors='replace').read()
        st = [int(m.group(1)) for m in re.finditer(r'^STEP = (\d+) TIME = \S+ DT', s, re.M)]
        rt = re.findall(r'Run time w/o init = ([\d.]+)', s)
        if not st or not rt:
            print('%s: incomplete (steps %d, run time %s)' % (L, len(st), rt)); continue
        n = st[-1] - st[0] + 1
        print('%s: steps %d to %d, %.1f s w/o init, %.2f s per level-0 step' % (L, st[0], st[-1], float(rt[-1]), float(rt[-1]) / n))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'pairs':
        pairs(sys.argv[2:])
    elif len(sys.argv) > 1 and sys.argv[1] == 'cost':
        cost(sys.argv[2:])
    else:
        sys.exit(__doc__)
