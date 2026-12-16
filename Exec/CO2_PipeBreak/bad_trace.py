#!/usr/bin/env python3
"""bad_trace.py -- where trace liquid with an impossible energy is born
(J5, docs/PLAN_jet3d.md section 12, E0(b)).

    python3 bad_trace.py [--e1 -225] [--n 100] PLT...

A "bad" cell: uncovered, alpha_1 > 1e-6, alpha1_rho1 > 0, and the liquid's
specific internal energy e_1 (kinetic energy of the mixture velocity removed)
below the bar (default -225 kJ/kg, PR liquid at the triple point).

For every plotfile: the number of bad cells and their liquid mass per level.
For the plotfiles with any, the --n bad cells holding the most liquid mass: level, x, radius
from the axis (y = z = 0.5), alpha_1, e_1, and
  cf_out  distance in cells (chessboard, at the cell's level) to the nearest
          cell of the same level not covered by that level's boxes (a coarse
          level beyond the coarse-fine edge); the physical boundary does not count;
  cf_in   distance in cells to the nearest cell covered by the next finer level
          (inf on the finest level);
both capped at 8 (printed as 8+), and dP/dx from the cell's box (central).
A summary line gives the share of those cells within 4 cells of a coarse-fine
edge (either side) and their median radius and x.
"""
import sys, os, numpy as np
from scipy.ndimage import distance_transform_cdt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask

CAP = 8
C = ['alpha_1', 'alpha1_rho1', 'alpha1_rho1_E1', 'x_velocity', 'y_velocity', 'z_velocity', 'pressure']


def boxmask(P, L, blo, bhi, which):
    """Over the index region [blo, bhi] of level L: True where covered.
    which = 'self' (level L's boxes; outside the domain counts as covered) or
    'fine' (level L+1's boxes coarsened by 2)."""
    n = [bhi[d] - blo[d] + 1 for d in range(3)]
    m = np.zeros(n, bool)
    if which == 'self':
        dom = P.n[L]
        for d in range(3):           # outside the domain: covered (not a C-F edge)
            sl = [slice(None)] * 3
            if blo[d] < 0:
                sl[d] = slice(0, -blo[d]); m[tuple(sl)] = True
            if bhi[d] > dom[d] - 1:
                sl[d] = slice(dom[d] - blo[d], None); m[tuple(sl)] = True
        boxes = [b for b, _ in P.boxes[L]]
    else:
        if L == P.finest:
            return None
        boxes = [(tuple(v // 2 for v in lo), tuple(v // 2 for v in hi)) for (lo, hi), _ in P.boxes[L + 1]]
    for lo, hi in boxes:
        a = [max(lo[d], blo[d]) for d in range(3)]; b = [min(hi[d], bhi[d]) for d in range(3)]
        if any(a[d] > b[d] for d in range(3)):
            continue
        m[tuple(slice(a[d] - blo[d], b[d] - blo[d] + 1) for d in range(3))] = True
    return m


def dist(mask_free, idx):
    """chessboard distance from each idx to the nearest False of mask_free."""
    if mask_free is None:
        return np.full(len(idx), np.inf)
    if mask_free.all():
        return np.full(len(idx), float(CAP))
    d = distance_transform_cdt(mask_free, metric='chessboard')
    return np.minimum(d[tuple(np.array(idx).T)], CAP).astype(float)


def main():
    args = sys.argv[1:]; bar = -225.0; nkeep = 100
    while args and args[0].startswith('--'):
        k = args.pop(0); v = args.pop(0)
        if k == '--e1': bar = float(v)
        elif k == '--n': nkeep = int(v)
    for p in args:
        P = Plt(p)
        rows = []; cnt = []
        for L in range(P.finest + 1):
            dx = P.dx[L]; dV = dx[0] * dx[1] * dx[2]; files = {}; nL = 0; mL = 0.0
            for (lo, hi), (fn, off) in P.boxes[L]:
                f = files.setdefault(fn, open(fn, 'rb'))
                F = P._fab(f, off, lo, hi, C)
                keep = ~covered_mask(P, L, lo, hi)
                with np.errstate(divide='ignore', invalid='ignore'):
                    ke = 0.5 * (F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
                    e1 = (F['alpha1_rho1_E1'] / F['alpha1_rho1'] - ke) / 1e3
                bad = keep & (F['alpha_1'] > 1e-6) & (F['alpha1_rho1'] > 0) & (e1 < bar)
                if not bad.any():
                    continue
                nL += int(bad.sum()); mL += float(F['alpha1_rho1'][bad].sum() * dV)
                dpdx = np.gradient(F['pressure'], dx[0], axis=0) if hi[0] > lo[0] else np.zeros_like(F['pressure'])
                for i, j, k in zip(*np.nonzero(bad)):
                    rows.append((e1[i, j, k], L, (i + lo[0], j + lo[1], k + lo[2]), F['alpha_1'][i, j, k], dpdx[i, j, k], F['alpha1_rho1'][i, j, k] * dV))
            for f in files.values():
                f.close()
            cnt.append('L%d %d cells %.3e kg' % (L, nL, mL))
        print('%s t %.4f ms: bad (e1 < %g kJ/kg): %s' % (os.path.basename(p), P.t * 1e3, bar, ', '.join(cnt)))
        if not rows:
            continue
        rows.sort(key=lambda r: -r[5]); rows = rows[:nkeep]
        out = []
        for L in sorted(set(r[1] for r in rows)):
            sel = [r for r in rows if r[1] == L]
            ijk = np.array([r[2] for r in sel])
            blo = ijk.min(0) - CAP - 1; bhi = ijk.max(0) + CAP + 1
            idx = ijk - blo
            d_out = dist(boxmask(P, L, blo, bhi, 'self'), idx)
            fm = boxmask(P, L, blo, bhi, 'fine')
            d_in = dist(None if fm is None else ~fm, idx)
            for r, a, b in zip(sel, d_out, d_in):
                x, y, z = [P.lo[d] + (r[2][d] + 0.5) * P.dx[L][d] for d in range(3)]
                out.append((r, x, np.hypot(y - 0.5, z - 0.5), a, b))
        out.sort(key=lambda q: -q[0][5])
        near = [q for q in out if min(q[3], q[4]) <= 4]
        print('   heaviest %d: within 4 cells of a C-F edge %d (%.0f %%); level counts %s; x median %.3f; r median %.3f'
              % (len(out), len(near), 100.0 * len(near) / len(out),
                 {L: sum(1 for q in out if q[0][1] == L) for L in range(P.finest + 1)},
                 np.median([q[1] for q in out]), np.median([q[2] for q in out])))
        for q in out[:12]:
            r = q[0]
            fmt = lambda v: '8+' if v >= CAP else ('-' if np.isinf(v) else '%d' % v)
            print('     L%d x %.4f r %.4f  alpha_1 %.2e  e1 %8.1f  m1 %.2e kg  cf_out %s cf_in %s  dP/dx %.2e'
                  % (r[1], q[1], q[2], r[3], r[0], r[5], fmt(q[3]), fmt(q[4]), r[4]))


if __name__ == '__main__':
    main()
