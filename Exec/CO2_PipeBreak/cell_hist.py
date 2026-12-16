#!/usr/bin/env python3
"""cell_hist.py L i j k plt... : one cell's state through a run's plotfiles.
With L i j k = 'find' and --e1 BAR: list the level-2 cells of the first
plotfile with e1 < BAR (index, x, y, z, alpha_1, e1).  Columns: t (ms),
alpha_1, m1 = alpha1_rho1, rho1, e1 (kJ/kg), P (bar), u, v, w, and which
level holds the cell valid."""
import os, sys
import numpy as np
from j5_compare import Plt
from liq_dump import covered_mask

C = ['alpha_1', 'alpha1_rho1', 'alpha1_rho1_E1', 'x_velocity', 'y_velocity', 'z_velocity', 'pressure']

def cell(P, L, ijk):
    for (lo, hi), (fn, off) in P.boxes[L]:
        if all(lo[d] <= ijk[d] <= hi[d] for d in range(3)):
            with open(fn, 'rb') as f:
                F = P._fab(f, off, lo, hi, C)
            c = tuple(ijk[d] - lo[d] for d in range(3))
            cov = covered_mask(P, L, lo, hi)[c]
            return {k: float(v[c]) for k, v in F.items()}, cov
    return None, None

def main():
    a = sys.argv[1:]
    if a[0] == 'find':
        bar = float(a[2]); P = Plt(a[3]); L = P.finest
        for (lo, hi), (fn, off) in P.boxes[L]:
            with open(fn, 'rb') as f:
                F = P._fab(f, off, lo, hi, C)
            with np.errstate(divide='ignore', invalid='ignore'):
                ke = 0.5 * (F['x_velocity']**2 + F['y_velocity']**2 + F['z_velocity']**2)
                e1 = (F['alpha1_rho1_E1'] / F['alpha1_rho1'] - ke) / 1e3
            bad = ~covered_mask(P, L, lo, hi) & (F['alpha_1'] > 1e-6) & (e1 < bar)
            for i, j, k in zip(*np.nonzero(bad)):
                g = (i + lo[0], j + lo[1], k + lo[2])
                x = [P.lo[d] + (g[d] + 0.5) * P.dx[L][d] for d in range(3)]
                print('L%d %d %d %d  x %.4f y %.4f z %.4f  alpha_1 %.4e e1 %.1f' % ((L,) + g + tuple(x) + (F['alpha_1'][i, j, k], e1[i, j, k])))
        return
    L = int(a[0]); ijk = tuple(int(v) for v in a[1:4])
    for p in a[4:]:
        P = Plt(p); v, cov = cell(P, L, ijk)
        if v is None:
            print('%s t %.4f ms: not on level %d' % (os.path.basename(p), P.t * 1e3, L)); continue
        ke = 0.5 * (v['x_velocity']**2 + v['y_velocity']**2 + v['z_velocity']**2)
        m1 = v['alpha1_rho1']; e1 = (v['alpha1_rho1_E1'] / m1 - ke) / 1e3 if m1 > 0 else float('nan')
        r1 = m1 / v['alpha_1'] if v['alpha_1'] > 0 else float('nan')
        print('%s t %.4f ms  a1 %.5e m1 %.5e rho1 %8.2f e1 %8.2f P %7.3f u %7.2f v %7.2f w %7.2f%s' % (
            os.path.basename(p), P.t * 1e3, v['alpha_1'], m1, r1, e1, v['pressure'] / 1e5,
            v['x_velocity'], v['y_velocity'], v['z_velocity'], '  COVERED' if cov else ''))

main()
