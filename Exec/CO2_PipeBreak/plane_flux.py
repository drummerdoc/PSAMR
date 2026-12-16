#!/usr/bin/env python3
"""plane_flux.py -- mass flow through planes x = const of a 3-D plotfile
(J5 inlet check, docs/PLAN_jet3d.md section 11).

    python3 plane_flux.py PLT...

For each plane x0 in XS, the cells whose x-range contains x0, on every level,
not covered by a finer level, give
    mdot      = sum xmom dA                       (kg/s, all of the plane)
    mdot_jet  = the same over r < R_JET           (r from the axis y = z = 0.5)
    mdot_liq  = sum alpha1_rho1 * u dA            (liquid)
    mdot_back = sum min(xmom, 0) dA               (backflow)
and the area-mean pressure and peak u over r < R_JET.  Cell values, no
interpolation: the plane sits inside one cell layer per level.
Uses j5_compare.Plt and liq_dump.covered_mask; one box at a time.
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask

XS = (0.001, 0.02, 0.05, 0.1, 0.2)
R_JET = 0.06

for p in sys.argv[1:]:
    P = Plt(p)
    acc = {x0: np.zeros(7) for x0 in XS}   # mdot, jet, liq, back, sum P dA(jet), A(jet), umax
    for L in range(P.finest + 1):
        dx = P.dx[L]; dA = dx[1] * dx[2]
        files = {}
        for (lo, hi), (fn, off) in P.boxes[L]:
            xs = [(x0, int(np.floor((x0 - P.lo[0]) / dx[0]))) for x0 in XS]
            xs = [(x0, i) for x0, i in xs if lo[0] <= i <= hi[0]]
            if not xs:
                continue
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, ['xmom', 'alpha1_rho1', 'density', 'pressure'])
            cov = covered_mask(P, L, lo, hi)
            y = P.lo[1] + (np.arange(lo[1], hi[1] + 1) + 0.5) * dx[1]
            z = P.lo[2] + (np.arange(lo[2], hi[2] + 1) + 0.5) * dx[2]
            r = np.hypot(*np.meshgrid(y - 0.5, z - 0.5, indexing='ij'))
            for x0, i in xs:
                k = i - lo[0]; keep = ~cov[k]
                q = np.where(keep, F['xmom'][k], 0.0)
                u = F['xmom'][k] / F['density'][k]
                jet = keep & (r < R_JET)
                a = acc[x0]
                a[0] += q.sum() * dA
                a[1] += q[jet].sum() * dA
                a[2] += (np.where(keep, F['alpha1_rho1'][k] * u, 0.0)).sum() * dA
                a[3] += np.minimum(q, 0.0).sum() * dA
                a[4] += F['pressure'][k][jet].sum() * dA
                a[5] += jet.sum() * dA
                if jet.any():
                    a[6] = max(a[6], u[jet].max())
        for f in files.values():
            f.close()
    for x0 in XS:
        a = acc[x0]
        print('%s t %.4f ms x %.3f: mdot %8.3f  jet %8.3f  liq %7.3f  back %8.3f kg/s  Pjet %.4e  umax %6.1f'
              % (os.path.basename(p), P.t * 1e3, x0, a[0], a[1], a[2], a[3], a[4] / max(a[5], 1e-30), a[6]))
