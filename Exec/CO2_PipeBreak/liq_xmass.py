#!/usr/bin/env python3
"""liq_xmass.py -- liquid mass (sum of alpha1_rho1 dV over uncovered cells of
every level) in bins of x, split by alpha_1 (< 1e-6, 1e-6 to 0.02, > 0.02),
and the whole-domain liquid and vapour mass.  J5 liquid survey.

    python3 liq_xmass.py PLT...
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask

XB = np.array([0, 0.1, 0.2, 0.3, 0.36, 0.45, 0.54, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0])
AB = (1e-6, 0.02)

for p in sys.argv[1:]:
    P = Plt(p)
    M = np.zeros((len(XB) - 1, 3)); m2 = 0.0
    for L in range(P.finest + 1):
        dx = P.dx[L]; dV = dx[0] * dx[1] * dx[2]
        files = {}
        for (lo, hi), (fn, off) in P.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, ['alpha_1', 'alpha1_rho1', 'alpha2_rho2'])
            keep = ~covered_mask(P, L, lo, hi)
            x = P.lo[0] + (np.arange(lo[0], hi[0] + 1) + 0.5) * dx[0]
            xb = np.clip(np.searchsorted(XB, x, side='right') - 1, 0, len(XB) - 2)
            a = F['alpha_1']; ab = np.where(a < AB[0], 0, np.where(a < AB[1], 1, 2))
            w = np.where(keep, F['alpha1_rho1'] * dV, 0.0)
            m2 += float((np.where(keep, F['alpha2_rho2'], 0.0) * dV).sum())
            for k in range(3):
                s = (w * (ab == k)).sum(axis=(1, 2))
                np.add.at(M[:, k], xb, s)
        for f in files.values():
            f.close()
    print('%s t %.3f ms: liquid %.4f kg (a1<1e-6 %.4f, 1e-6..0.02 %.4f, >0.02 %.4f), vapour %.4f kg'
          % (p, P.t * 1e3, M.sum(), *M.sum(axis=0), m2))
    for i in range(len(XB) - 1):
        print('   x %4.2f-%4.2f  liquid %.4f  [%.4f %.4f %.4f]' % (XB[i], XB[i + 1], M[i].sum(), *M[i]))
