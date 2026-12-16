#!/usr/bin/env python3
"""alpha_hist.py -- liquid mass by alpha_1 band, and the part of it whose
specific internal energy e_1 is below a bar (J5, section 12).

    python3 alpha_hist.py [--e1 -160] PLT...

Uncovered cells of every level with alpha_1 > 1e-12 and alpha1_rho1 > 0;
e_1 with the mixture kinetic energy removed.
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask
E = [1e-12, 1e-6, 1e-4, 1e-3, 4.5e-3, 5e-3, 5.5e-3, 9e-3, 9.5e-3, 1e-2, 1.05e-2, 1.5e-2, 2e-2, 1]
args = sys.argv[1:]; bar = -160.0
if args[:1] == ['--e1']:
    bar = float(args[1]); args = args[2:]
C = ['alpha_1', 'alpha1_rho1', 'alpha1_rho1_E1', 'x_velocity', 'y_velocity', 'z_velocity']
for p in args:
    P = Plt(p); bad = []; allm = []
    for L in range(P.finest + 1):
        dV = np.prod(P.dx[L]); files = {}
        for (lo, hi), (fn, off) in P.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, C)
            k = ~covered_mask(P, L, lo, hi) & (F['alpha1_rho1'] > 0) & (F['alpha_1'] > 1e-12)
            ke = 0.5 * (F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
            e1 = np.where(k, F['alpha1_rho1_E1'] / np.where(k, F['alpha1_rho1'], 1.0) - ke, 0.0) / 1e3
            a = F['alpha_1']; m = F['alpha1_rho1'] * dV
            b = k & (e1 < bar)
            bad.append(np.c_[a[b], m[b]]); allm.append(np.c_[a[k], m[k]])
        for f in files.values():
            f.close()
    B = np.concatenate(bad); A = np.concatenate(allm)
    nb = np.histogram(B[:, 0], E)[0]; hb = np.histogram(B[:, 0], E, weights=B[:, 1])[0]
    ha = np.histogram(A[:, 0], E, weights=A[:, 1])[0]
    print('%s t %.4f ms: cells with e1 < %g kJ/kg: %d, %.3e kg (of %.3e kg liquid)' % (os.path.basename(p), P.t * 1e3, bar, len(B), B[:, 1].sum(), A[:, 1].sum()))
    for i in range(len(E) - 1):
        print('   alpha_1 %8.2e-%8.2e: bad cells %6d  bad mass %.2e kg  of %.2e kg  (%5.2f %%)'
              % (E[i], E[i + 1], nb[i], hb[i], ha[i], 100 * hb[i] / ha[i] if ha[i] > 0 else 0))
