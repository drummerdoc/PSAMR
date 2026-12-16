#!/usr/bin/env python3
"""energy_survey.py -- domain totals of mass and total energy, and the volume,
mass and peak temperature of gas above 285 K, in bins of x (J5, section 11).

    python3 energy_survey.py PLT...
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask
XB = np.array([0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0])
for p in sys.argv[1:]:
    P = Plt(p); nb = len(XB) - 1
    M = np.zeros(nb); E = np.zeros(nb); V = np.zeros(nb); HV = np.zeros(nb); HM = np.zeros(nb); TM = np.zeros(nb); HE = np.zeros(nb)
    for L in range(P.finest + 1):
        dx = P.dx[L]; dV = dx[0] * dx[1] * dx[2]; files = {}
        for (lo, hi), (fn, off) in P.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, ['density', 'rho_E', 'Temp'])
            keep = ~covered_mask(P, L, lo, hi)
            x = P.lo[0] + (np.arange(lo[0], hi[0] + 1) + 0.5) * dx[0]
            xb = np.clip(np.searchsorted(XB, x, side='right') - 1, 0, nb - 1)
            hot = keep & (F['Temp'] > 285.0)
            for arr, val in ((M, F['density']), (E, F['rho_E']), (V, np.ones_like(F['density'])), (HV, np.where(hot, 1.0, 0.0)), (HM, np.where(hot, F['density'], 0.0)), (HE, np.where(hot, F['rho_E'], 0.0))):
                np.add.at(arr, xb, (np.where(keep, val, 0.0) * dV).sum(axis=(1, 2)))
            tm = np.where(hot, F['Temp'], 0.0).max(axis=(1, 2))
            np.maximum.at(TM, xb, tm)
        for f in files.values():
            f.close()
    print('%s t %.3f ms: mass %.4f kg  total energy %.6e J  gas above 285 K: %.4f m3, %.3f kg' % (os.path.basename(p), P.t * 1e3, M.sum(), E.sum(), HV.sum(), HM.sum()))
    for i in range(nb):
        print('   x %4.2f-%4.2f  mass %8.3f  E %.4e  hot vol %.4f m3 (%5.1f %%)  hot mass %7.3f  hot E %.3e  Tmax %6.1f' % (XB[i], XB[i + 1], M[i], E[i], HV[i], 100 * HV[i] / V[i], HM[i], HE[i], TM[i]))
