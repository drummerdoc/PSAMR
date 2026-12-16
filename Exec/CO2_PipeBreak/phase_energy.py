#!/usr/bin/env python3
"""phase_energy.py -- each phase's mass and internal energy in bins of x
(uncovered cells, every level), and a mass-weighted sample of the liquid
wherever alpha_1 > 1e-6, for a branch inversion (J5, section 11).

    python3 phase_energy.py OUT.npz PLT

e_k = alpha_k rho_k E_k / (alpha_k rho_k) - |u|^2 / 2.
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask
XB = np.array([0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0])
C = ['alpha_1', 'alpha1_rho1', 'alpha2_rho2', 'alpha1_rho1_E1', 'alpha2_rho2_E2', 'x_velocity', 'y_velocity', 'z_velocity']
out, p = sys.argv[1], sys.argv[2]
P = Plt(p); nb = len(XB) - 1
M1 = np.zeros(nb); U1 = np.zeros(nb); M2 = np.zeros(nb); U2 = np.zeros(nb)
S = {k: [] for k in ('w', 'a1', 'r1', 'e1', 'r2', 'e2', 'x')}
rng = np.random.default_rng(1)
for L in range(P.finest + 1):
    dx = P.dx[L]; dV = dx[0] * dx[1] * dx[2]; files = {}
    for (lo, hi), (fn, off) in P.boxes[L]:
        f = files.setdefault(fn, open(fn, 'rb'))
        F = P._fab(f, off, lo, hi, C)
        keep = ~covered_mask(P, L, lo, hi)
        x = P.lo[0] + (np.arange(lo[0], hi[0] + 1) + 0.5) * dx[0]
        xb = np.clip(np.searchsorted(XB, x, side='right') - 1, 0, nb - 1)
        ke = 0.5 * (F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
        m1 = np.where(keep, F['alpha1_rho1'], 0.0) * dV; m2 = np.where(keep, F['alpha2_rho2'], 0.0) * dV
        u1 = np.where(keep, F['alpha1_rho1_E1'] - F['alpha1_rho1'] * ke, 0.0) * dV
        u2 = np.where(keep, F['alpha2_rho2_E2'] - F['alpha2_rho2'] * ke, 0.0) * dV
        for A, v in ((M1, m1), (U1, u1), (M2, m2), (U2, u2)):
            np.add.at(A, xb, v.sum(axis=(1, 2)))
        s = keep & (F['alpha_1'] > 1e-6) & (F['alpha1_rho1'] > 0)
        if s.any():
            X = np.broadcast_to(x[:, None, None], s.shape)
            # keep each cell with probability proportional to its liquid mass (cap 1)
            pk = np.minimum(1.0, m1[s] / 2e-6)
            t = rng.random(pk.size) < pk
            a1 = F['alpha_1'][s][t]
            S['w'].append(m1[s][t] / pk[t]); S['a1'].append(a1)
            S['r1'].append(F['alpha1_rho1'][s][t] / a1)
            S['e1'].append(F['alpha1_rho1_E1'][s][t] / F['alpha1_rho1'][s][t] - ke[s][t])
            S['r2'].append(F['alpha2_rho2'][s][t] / (1 - a1))
            S['e2'].append(F['alpha2_rho2_E2'][s][t] / F['alpha2_rho2'][s][t] - ke[s][t])
            S['x'].append(X[s][t])
    for f in files.values():
        f.close()
print('%s t %.3f ms: liquid %.4f kg, e1 %.2f kJ/kg | vapour %.3f kg, e2 %.3f kJ/kg | internal energy liquid %.4e vapour %.4e J'
      % (os.path.basename(p), P.t * 1e3, M1.sum(), U1.sum() / M1.sum() / 1e3, M2.sum(), U2.sum() / M2.sum() / 1e3, U1.sum(), U2.sum()))
for i in range(nb):
    print('   x %4.2f-%4.2f  liquid %.4f kg e1 %8.2f | vapour %7.3f kg e2 %7.3f kJ/kg' % (XB[i], XB[i + 1], M1[i], U1[i] / max(M1[i], 1e-30) / 1e3, M2[i], U2[i] / M2[i] / 1e3))
np.savez_compressed(out, t=P.t, **{k: np.concatenate(v) for k, v in S.items()})
