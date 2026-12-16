#!/usr/bin/env python3
"""liq_dump.py -- every Independent-liquid cell of a 3-D plotfile, for the
phase-state survey of J5 (docs/PLAN_jet3d.md section 10).

    python3 liq_dump.py OUT.npz PLT

Walks every level and keeps the cells not covered by a finer level where
alpha_1 > 0.02 and alpha1_rho1 > 0 (j5_compare's Independent liquid).  Writes
per cell: level, cell-centre x y z, alpha_1, rho_1, e_1, rho_2, e_2 (phase
internal energies with the mixture kinetic energy removed, J/kg), mixture
Temp and pressure.  Also prints the counts per level and the number of cells
anywhere (any alpha) whose mixture temperature exceeds 285 K.
Uses j5_compare.Plt; reads one box at a time.
"""
import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from j5_compare import Plt, A_INDEP

C = ['alpha_1', 'alpha1_rho1', 'alpha2_rho2', 'alpha1_rho1_E1', 'alpha2_rho2_E2',
     'x_velocity', 'y_velocity', 'z_velocity', 'Temp', 'pressure']


def covered_mask(P, L, lo, hi):
    """True where a level-(L+1) box covers the level-L cell (refinement 2)."""
    n = [hi[d] - lo[d] + 1 for d in range(3)]
    m = np.zeros(n, bool)
    if L == P.finest:
        return m
    for (flo, fhi), _ in P.boxes[L + 1]:
        a = [max(flo[d] // 2, lo[d]) for d in range(3)]
        b = [min(fhi[d] // 2, hi[d]) for d in range(3)]
        if any(a[d] > b[d] for d in range(3)):
            continue
        m[tuple(slice(a[d] - lo[d], b[d] - lo[d] + 1) for d in range(3))] = True
    return m


def main():
    out, p = sys.argv[1], sys.argv[2]
    P = Plt(p)
    cols = {k: [] for k in ('lev', 'x', 'y', 'z', 'a1', 'r1', 'e1', 'r2', 'e2', 'T', 'P')}
    hot = 0
    for L in range(P.finest + 1):
        files = {}
        nl = 0
        for (lo, hi), (fn, off) in P.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, C)
            cov = covered_mask(P, L, lo, hi)
            hot += int(((F['Temp'] > 285.0) & ~cov).sum())
            m = (F['alpha_1'] > A_INDEP) & (F['alpha1_rho1'] > 0) & ~cov
            if not m.any():
                continue
            ke = 0.5 * (F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
            a1 = F['alpha_1'][m]
            r1 = F['alpha1_rho1'][m] / a1
            a2 = 1.0 - a1
            r2 = F['alpha2_rho2'][m] / a2
            e1 = F['alpha1_rho1_E1'][m] / F['alpha1_rho1'][m] - ke[m]
            e2 = F['alpha2_rho2_E2'][m] / F['alpha2_rho2'][m] - ke[m]
            idx = np.nonzero(m)
            dx = P.dx[L]
            for d, k in enumerate('xyz'):
                cols[k].append(P.lo[d] + (idx[d] + lo[d] + 0.5) * dx[d])
            for k, v in (('a1', a1), ('r1', r1), ('e1', e1), ('r2', r2), ('e2', e2),
                         ('T', F['Temp'][m]), ('P', F['pressure'][m])):
                cols[k].append(v)
            cols['lev'].append(np.full(a1.size, L, np.int8))
            nl += a1.size
        for f in files.values():
            f.close()
        print('%s t %.6e level %d: %d Independent-liquid cells' % (p, P.t, L, nl))
    print('%s cells with mixture T > 285 K: %d' % (p, hot))
    np.savez_compressed(out, t=P.t, **{k: np.concatenate(v) if v else np.array([]) for k, v in cols.items()})


if __name__ == '__main__':
    main()
