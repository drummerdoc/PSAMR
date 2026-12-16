#!/usr/bin/env python3
"""hot_gas.py -- what the gas above 285 K is: per level, its volume and the
percentiles of pressure, speed, temperature and alpha_1; and the same for all
gas at x > 1.5 m (J5, section 11).

    python3 hot_gas.py PLT...
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from j5_compare import Plt
from liq_dump import covered_mask
C = ['Temp', 'pressure', 'x_velocity', 'y_velocity', 'z_velocity', 'alpha_1', 'density']
for p in sys.argv[1:]:
    P = Plt(p)
    print('== %s t %.3f ms' % (os.path.basename(p), P.t * 1e3))
    allfar = {c: [] for c in ('T', 'P', 'u')}
    for L in range(P.finest + 1):
        dx = P.dx[L]; dV = dx[0] * dx[1] * dx[2]; files = {}
        H = {c: [] for c in ('T', 'P', 'u', 'a', 'x', 'r')}
        for (lo, hi), (fn, off) in P.boxes[L]:
            f = files.setdefault(fn, open(fn, 'rb'))
            F = P._fab(f, off, lo, hi, C)
            keep = ~covered_mask(P, L, lo, hi)
            X, Y, Z = np.meshgrid(*[P.lo[d] + (np.arange(lo[d], hi[d] + 1) + 0.5) * dx[d] for d in range(3)], indexing='ij')
            sp = np.sqrt(F['x_velocity'] ** 2 + F['y_velocity'] ** 2 + F['z_velocity'] ** 2)
            h = keep & (F['Temp'] > 285.0)
            for k, v in (('T', F['Temp']), ('P', F['pressure']), ('u', sp), ('a', F['alpha_1']), ('x', X), ('r', np.hypot(Y - 0.5, Z - 0.5))):
                H[k].append(v[h])
            far = keep & (X > 1.5)
            for k, v in (('T', F['Temp']), ('P', F['pressure']), ('u', sp)):
                allfar[k].append(v[far])
        for f in files.values():
            f.close()
        H = {k: np.concatenate(v) for k, v in H.items()}
        n = H['T'].size
        if n == 0:
            print('   level %d: no hot gas' % L); continue
        q = lambda a: '%.4g/%.4g/%.4g' % tuple(np.percentile(a, [5, 50, 95]))
        print('   level %d: hot vol %.4f m3  T %s  P %s  speed %s  alpha_1 max %.2e  x %s  r %s'
              % (L, n * dV, q(H['T']), q(H['P']), q(H['u']), H['a'].max(), q(H['x']), q(H['r'])))
    A = {k: np.concatenate(v) for k, v in allfar.items()}
    q = lambda a: '%.4g/%.4g/%.4g' % tuple(np.percentile(a, [5, 50, 95]))
    print('   all gas at x > 1.5 m: T %s  P %s  speed %s' % (q(A['T']), q(A['P']), q(A['u'])))
