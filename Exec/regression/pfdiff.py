import sys, glob, re, numpy as np
def pf_read(pf):
    H = open(pf + '/Header').read().split('\n'); nv = int(H[1]); names = H[2:2 + nv]
    t = float(H[2 + nv + 1]); out = {}
    for d in sorted(glob.glob(pf + '/Level_*')):
        lev = int(d.split('_')[-1]); fabs = []
        for fn in sorted(glob.glob(d + '/Cell_D_*')):
            b = open(fn, 'rb').read(); p = 0
            while p < len(b):
                e = b.index(b'\n', p); h = b[p:e].decode(); p = e + 1
                m = re.search(r'\(\((-?\d+),(-?\d+)\) \((-?\d+),(-?\d+)\) \([\d,]+\)\)\s+(\d+)\s*$', h)
                lo0, lo1, hi0, hi1, nc = map(int, m.groups()); nx, ny = hi0 - lo0 + 1, hi1 - lo1 + 1
                a = np.frombuffer(b[p:p + 8 * nx * ny * nc], '<f8').reshape(nc, ny, nx); p += 8 * nx * ny * nc
                fabs.append((lo0, lo1, hi0, hi1, a))
        X = max(f[2] for f in fabs) + 1; Y = max(f[3] for f in fabs) + 1
        D = np.full((nv, Y, X), np.nan)
        for lo0, lo1, hi0, hi1, a in fabs: D[:, lo1:hi1 + 1, lo0:hi0 + 1] = a
        out[lev] = D
    return names, t, out
A, B = sys.argv[1], sys.argv[2]
na, ta, Da = pf_read(A); nb, tb, Db = pf_read(B)
assert na == nb
print('%s  vs  %s' % (A, B)); print('  t = %.10e  %.10e  dt_rel = %.2e' % (ta, tb, (abs(ta-tb)/ta if ta else 0.0)))
for lev in sorted(Da):
    if lev not in Db: print('  level %d only in A' % lev); continue
    La, Lb = Da[lev], Db[lev]
    if La.shape != Lb.shape:
        Y = max(La.shape[1], Lb.shape[1]); X = max(La.shape[2], Lb.shape[2])
        def pad(L):
            P = np.full((L.shape[0], Y, X), np.nan); P[:, :L.shape[1], :L.shape[2]] = L; return P
        La, Lb = pad(La), pad(Lb)
    cov = ~np.isnan(La[0]) & ~np.isnan(Lb[0]); onlya = (~np.isnan(La[0]) & np.isnan(Lb[0])).sum(); onlyb = (np.isnan(La[0]) & ~np.isnan(Lb[0])).sum()
    print('  level %d: %d cells compared%s' % (lev, cov.sum(), '' if onlya + onlyb == 0 else ', %d covered only in A, %d only in B' % (onlya, onlyb)))
    print('  %-14s %12s %12s %12s' % ('var', 'max|d|', 'range', 'max|d|/range'))
    worst = 0.0
    for i, n in enumerate(na):
        a, b = La[i][cov], Lb[i][cov]; d = np.max(np.abs(a - b)) if a.size else 0.0; r = np.max(a) - np.min(a) if a.size else 0.0
        rel = d / r if r > 0 else 0.0; worst = max(worst, rel)
        print('  %-14s %12.4e %12.4e %12.2e' % (n, d, r, rel))
    print('  worst relative-to-range on level %d: %.2e' % (lev, worst))
