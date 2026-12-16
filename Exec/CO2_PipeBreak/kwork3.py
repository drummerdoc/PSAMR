"""kwork3.py run.log dx [step_lo step_hi] : 3-D version of kwork.py for the centre cell (off=0) of a line trace:
per stage, the in-cell E1 rate split into face fluctuations, flux difference dF1 and Sigma_1, summed over the
three directions; the alpha_1 change of the Kapila part K du (from d_alpha1 minus the fluctuation and advection
parts); and the omitted work -K sum_d P_d du_d dt/dx, RK3-weighted, per unit liquid mass."""
import re, sys
L = open(sys.argv[1], errors='replace').read().splitlines(); dx = float(sys.argv[2])
s0, s1 = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 10**9)
num = lambda s, k: float(re.search(r'\b' + k + r'=([-0-9.e+]+)', s).group(1))
W = (1/6, 1/6, 2/3); tot = 0.0; acc = {'fl': 0., 'dF': 0., 'sig': 0., 'all': 0.}
cur = {}; rows = []
for i, s in enumerate(L):
    m = re.match(r'\[FACE-TRACE\] step (\d+) stage (\d) dir (\d) off=0:', s)
    if m:
        st, sg, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
        if cur.get('key') != (st, sg): cur = {'key': (st, sg), 'dirs': {}}
        FEl = float(re.search(r'low face F_E=(\S+)', s).group(1)); FEh = float(re.search(r'high face F_E=(\S+)', s).group(1))
        X = float(re.search(r'-\(Fh-Fl\)/dx\*dt=(\S+)', s).group(1))
        lo = [float(x) for x in L[i+4].split('w=')[1].split(',')]; hi = [float(x) for x in L[i+5].split('w=')[1].split(',')]
        cl = L[i+2]; ul = float(re.search(r'lo\(.*? u%d=(\S+?)[ )]' % d, cl).group(1)); uh = float(re.search(r'hi\(.*? u%d=(\S+?)[ )]' % d, cl).group(1))
        cur['dirs'][d] = (lo, hi, X / (-(FEh - FEl) / dx) if FEh != FEl else None, 0.5 * (ul + uh))
        continue
    m = re.match(r'\[CELL-TRACE\] step (\d+) stage (\d) in off=0:', s)
    if m and cur.get('key') == (int(m.group(1)), int(m.group(2))):
        cur['m1'] = num(s, 'm1'); cur['m2'] = num(s, 'm2'); cur['ux'] = num(s, 'ux'); continue
    m = re.match(r'\[CELL-TRACE\] step (\d+) stage (\d) rate x c dt:', s)
    if m and cur.get('key') == (int(m.group(1)), int(m.group(2))) and 'm1' in cur and len(cur['dirs']) == 3:
        st, sg = cur['key']
        if not (s0 <= st <= s1): cur = {}; continue
        dA = num(s, 'd_alpha1'); dE1 = num(s, 'd_E1')
        dts = [v[2] for v in cur['dirs'].values() if v[2]]; dt = sorted(dts)[len(dts)//2]
        Y1 = cur['m1'] / (cur['m1'] + cur['m2']); Y2 = 1 - Y1
        fl = dF = sg1 = 0.0; adv = 0.0; PdU = 0.0; dU = 0.0
        for d, (lo, hi, _, ue) in cur['dirs'].items():
            u = cur['ux'] if d == 0 else ue; aH, aL, PH, PL = hi[12], lo[13], hi[10], lo[11]
            fl += -(lo[3] + hi[2]) / dx * dt
            dF += -(hi[6] - lo[8]) / dx * dt
            sg1 += u * (Y2 * (aH*PH - aL*PL) - Y1 * ((1-aH)*PH - (1-aL)*PL)) / dx * dt   # = -sig1/dx*dt
            adv += ((lo[1] + hi[0]) + u * (aH - aL)) / dx * dt
            du = hi[14] - lo[15]; dU += du; PdU += 0.5 * (PH + PL) * du
        Kdu_dt = dA + adv
        K = Kdu_dt / (dU * dt / dx) if dU != 0 else 0.0
        miss = -K * PdU * dt / dx
        w = W[sg - 1]; m1 = cur['m1']
        tot += w * miss / m1
        for k, v in (('fl', fl), ('dF', dF), ('sig', sg1), ('all', dE1)): acc[k] += w * v / m1
        if sg == 1 and st % 8 == 0:
            rows.append('step %4d  dt %.3e  dE1/m1: fluct %+8.2f dF1 %+9.2f Sigma1 %+9.2f (sum %+9.2f, traced %+9.2f) J/kg | K %+.3e  omitted %+8.2f J/kg | running omitted %+.3f kJ/kg' % (
                st, dt, fl/m1, dF/m1, sg1/m1, (fl+dF+sg1)/m1, dE1/m1, K, miss/m1, tot/1e3))
        cur = {}
print('\n'.join(rows))
print('RK3-weighted sums per unit liquid mass (kJ/kg): fluct %+.3f  dF1 %+.3f  Sigma1 %+.3f  traced dE1 %+.3f | omitted K-work %+.3f' % (
    acc['fl']/1e3, acc['dF']/1e3, acc['sig']/1e3, acc['all']/1e3, tot/1e3))
