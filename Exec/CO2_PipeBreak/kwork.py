"""kwork.py run.log dx : from a one-direction order-4 cell trace (PSAMR.ps_trace_cell, ps_trace_prec > 9; J5 plan section 12, E2(b)), the E1 work that the
in-cell term's Kapila part of the alpha_1 rate (K du) would carry, -P_bar * (K du) dt/dx per stage,
summed with the RK3 Shu-Osher weights (1/6, 1/6, 2/3) and divided by m1: the e1 the in-cell term omits."""
import re, sys
L = open(sys.argv[1]).read().splitlines(); dx = float(sys.argv[2])
num = lambda s, k: float(re.search(r'\b' + k + r'=([-0-9.e+]+)', s).group(1))
W = (1/6, 1/6, 2/3); tot = 0.0; totE = 0.0; rows = []
i = 0; cur = {}
while i < len(L):
    s = L[i]
    m = re.match(r'\[FACE-TRACE\] step (\d+) stage (\d) dir 0:', s)
    if m:
        st, sg = int(m.group(1)), int(m.group(2))
        lo = [float(x) for x in L[i+4].split('w=')[1].split(',')]
        hi = [float(x) for x in L[i+5].split('w=')[1].split(',')]
        cur = dict(step=st, stage=sg, lo=lo, hi=hi)
    m = re.match(r'\[CELL-TRACE\] step (\d+) stage (\d) in:', s)
    if m and cur: cur['m1'] = num(s, 'm1'); cur['m2'] = num(s, 'm2'); cur['u'] = num(s, 'ux'); cur['a1'] = num(s, 'a1')
    m = re.match(r'\[CELL-TRACE\] step (\d+) stage (\d) rate x c dt:', s)
    if m and cur and 'm1' in cur:
        dA = num(s, 'd_alpha1'); dE1 = num(s, 'd_E1')
        lo, hi, u = cur['lo'], cur['hi'], cur['u']
        Y1 = cur['m1'] / (cur['m1'] + cur['m2']); Y2 = 1 - Y1
        aH, aL, PH, PL = hi[12], lo[13], hi[10], lo[11]
        dF1 = hi[6] - lo[8]
        sig1 = -u * (Y2 * (aH*PH - aL*PL) - Y1 * ((1-aH)*PH - (1-aL)*PL))
        rateE1 = -((lo[3] + hi[2]) + dF1 + sig1) / dx
        if abs(rateE1) > 0 and dE1 != 0:
            dt = dE1 / rateE1
            Kdu_dt = dA + ((lo[1] + hi[0]) + u * (aH - aL)) / dx * dt   # alpha_1 change from the K du part
            miss = -0.5 * (PH + PL) * Kdu_dt                              # E1 the in-cell term would add
            w = W[cur['stage'] - 1]
            tot += w * miss / cur['m1']; totE += w * dE1 / cur['m1']
            if cur['step'] % 50 == 0 and cur['stage'] == 1:
                rows.append('step %d: dt %.3e  K du dt/dx %.3e  missing E1 %.3e J/m3 (%.2e of the stage d_E1)  running sum %.4f kJ/kg' % (cur['step'], dt, Kdu_dt, miss, miss / dE1, tot / 1e3))
        cur = {}
    i += 1
print('\n'.join(rows))
print('omitted e1 work summed over the run: %+.4f kJ/kg' % (tot / 1e3))
