"""ledger.py (J5 plan section 12, the jet trace) run.log [off] [step_lo step_hi] : the traced cell's e1, rho1, alpha_1 changes attributed to
the operator whose [CELL-TRACE] label follows each change (J5 plan section 12). Hydro = 'stage s combined'."""
import re, sys
from collections import OrderedDict
log = sys.argv[1]; off = sys.argv[2] if len(sys.argv) > 2 else '0'
s0, s1 = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 10**9)
pat = re.compile(r'^\[CELL-TRACE\] step (\d+) (.*?)( off=(-?\d+))?( ghost)?: a1=(\S+) m1=(\S+) rho1=(\S+) e1=(\S+) \| m2=(\S+) rho2=(\S+) e2=(\S+)')
prev = None; tot = OrderedDict(); tl = []
def group(lbl):
    if 'combined' in lbl: return 'hydro (stage combined)'
    if lbl.startswith('stage') and lbl.endswith(' in'): return 'stage entry'
    return lbl
for line in open(log, errors='replace'):
    m = pat.match(line)
    if not m: continue
    o = m.group(4) or '0'
    if o != off or m.group(5): continue
    st = int(m.group(1)); lbl = m.group(2)
    a1, m1, r1, e1 = (float(m.group(k)) for k in (6, 7, 8, 9))
    if prev is not None and s0 <= st <= s1:
        g = group(lbl); d = tot.setdefault(g, [0.0, 0.0, 0.0, 0])
        d[0] += (e1 - prev[3]) / 1e3; d[1] += r1 - prev[2]; d[2] += a1 - prev[0]; d[3] += 1
    if lbl == 'stage 1 in': tl.append((st, a1, r1, e1 / 1e3))
    prev = (a1, m1, r1, e1)
print('cell off=%s, level steps %d..%d: summed change by label (e1 kJ/kg, rho1 kg/m3, alpha_1), count' % (off, s0, min(s1, tl[-1][0] if tl else s1)))
for g, d in sorted(tot.items(), key=lambda kv: -abs(kv[1][0])):
    if abs(d[0]) > 1e-6 or abs(d[1]) > 1e-6 or abs(d[2]) > 1e-12:
        print('  %-34s de1 %+10.3f  drho1 %+9.3f  da1 %+.3e  (%d)' % (g, d[0], d[1], d[2], d[3]))
print('timeline at stage-1 entry (every 8th level step):')
for st, a1, r1, e1 in tl:
    if s0 <= st <= s1 and st % 8 == 0: print('  step %4d  a1 %.5e  rho1 %8.2f  e1 %8.2f' % (st, a1, r1, e1))
