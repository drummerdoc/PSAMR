# Steady-step GPU idle from an nsys sqlite (second estTimeStep window). Usage: kidle.py DIR
import sqlite3, glob, sys, collections, re
db = sqlite3.connect(glob.glob(sys.argv[1] + "/*.sqlite")[0])
S = dict(db.execute("select id,value from StringIds").fetchall())
k = db.execute("select start,end,demangledName from CUPTI_ACTIVITY_KIND_KERNEL order by start").fetchall()
est = [s for s, e, n in k if "estTimeStep" in S.get(n, "")]
marks = []
for s in est:
    if not marks or s - marks[-1] > 50e6: marks.append(s)
a, b = marks[1], marks[2]
kk = [(s, e, n) for s, e, n in k if a <= s < b]
busy = 0; cs = ce = None; gaps = []
for s, e, n in kk:
    if cs is None: cs, ce = s, e
    elif s > ce: busy += ce - cs; gaps.append(s - ce); cs, ce = s, e
    else: ce = max(ce, e)
busy += ce - cs
def tag(n):
    m = re.findall(r"(PSAMR::[A-Za-z_]+)\(", S.get(n, ""))
    return m[0] if m else "other"
c = collections.Counter(tag(n) for s, e, n in kk)
print(f"steady step {(b-a)/1e6:.1f} ms, kernels {len(kk)}, idle {100*(1-busy/(b-a)):.1f} % ({sum(gaps)/1e6:.1f} ms); "
      + ", ".join(f"{t} {c[t]}" for t in ("PSAMR::enforce_min_density", "PSAMR::reset_internal_energy", "PSAMR::clean_state", "PSAMR::normalize_species", "PSAMR::fill_grav_source")))
