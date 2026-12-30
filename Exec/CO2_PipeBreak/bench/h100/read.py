#!/usr/bin/env python3
# Summary of the H100 round. Usage: read.py OUT_DIR  (the directory with build.log, time.log, prof/; default ~/h100out)
# Prints build costs, the median of the two timed runs per configuration with the change against def, the plotfile
# comparisons, and the ncu key metrics per captured kernel.
import sys, os, re, csv, collections, statistics
out = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/h100out")
def lines(f):
    p = os.path.join(out, f); return open(p).read().splitlines() if os.path.exists(p) else []
print("== builds"); [print("  " + l) for l in lines("build.log") if re.search(r": \d+ s,|FAILED|tree ", l)]
t = collections.defaultdict(list)
for l in lines("time.log"):
    m = re.search(r" (o[24]) (\w+?)(_2)? \(.*exit 0, Run time w/o init = ([\d.]+)", l)
    if m: t[(m.group(1), m.group(2))].append(float(m.group(4)))
print("== timings (median of two runs, s; change against def at the same step count)")
for o in ("o2", "o4"):
    for k in sorted({k for (oo, k) in t if oo == o}):
        v = statistics.median(t[(o, k)])
        base = "rg2m64" if k.startswith("rg") else ("mtdef" if k.startswith("mt") else "def")
        b = statistics.median(t[(o, base)]) if (o, base) in t else None
        print(f"  {o} {k:9s} {v:8.3f}" + (f"  {100*(v/b-1):+6.1f} % vs {base}" if b and k != base else "") + f"   runs {t[(o,k)]}")
print("== answers"); [print("  " + l.split('fcompare ', 1)[1]) for l in lines("time.log") if "fcompare" in l]
print("== nsys"); [print("  " + l) for l in lines("prof.log") if l.startswith(" ") or "nsys o" in l]
pr = os.path.join(out, "prof")
for d in sorted(os.listdir(pr)) if os.path.isdir(pr) else []:
    f = os.path.join(pr, d, "raw.csv")
    if not d.startswith("ncu_") or not os.path.exists(f): continue
    rows = list(csv.reader(open(f)))
    if len(rows) < 3: print(f"== {d}: no data"); continue
    h = rows[0]; data = rows[2:]
    def col(name):
        return [r[h.index(name)] for r in data] if name in h else []
    print(f"== {d}: {len(data)} kernels")
    for name in ("launch__registers_per_thread", "gpu__time_duration.sum", "sm__warps_active.avg.pct_of_peak_sustained_active",
                 "sm__pipe_fp64_cycles_active.avg.pct_of_peak_sustained_active", "smsp__sass_inst_executed_op_local_ld.sum",
                 "dram__throughput.avg.pct_of_peak_sustained_elapsed", "smsp__thread_inst_executed_per_inst_executed.ratio"):
        print(f"  {name:62s} {' '.join(col(name))}")
