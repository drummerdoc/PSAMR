# Per-kernel GPU time from nsys sqlite exports, keyed by the enclosing function of each lambda.
# Usage: kdiff.py A.sqlite [B.sqlite]  (one file: top kernels; two: largest changes B - A)
import sqlite3, sys, collections
import re
def key(n):
    m = re.search(r"\[with[^\]]*?(\w+(?:::\w+)*)\(", n)
    i = n.find("::[lambda")
    if i > 0:
        d=0; j=i-1
        while j>0:
            c=n[j]
            if c==')': d+=1
            elif c=='(': d-=1
            elif d==0 and c in ' ,<': break
            j-=1
        f=n[j+1:i]; f=f[:f.find('(')] if '(' in f else f
        m=re.search(r"\{lambda\([^)]*\)#(\d+)\}", n[i:]); return (f+"#"+(m.group(1) if m else "?"))[-60:]
    return n[:60]
def load(f):
    c = sqlite3.connect(f)
    s = dict(c.execute("select id, value from StringIds"))
    t = collections.Counter(); n = collections.Counter()
    for nm, d in c.execute("select demangledName, end-start from CUPTI_ACTIVITY_KIND_KERNEL"):
        k = key(s.get(nm, str(nm))); t[k] += d; n[k] += 1
    return t, n
if len(sys.argv) == 2:
    t, n = load(sys.argv[1]); T = sum(t.values())
    print(f"total kernel ms {T/1e6:.1f}")
    for k, v in t.most_common(14): print(f"{k:50s} {v/1e6:9.1f} ms {100*v/T:5.1f} % {n[k]:6d} launches")
    sys.exit(0)
a, na = load(sys.argv[1]); b, nb = load(sys.argv[2])
ta, tb = sum(a.values()), sum(b.values())
print(f"total kernel ms A {ta/1e6:.1f}  B {tb/1e6:.1f}  ({100*(tb-ta)/ta:+.1f} %)")
keys = sorted(set(a) | set(b), key=lambda k: -abs(b[k]-a[k]))
for k in keys[:14]:
    print(f"{k:60s} A {a[k]/1e6:9.1f} ({na[k]:5d})  B {b[k]/1e6:9.1f} ({nb[k]:5d})  d {(b[k]-a[k])/1e6:+8.1f} ms")
