"""Changed genotypes between two runs at confident truth sites, by (truth, A, B), the way the
research's score_all.py picks truth (two full-depth runs agreeing at GQ >= 20).

    uv run --no-project python transitions_tomato1.py TRUTH1 TRUTH2 A B
"""
import importlib.util
import sys
from collections import Counter

spec = importlib.util.spec_from_file_location(
    "score_all", "/Users/jose/devel/pop_var_caller-local-inbreeding/scripts/local_inbreeding/score_all.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
HET = {"SRS3394606", "SRS3394707", "SRS3394598", "SRS3394701", "SRS3394699", "SRS3394698",
       "SRS3394697", "SRS3394695", "SRS3394641", "SRS3394641_SRR7279529"}
t1, t2, a, b = sys.argv[1:5]
s1, T1 = m.load(t1, True)
s2, T2 = m.load(t2, True)
sa, A = m.load(a, False)
sb, B = m.load(b, False)
samples = [s for s in s1 if s in s2 and s in sa and s in sb]
i1, i2, ia, ib = ({s: k for k, s in enumerate(x)} for x in (s1, s2, sa, sb))
c = Counter()
for key, row1 in T1.items():
    row2 = T2.get(key)
    if row1 is None or row2 is None:
        continue
    ra, rb = A.get(key), B.get(key)
    for s in samples:
        g1, q1 = row1[i1[s]]
        g2, q2 = row2[i2[s]]
        if g1 != g2 or g1 == "nc" or min(q1, q2) < 20:
            continue
        ga = ra[ia[s]] if ra else "nc"
        gb = rb[ib[s]] if rb else "nc"
        if ga != gb:
            c[("het-block" if s in HET else "other", g1, ga, gb)] += 1
print("runs\ttruth\tA\tB\tcount")
for k, n in sorted(c.items(), key=lambda kv: -kv[1]):
    print("\t".join(k) + f"\t{n}")
