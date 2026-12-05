"""Per-tract verdict transitions between two runs. usage: transitions.py <base verdicts> <new verdicts>"""
import collections, csv, sys
def load(p):
    with open(p) as fh:
        return {(r["contig"], r["start"], r["end"]): r["verdict"] for r in csv.DictReader(fh, delimiter="\t") if r["period_class"] != "flagged_truth_error"}
a, b = load(sys.argv[1]), load(sys.argv[2])
t = collections.Counter((a.get(k, "absent"), b.get(k, "absent")) for k in set(a) | set(b))
for (x, y), n in sorted(t.items(), key=lambda kv: -kv[1]):
    if x != y:
        print(f"{n:6d}  {x} -> {y}")
