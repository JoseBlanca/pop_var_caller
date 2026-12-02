import csv, sys
from collections import Counter
def load(p):
    return {(r["contig"], r["start"], r["end"]): (r["period_class"], r["verdict"]) for r in csv.DictReader(open(p), delimiter="\t")}
arm, depth = sys.argv[1], sys.argv[2]
a = load(f"rescore/{arm}/{depth}/tract/verdicts.tsv"); b = load(f"rescore/{arm}/{depth}/covering/verdicts.tsv")
c = Counter()
for k in a:
    if a[k][1] != b[k][1] and "right" in (a[k][1], b[k][1]):
        c[(a[k][0], a[k][1], b[k][1])] += 1
        if len(sys.argv) > 3 and a[k][1] == "right": print(*k, a[k], b[k][1])
for k, v in sorted(c.items()): print(v, *k)
