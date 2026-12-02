import csv, re
from collections import Counter
rows = list(csv.DictReader(open("sites319.out.tsv"), delimiter="\t"))
c = Counter()
def truth_changes(s):
    if s == "-": return []
    out = []
    for item in s.split(";"):
        p, ra, g = item.split(" ")
        r, a = ra.split(">")
        alts = a.split(",")
        for x in g.replace("|", "/").split("/"):
            if x in (".", "0"): continue
            aa = alts[int(x) - 1]
            if len(aa) != len(r): out.append(len(aa) - len(r))
    return sorted(out)
for r in rows:
    pv = eval(r["pvc_changes"]); tc = truth_changes(r["whole_truth_near"])
    truth = "uncut truth: same indel" if tc == pv else ("uncut truth: no record" if r["whole_truth_near"] == "-" else ("uncut truth: indel, other length" if tc else "uncut truth: SNP only"))
    c[("indel in confident region", r["in_region"])] += 1
    c[("run vs region", r["run_in_region"])] += 1
    c[(r["in_region"], truth)] += 1
    for a in ("gatk", "deepvariant", "freebayes", "hipstr"):
        c[(a, r["in_region"], "same" if r[a] == "same" else ("none" if r[a] == "none" else "other"))] += 1
    if r["in_region"] == "yes": print(r["contig"], r["pos"], r["region"], r["whole_truth_near"], r["pvc_changes"], r["gatk"], r["deepvariant"], r["freebayes"], r["hipstr"])
for k, v in sorted(c.items()): print(v, k)
