"""One line per (cohort, call set, sample group): SNP genotype outcomes, from score.*.tsv.

usage: aggregate.py ROOT/cohort [kind]   (kind SNP by default; indel)
Columns: het right / het called hom / het not called (missing + no record) / hom-alt wrong /
ref called variant / false-site genotypes / all wrong, then the same split with reads / without.
"""
import glob
import os
import sys
from collections import Counter, defaultdict

root = sys.argv[1]
kind = sys.argv[2] if len(sys.argv) > 2 else "SNP"
rows = []
for path in sorted(glob.glob(os.path.join(root, "*", "score2.*.tsv"))):
    cohort = os.path.basename(os.path.dirname(path))
    callset = os.path.basename(path)[len("score2."):-len(".tsv")]
    by = defaultdict(Counter)
    for line in list(open(path))[1:]:
        g, k, r, t, o, c = line.rstrip("\n").split("\t")
        c = int(c)
        for grp in (g, "ALL"):
            b = by[grp]
            if o == "false_site":
                b["false_site"] += c
                continue
            if k != kind:
                continue
            wrong = o in ("called_ref", "called_alt", "called_het", "other")
            b[f"{t}_{o}"] += c
            if wrong:
                b[f"wrong_{r}"] += c
            if o in ("missing", "no_record") and t != "ref":
                b[f"nocall_{r}"] += c
    for grp, b in by.items():
        if grp != "ALL" and len(by) == 2:
            continue
        het_wrong = sum(b[f"het_{o}"] for o in ("called_ref", "called_alt", "other"))
        rows.append((cohort, callset, grp, b["het_right"], het_wrong,
                     b["het_missing"] + b["het_no_record"],
                     sum(b[f"alt_{o}"] for o in ("called_ref", "called_het", "other")),
                     b["ref_called_het"] + b["ref_called_alt"] + b["ref_other"], b["false_site"],
                     b["wrong_with"], b["wrong_without"], b["nocall_with"], b["nocall_without"]))
head = ("cohort", "callset", "group", "het_ok", "het_wrong", "het_nocall", "alt_wrong",
        "ref_as_var", "false_site", "wrong_w", "wrong_wo", "nocall_w", "nocall_wo")
print("\t".join(head))
for r in rows:
    print("\t".join(map(str, r)))
