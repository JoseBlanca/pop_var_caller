"""Summarise fix A's STR locus at each loss tract from --explain-loci output."""
import csv, glob, gzip, os, sys
from collections import Counter
cls = {}
for l in open("losses.cls2.tsv"):
    f = l.rstrip("\n").split("\t"); cls[(f[0], f[1])] = (f[3], f[4], f[5])
rows = []
for d in sorted(glob.glob("explain_all/*")):
    c, s = os.path.basename(d).rsplit("_", 1)
    period, cat, rec = cls.get((c, s), ("?", "?", ""))
    tsv = os.path.join(d, "after.explain.tsv")
    if not os.path.exists(tsv): continue
    loci = {}
    for l in open(tsv):
        if l.startswith("#") or l.startswith("contig"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 8: continue
        loci.setdefault((f[1], f[2]), []).append(f[3:])
    # the STR locus: a repeat_bundle/repeat_tract locus overlapping the tract
    S = int(s)
    best = None
    for (a, b), facts in loci.items():
        kinds = [x[3] for x in facts if x[0] == "locus"]
        if not any(k.startswith("repeat") for k in kinds): continue
        if int(a) <= S + 2 and int(b) >= S + 2:
            best = ((a, b), facts); break
    if best is None:
        rows.append((c, s, period, cat, "no STR locus built", "", "", "", "", "", "")); continue
    (a, b), facts = best
    complete = sum(int(x[3]) for x in facts if x[0] == "evidence" and "witness=complete" in x[4])
    partial = sum(int(x[3]) for x in facts if x[0] == "evidence" and "witness=partial" in x[4])
    withN = sum(int(x[3]) for x in facts if x[0] == "evidence" and "witness=complete" in x[4] and "N" in x[2])
    noc = next((x[4].split("=")[1] for x in facts if x[0] == "callable"), "")
    kept = [x for x in facts if x[0] == "allele" and x[3].startswith("kept")]
    fr = sum(1 for x in kept if "flank_and_repeat" in x[4])
    gt = next((x[3] for x in facts if x[0] == "genotype"), "")
    outc = next((x[3] for x in facts if x[0] == "outcome"), "")
    rows.append((c, s, period, cat, outc, str(complete), str(withN), str(partial), noc, f"{len(kept)} kept ({fr} flank+repeat)", gt))
w = csv.writer(sys.stdout, delimiter="\t")
w.writerow(["contig", "start", "class", "category", "outcome", "complete_reads", "complete_with_unknown", "partial_reads", "reads_on_no_candidate", "candidates", "genotype"])
for r in rows: w.writerow(r)
