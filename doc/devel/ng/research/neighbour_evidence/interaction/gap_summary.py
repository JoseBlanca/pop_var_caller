"""Summary of gap_run.sh scores: per cohort and tag, SNP genotypes wrong with reads, wrong
without, true variants left uncalled without reads (as pivot_snp.txt), and hets wrong.

usage: gap_summary.py ROOT/gap/runs [cohort-dir-root]   — also prints the grid's default.on,
beagle and stitch rows from ROOT/cohort/<cohort>/score2.*.tsv for reference.
"""
import glob
import os
import sys
from collections import Counter


def summary(path):
    b = Counter()
    for line in list(open(path))[1:]:
        g, k, r, t, o, c = line.rstrip("\n").split("\t")
        if g == "ALL" or k != "SNP":
            continue
        c = int(c)
        wrong = o in ("called_ref", "called_alt", "called_het", "other")
        if wrong:
            b["w_" + r] += c
            b["w_" + t] += c
        if o == "missing" and t != "ref" and r == "without":
            b["u_wo"] += c
        if o == "right" and r == "without":
            b["right_wo"] += c
    return b


def main():
    runs = sys.argv[1]
    cohort_root = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(runs.rstrip("/")), "..", "cohort")
    print(f"{'cohort':16} {'tag':22} {'wrong':>7} {'w_with':>7} {'w_wo':>6} {'unc_wo':>7} {'right_wo':>8} {'het_w':>6} {'ref_w':>6} {'alt_w':>6}")
    for cdir in sorted(glob.glob(os.path.join(runs, "*"))):
        cohort = os.path.basename(cdir)
        rows = [("grid:on", os.path.join(cohort_root, cohort, "score2.default.on.tsv")),
                ("grid:beagle", os.path.join(cohort_root, cohort, "score2.beagle_phased.tsv")),
                ("grid:stitch", os.path.join(cohort_root, cohort, "score2.stitch_calls.tsv"))]
        rows += [(os.path.basename(os.path.dirname(p)), p) for p in sorted(glob.glob(os.path.join(cdir, "*", "score.tsv")))]
        for tag, p in rows:
            if not os.path.exists(p):
                continue
            b = summary(p)
            print(f"{cohort:16} {tag:22} {b['w_with'] + b['w_without']:7} {b['w_with']:7} {b['w_without']:6} {b['u_wo']:7} {b['right_wo']:8} {b['w_het']:6} {b['w_ref']:6} {b['w_alt']:6}")
        print()


if __name__ == "__main__":
    main()
