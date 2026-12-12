# /// script
# dependencies = []
# ///
"""Sum score_all.py rows by block class, separately for the samples with het blocks in the regions
and for the rest.

usage: uv run summarise_scores.py SCORES.tsv
"""
import csv
import sys
from collections import Counter

HET_BLOCK_SAMPLES = {"SRS3394606", "SRS3394707", "SRS3394598", "SRS3394701", "SRS3394699", "SRS3394698",
                     "SRS3394697", "SRS3394695", "SRS3394641", "SRS3394641_SRR7279529"}
COLS = ["truth_het", "A_found", "B_found", "truth_hom", "A_false_het", "B_false_het",
        "truth_ref", "A_ref_het", "B_ref_het", "changed", "A_right", "B_right"]


def main(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    print("group\tclass\t" + "\t".join(COLS))
    for group, keep in (("het-block samples", lambda s: s in HET_BLOCK_SAMPLES),
                        ("other samples", lambda s: s not in HET_BLOCK_SAMPLES)):
        total = Counter()
        for cl in ("het", "mixed", "hom", "none"):
            c = Counter()
            for r in rows:
                if r["class"] == cl and keep(r["sample"]):
                    for k in COLS:
                        c[k] += int(r[k])
            total.update(c)
            if c["truth_het"] + c["truth_hom"] + c["truth_ref"]:
                print(f"{group}\t{cl}\t" + "\t".join(str(c[k]) for k in COLS))
        print(f"{group}\tall\t" + "\t".join(str(total[k]) for k in COLS))


if __name__ == "__main__":
    main(sys.argv[1])
