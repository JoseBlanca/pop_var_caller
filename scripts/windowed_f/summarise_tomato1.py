"""Sum the research's score_all.py output the way its report §4.3 does: the 10 runs with
heterozygous blocks by block class, and the other 53 runs together.

    uv run --no-project python summarise_tomato1.py <score.tsv>
"""
import csv
import sys
from collections import defaultdict

HET = {"SRS3394606", "SRS3394707", "SRS3394598", "SRS3394701", "SRS3394699", "SRS3394698",
       "SRS3394697", "SRS3394695", "SRS3394641", "SRS3394641_SRR7279529"}
COLS = ["truth_het", "A_found", "B_found", "truth_hom", "A_false_het", "B_false_het",
        "truth_ref", "A_ref_het", "B_ref_het", "changed", "A_right", "B_right"]
t = defaultdict(lambda: defaultdict(int))
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    key = ("het-block", r["class"]) if r["sample"] in HET else ("other", "all")
    for c in COLS:
        t[key][c] += int(r[c])
        t[("all", "all")][c] += int(r[c])
print("runs\tclass\t" + "\t".join(COLS))
for k in sorted(t):
    print(f"{k[0]}\t{k[1]}\t" + "\t".join(str(t[k][c]) for c in COLS))
