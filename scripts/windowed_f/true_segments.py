"""A segments file with the simulation's true coefficients (0.99 autozygous, 0 elsewhere), under the
header (fingerprints) of an estimated one, for the true-F arm.

    python true_segments.py <truth_segments.tsv> <estimated segments file> > <true segments file>
"""
import sys
from collections import defaultdict

truth = defaultdict(list)
with open(sys.argv[1]) as fh:
    next(fh)
    for line in fh:
        s, g, c, a, b, st, blk = line.rstrip("\n").split("\t")
        truth[s].append((c, int(a), 0.99 if st == "AZ" else 0.0))
samples = []
with open(sys.argv[2]) as fh:
    for line in fh:
        if line.startswith("##"):
            sys.stdout.write(line)
        elif line.startswith("sample\t"):
            samples.append(line.split("\t")[1])
for s in samples:
    rows = truth[s]
    az = sum(1 for r in rows if r[2] > 0.5)
    print(f"sample\t{s}\t{0.99 * az / max(1, len(rows)):.6f}\t{len(rows)}\tsegments")
    for c, a, f in rows:
        print(f"{c}\t{a}\t{f:.6f}")
