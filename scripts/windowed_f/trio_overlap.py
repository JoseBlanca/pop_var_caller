"""Where HG002, HG003 and HG004 put their inbred-looking stretches on chromosome 20.

    uv run --no-project python trio_overlap.py <HG002 segments> <HG003 segments> <HG004 segments>

Each file is a segments file with the sample's segments forced (PVC_AUTOZYGOSITY_PRIOR=segments).
Every 1 kb of chr20, each sample is inbred-looking where its coefficient is 0.5 or more. Prints each
sample's share, and for each pair the share both are inbred-looking against the product of their
shares (what independent placement would give), and the share of HG002's inbred-looking positions
that one or both parents share.

HG002's parents are not related, so a stretch the child inherited identical by descent from both is
rare, and has no reason to sit where either parent's own stretches sit. Stretches that coincide
across the three, far above independence, are where the population's haplotypes make any genome
homozygous, which allele frequencies would expect.
"""

import bisect
import sys

END = 64_444_167


def load(path):
    starts, values = [], []
    with open(path) as handle:
        for line in handle:
            if line.startswith("##") or line.startswith("sample"):
                continue
            contig, start, value = line.rstrip("\n").split("\t")
            if contig == "chr20":
                starts.append(int(start))
                values.append(float(value))
    return starts, values


def inbred_at(sample, position):
    starts, values = sample
    index = bisect.bisect_right(starts, position) - 1
    return values[max(index, 0)] >= 0.5


def main():
    names = ["HG002", "HG003", "HG004"]
    samples = [load(path) for path in sys.argv[1:4]]
    grid = range(500, END, 1000)
    calls = [[inbred_at(s, p) for p in grid] for s in samples]
    n = len(calls[0])
    share = [sum(c) / n for c in calls]
    for name, s in zip(names, share):
        print(f"{name}\tinbred-looking share {s:.4f}")
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        both = sum(a and b for a, b in zip(calls[i], calls[j])) / n
        print(f"{names[i]}+{names[j]}\tboth {both:.4f}\tindependent {share[i] * share[j]:.4f}"
              f"\tratio {both / max(share[i] * share[j], 1e-12):.2f}")
    child = sum(calls[0])
    either = sum(c and (f or m) for c, f, m in zip(*calls))
    both_parents = sum(c and f and m for c, f, m in zip(*calls))
    print(f"HG002 inbred-looking positions: {child}; shared with at least one parent {either / child:.3f}"
          f" (independent {1 - (1 - share[1]) * (1 - share[2]):.3f}); with both {both_parents / child:.3f}"
          f" (independent {share[1] * share[2]:.3f})")
    all_three = sum(c and f and m for c, f, m in zip(*calls)) / n
    print(f"all three\t{all_three:.4f}\tindependent {share[0] * share[1] * share[2]:.4f}")


if __name__ == "__main__":
    main()
