"""Compare two autozygosity estimates of one cohort (two runs of PVC_AUTOZYGOSITY=estimate).

usage: compare_estimates.py <dir a> <dir b> <regions bed> [label]
Each dir holds params.toml (with [autozygosity]) and params.toml.autozygosity_segments.tsv.
Prints one summary line, and per-sample lines to <dir b>/compare.samples.tsv:
the autozygous share, switches per Mb, prior, and the per-site coefficient compared at every
1 kb of the regions (mean absolute difference; share on the same side of 0.5), where both
samples have segments.
"""

import bisect
import sys
import tomllib


def rows(path):
    with open(path, "rb") as handle:
        data = tomllib.load(handle)
    return {row["sample"]: row for row in data.get("autozygosity", {}).get("by_sample", [])}


def segments(path):
    samples = {}
    current = None
    with open(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "sample":
                current = {"mixture": float(parts[2]), "contigs": {}}
                samples[parts[1]] = current
            else:
                contig, position, value = parts[0], int(parts[1]), float(parts[2])
                current["contigs"].setdefault(contig, ([], []))
                current["contigs"][contig][0].append(position)
                current["contigs"][contig][1].append(value)
    return samples


def value_at(sample, contig, position):
    if contig not in sample["contigs"]:
        return sample["mixture"]
    starts, values = sample["contigs"][contig]
    index = bisect.bisect_right(starts, position) - 1
    return values[max(index, 0)]


def main():
    a, b = sys.argv[1], sys.argv[2]
    bed = [line.split()[:3] for line in open(sys.argv[3]) if line.strip()]
    grid = [(c, p) for c, s, e in bed for p in range(int(s) + 500, int(e), 1000)]
    label = sys.argv[4] if len(sys.argv) > 4 else b
    rows_a, rows_b = rows(f"{a}/params.toml"), rows(f"{b}/params.toml")
    seg_a = segments(f"{a}/params.toml.autozygosity_segments.tsv")
    seg_b = segments(f"{b}/params.toml.autozygosity_segments.tsv")
    out = open(f"{b}/compare.samples.tsv", "w")
    print("sample\tshare_a\tshare_b\tswitches_a\tswitches_b\tprior_a\tprior_b\tsites_a\tsites_b"
          "\tpoints\tmean_abs_diff\tsame_side", file=out)
    total_points = 0
    total_diff = 0.0
    total_same = 0
    prior_changes = 0
    share_diffs = []
    for name in rows_a:
        ra, rb = rows_a[name], rows_b.get(name)
        if rb is None:
            continue
        points = diff = same = 0
        sa, sb = seg_a.get(name), seg_b.get(name)
        if sa and sb and sa["contigs"] and sb["contigs"]:
            for contig, position in grid:
                va, vb = value_at(sa, contig, position), value_at(sb, contig, position)
                points += 1
                diff += abs(va - vb)
                same += (va >= 0.5) == (vb >= 0.5)
        total_points += points
        total_diff += diff
        total_same += same
        prior_changes += ra.get("prior") != rb.get("prior")
        share_diffs.append(abs(ra["autozygous_share"] - rb["autozygous_share"]))
        print(f"{name}\t{ra['autozygous_share']:.4f}\t{rb['autozygous_share']:.4f}"
              f"\t{ra.get('expected_switches_per_mb', float('nan')):.2f}"
              f"\t{rb.get('expected_switches_per_mb', float('nan')):.2f}"
              f"\t{ra.get('prior')}\t{rb.get('prior')}\t{ra['sites']}\t{rb['sites']}"
              f"\t{points}\t{diff / max(points, 1):.4f}\t{same / max(points, 1):.4f}", file=out)
    share_diffs.sort()
    n = len(share_diffs)
    print(f"{label}\tsamples={n}\tshare_diff_median={share_diffs[n // 2]:.4f}"
          f"\tshare_diff_max={share_diffs[-1]:.4f}\tprior_changes={prior_changes}"
          f"\tpoints={total_points}\tmean_abs_coef_diff={total_diff / max(total_points, 1):.4f}"
          f"\tsame_side={total_same / max(total_points, 1):.4f}")


if __name__ == "__main__":
    main()
