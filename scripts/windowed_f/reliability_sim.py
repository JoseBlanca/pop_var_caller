"""Does the fit's own reliability measure predict how good a sample's segments are? Score every
simulated run's samples against the truth.

    uv run --no-project python reliability_sim.py <sim dir> <out prefix> <run dir> [<run dir> ...]

For each run dir (tmp/sim/runs/<cohort>/<depth>, holding the kept emission file and the base/ and
az/ scores), refits each sample with examples/autozygosity_reliability (same model as the run) and
writes <out prefix>.samples.tsv, one row a sample:

- the reliability measures (from the fit alone);
- state accuracy: the share of the sample's sites where the leave-one-out probability of
  autozygous genome is on the truth's side of 0.5;
- boundary error: for each true boundary between autozygous and non-autozygous genome, the distance
  to the nearest place the predicted side changes; the median, and the share within 50 kb;
- net genotypes: (true hets found + true hom-alt found − false hets) with the segments, minus the
  same with the fallback (the genome-wide coefficient, arm base).

and <out prefix>.calibration.tsv: sites pooled by the probability's tenth, with the share truly
autozygous.
"""

import bisect
import csv
import os
import subprocess
import sys
from collections import defaultdict

TOOL = "/Users/jose/devel/pop_var_caller-windowed-f/target-host/release/examples/autozygosity_reliability"


def truth_states(sim):
    states = defaultdict(list)
    with open(f"{sim}/truth_segments.tsv") as fh:
        next(fh)
        for line in fh:
            s, g, c, a, b, st, blk = line.rstrip("\n").split("\t")
            states[(s, c)].append((int(a), int(b), st == "AZ"))
    for v in states.values():
        v.sort()
    return states


def is_az(states, s, c, pos):
    segs = states[(s, c)]
    i = bisect.bisect_right([x[0] for x in segs], pos) - 1
    return segs[max(i, 0)][2]


def boundaries(states, s, c):
    segs = states[(s, c)]
    return [segs[i][0] for i in range(1, len(segs)) if segs[i][2] != segs[i - 1][2]]


def net_correct(path):
    by = defaultdict(int)
    with open(path) as fh:
        next(fh)
        for line in fh:
            s, cl, t, c, n = line.rstrip("\n").split("\t")
            n = int(n)
            if t == "het" and c == "het":
                by[s] += n
            elif t == "homalt" and c == "homalt":
                by[s] += n
            elif t != "het" and c == "het":
                by[s] -= n
    return by


def main():
    sim, out = sys.argv[1], sys.argv[2]
    contigs = [line.split("\t")[0] for line in open(f"{sim}/reference.fa.fai")]
    states = truth_states(sim)
    rows = []
    calibration = defaultdict(lambda: [0, 0])
    for run in sys.argv[3:]:
        cohort, depth = run.rstrip("/").split("/")[-2:]
        names = sorted(f[:-4] for f in os.listdir(f"{run}/psps") if f.endswith(".psp"))
        per_sample, per_site = f"{run}/reliability.samples.tsv", f"{run}/reliability.sites.tsv"
        subprocess.run([TOOL, f"{run}/params.toml.autozygosity_emissions.bin", ",".join(names),
                        per_sample, per_site], check=True)
        measures = {r["sample"]: r for r in csv.DictReader(open(per_sample), delimiter="\t")}
        base = net_correct(f"{run}/base/score.genotypes.tsv")
        az = net_correct(f"{run}/az/score.genotypes.tsv")
        sites = defaultdict(list)
        with open(per_site) as fh:
            next(fh)
            for line in fh:
                s, c, pos, p, f = line.rstrip("\n").split("\t")
                sites[(s, contigs[int(c)])].append((int(pos), float(p)))
        for s in names:
            right = total = 0
            distances = []
            for c in contigs:
                lst = sites.get((s, c), [])
                change_points = []
                previous = None
                for pos, p in lst:
                    truth = is_az(states, s, c, pos)
                    right += (p > 0.5) == truth
                    total += 1
                    calibration[min(int(p * 10), 9)][0] += 1
                    calibration[min(int(p * 10), 9)][1] += truth
                    side = p > 0.5
                    if previous is not None and side != previous[1]:
                        change_points.append((previous[0] + pos) // 2)
                    previous = (pos, side)
                for b in boundaries(states, s, c):
                    if change_points:
                        i = bisect.bisect_left(change_points, b)
                        near = [abs(change_points[j] - b) for j in (i - 1, i) if 0 <= j < len(change_points)]
                        distances.append(min(near))
                    else:
                        distances.append(10**9)
            distances.sort()
            m = measures[s]
            rows.append(dict(
                cohort=cohort, depth=depth, sample=s, group=s.split("_")[0],
                decided_share=m["decided_share"], expected_switches_per_mb=m["expected_switches_per_mb"],
                likelihood_gain_per_site=m["likelihood_gain_per_site"], sites_per_mb=m["sites_per_mb"],
                reliable=m["reliable"], state_accuracy=f"{right / max(total, 1):.4f}",
                true_boundaries=len(distances),
                median_boundary_error=(distances[len(distances) // 2] if distances else ""),
                boundaries_within_50kb=(f"{sum(d <= 50_000 for d in distances) / len(distances):.3f}" if distances else ""),
                net_genotypes=az[s] - base[s]))
    with open(f"{out}.samples.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(f"{out}.calibration.tsv", "w") as fh:
        fh.write("probability_tenth\tsites\ttruly_autozygous_share\n")
        for k in range(10):
            n, t = calibration[k]
            fh.write(f"{k / 10:.1f}-{(k + 1) / 10:.1f}\t{n}\t{(t / n if n else float('nan')):.4f}\n")


if __name__ == "__main__":
    main()
