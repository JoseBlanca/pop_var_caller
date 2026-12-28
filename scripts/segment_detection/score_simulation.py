"""Score segments found by examples/segment_detection.rs against the simulation's truth.

usage: score_simulation.py <simulation dir> <prefix> [detail]

Reports, over the samples in <prefix>.samples.tsv: planted duplications found and missed by
carriers, bases wrongly called duplicated (inside introgressed blocks apart), true variants that
fall inside called segments, and the inbreeding coefficients against the truth.
"""
import gzip
import json
import sys
from collections import defaultdict

sim, prefix = sys.argv[1:3]
detail = len(sys.argv) > 3
plan = json.load(open(f"{sim}/plan.json"))
rows = [line.rstrip("\n").split("\t") for line in open(prefix + ".samples.tsv")][1:]
samples = [r[0] for r in rows]
called = defaultdict(list)
for line in list(open(prefix + ".duplicated.tsv"))[1:]:
    f = line.split("\t")
    called[f[0]].append((int(f[2]) - 1, int(f[3])))
over = lambda a, b, c, d: max(0, min(b, d) - max(a, c))
length = plan["length"]
dups = [g for g in plan["segments"] if g["kind"] == "duplication"]
intro = [g for g in plan["segments"] if g["kind"] == "introgression"]

print(f"{'segment':8}{'length':>8}{'diverg':>8}{'alt1':>5}{'carriers':>9}{'found':>6}{'cover':>7}{'false':>6}{'het':>6}{'hom':>6}")
total = [0] * 6
by = defaultdict(lambda: [0, 0])
for g in dups:
    L = g["end"] - g["start"]
    found = false = carriers = covered = 0
    split = {1: [0, 0], 2: [0, 0]}
    for s in samples:
        bp = sum(over(a, b, g["start"], g["end"]) for a, b in called[s])
        hit = bp >= L / 2
        state = g["state"][s]
        if state:
            carriers += 1
            covered += bp
            found += hit
            split[state][0] += hit
            split[state][1] += 1
            by[("copies", 2 + state)][0] += hit; by[("copies", 2 + state)][1] += 1
            for key in (("divergence", g["divergence"]), ("length", L), ("one-copy samples vary", g.get("one_copy_alternative", 0) > 0), ("carriers in 30", round(30 * g["frequency"]))):
                by[key][0] += hit; by[key][1] += 1
        else:
            false += hit
    total[0] += found; total[1] += carriers; total[2] += false; total[3] += len(samples) - carriers
    total[4] += covered; total[5] += carriers * L
    if detail:
        print(f"{g['id']:8}{L:8}{g['divergence']:8}{g.get('one_copy_alternative', 0):5}{carriers:9}{found:6}{covered / max(1, carriers * L):7.2f}{false:6}{split[1][0]:3}/{split[1][1]:<2}{split[2][0]:3}/{split[2][1]:<2}")
print(f"all: carriers found {total[0]} of {total[1]}, bases of theirs {total[4] / max(1, total[5]):.3f}; non-carriers called {total[2]} of {total[3]}")
for key, (hit, n) in sorted(by.items(), key=str):
    print(f"  {key[0]} {key[1]}: {hit} of {n}")

outside = inside = inside_bases = 0
wrong = []
for s in samples:
    for a, b in called[s]:
        planted = sum(over(a, b, g["start"], g["end"]) for g in dups if g["state"][s])
        # a planted segment's edges are not at a window's edge
        edge = sum(over(a, b, g["start"] - 500, g["end"] + 500) for g in dups if g["state"][s])
        bad = max(0, (b - a) - edge)
        carried = [g for g in intro if g["state"][s]]
        blocks = sum(over(a, b, g["start"], g["end"]) for g in carried)
        inside += min(bad, blocks); outside += bad - min(bad, blocks)
        if bad > 0: wrong.append((s, a, b, bad, "het block" if any(g["state"][s] == 1 and over(a, b, g["start"], g["end"]) for g in carried) else "hom block" if blocks else "-"))
blocks = sum(g["end"] - g["start"] for g in intro for s in samples if g["state"][s])
print(f"wrongly duplicated bases: {inside} of {blocks} inside introgressed blocks, {outside} of {len(samples) * length - blocks} elsewhere; {len(wrong)} segments")
if detail:
    for w in wrong[:12]: print("   ", *w)

# true variants of each sample inside its called segments, by whether it carries the duplication there
names, lost, all_variants = None, [0, 0, 0], 0
for line in gzip.open(f"{sim}/truth.vcf.gz", "rt"):
    if line.startswith("##"): continue
    f = line.rstrip("\n").split("\t")
    if line.startswith("#"):
        names = {n: i for i, n in enumerate(f)}; continue
    p = int(f[1]) - 1
    for s in samples:
        if "1" in f[names[s]]:
            all_variants += 1
            if any(a <= p < b for a, b in called[s]):
                carrier = any(g["start"] <= p < g["end"] and g["state"][s] for g in dups)
                block = any(g["start"] <= p < g["end"] and g["state"][s] for g in intro)
                lost[0 if carrier else 1 if block else 2] += 1
print(f"true variants inside called segments: {lost[0]} in carriers of the duplication, {lost[1]} in introgressed blocks, {lost[2]} elsewhere, of {all_variants}")

# inbreeding: the truth is the inbreeding each cluster of background variants was drawn with, off the heterozygous blocks
worst = 0
values = []
for r in rows:
    het = sum(g["end"] - g["start"] for g in intro if g["state"][r[0]] == 1)
    truth = plan["settings"]["background"]["inbreeding"] * (1 - het / length)
    values.append((float(r[1]), truth, r[0], r[2]))
    worst = max(worst, abs(float(r[1]) - truth))
print(f"inbreeding: largest difference from the truth {worst:.3f}, mean {sum(v[0] - v[1] for v in values) / len(values):+.3f}")
