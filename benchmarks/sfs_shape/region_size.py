"""Simulated regions: does a region's own spectrum beat the genome-wide blend, by how many true
variable sites the region's training half holds?

    uv run --no-project --with numpy python region_size.py <regions dir>

Per region: nats on its held-out half (region version minus the genome-wide blend). Bins pool every
scenario, sample count, depth and region size in the directory.
"""
import glob, json, sys
import numpy as np

recs = []
for f in glob.glob(sys.argv[1] + "/*_r*.json"):
    r = json.load(open(f)); bp = int(f.rsplit("_r", 1)[1][:-5])
    z = np.load(f.rsplit("_r", 1)[0] + ".npz")
    pos = z["position"].astype(np.int64); var = z["cohort_alt_true"] > 0
    train = (pos // 20000) % 2 == 0
    reg = pos // bp
    ntr = dict(zip(*np.unique(reg[var & train], return_counts=True)))
    nte = dict(zip(*np.unique(reg[var & ~train], return_counts=True)))
    for row in r["regions"]:
        k = row["region"]  # contig code 0 in simulations
        s = row["scores"]
        recs.append((ntr.get(k, 0), nte.get(k, 0), s["region_blend_to_genome"] - s["genome_blend"],
                     s["region_empirical"] - s["genome_blend"], s["region_theory"] - s["genome_blend"],
                     f.split("/")[-1].split("_")[0]))
bins = [0, 25, 50, 100, 200, 400, 800, 1600, 10 ** 9]
print("true variable sites (train) | regions | blend-to-genome: wins, nats/1,000 test var sites, worst | empirical: wins, nats/1,000 | theory: wins, nats/1,000")
for lo, hi in zip(bins[:-1], bins[1:]):
    s = [x for x in recs if lo <= x[0] < hi]
    if not s: continue
    n = sum(x[1] for x in s)
    def st(i): return f"{sum(x[i] > 0 for x in s)}/{len(s)}, {1000 * sum(x[i] for x in s) / max(n, 1):+.1f}"
    print(f"{lo}-{hi if hi < 10**9 else 'max'} | {len(s)} | {st(2)}, worst {min(x[2] for x in s):+.1f} | {st(3)} | {st(4)}")

print()
print("by scenario (structured has no regional difference by construction)")
for sc in sorted(set(x[5] for x in recs)):
    print("##", sc)
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = [x for x in recs if lo <= x[0] < hi and x[5] == sc]
        if not s: continue
        n = sum(x[1] for x in s)
        print(f"  {lo}-{hi if hi < 10**9 else 'max'}: {len(s)} regions, blend-to-genome wins {sum(x[2] > 0 for x in s)}, "
              f"{1000 * sum(x[2] for x in s) / max(n, 1):+.1f} per 1,000, worst region {min(x[2] for x in s):+.1f} nats")
