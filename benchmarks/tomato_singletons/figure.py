# /// script
# requires-python = ">=3.11"
# dependencies = ["matplotlib"]
# ///
"""figure.py <judged.tsv> <out.png>: singleton SNPs ranked by QUAL, best first. For each build and
depth level, the number of singleton calls not confirmed against the number kept, by two
yardsticks: the full-depth calls of the other build, and the accession's reads the thinning left
out. Only accessions sequenced to at least twice the level's depth. Run with `uv run`."""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

judged, out = sys.argv[1:3]
rows = []
with open(judged) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["kind"] != "snp" or r["carriers"] != "1":
            continue
        target = 3.0 if r["level"] == "3x" else 10.0
        if float(r["full_depth"]) < 2 * target:
            continue
        rows.append(r)

fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
colours = {"main": "#1f77b4", "principled": "#d62728"}
titles = {"other": "yardstick: full-depth calls of the other build",
          "reads": "yardstick: the accession's reads left out by the thinning"}
for i, level in enumerate(("3x", "10x")):
    for j, yard in enumerate(("other", "reads")):
        ax = axes[i][j]
        for build in ("main", "principled"):
            part = sorted((r for r in rows if r["level"] == level and r["build"] == build and r[yard] in "CU"),
                          key=lambda r: -float(r["qual"]))
            xs, ys, u = [0], [0], 0
            marks = {}
            for k, r in enumerate(part, 1):
                u += r[yard] == "U"
                xs.append(k)
                ys.append(u)
                for cut in (50, 20, 10):
                    if float(r["qual"]) >= cut:
                        marks[cut] = (k, u)
            ax.plot(xs, ys, color=colours[build], label=f"{build} ({len(part):,} judged)")
            for cut, (k, u2) in marks.items():
                ax.plot([k], [u2], "o", color=colours[build], ms=4)
                ax.annotate(f"QUAL {cut}", (k, u2), textcoords="offset points", xytext=(4, -10 if build == "main" else 6),
                            fontsize=7, color=colours[build])
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("singleton SNP calls kept, best QUAL first")
        ax.set_ylabel("of them, not confirmed")
        depth = "3 reads a position" if level == "3x" else "10 reads a position"
        ax.set_title(f"{depth}; {titles[yard]}", fontsize=9)
        ax.legend(fontsize=8, loc="upper left")
fig.suptitle("Tomato, 63 accessions, chromosome 1: SNPs called in one accession at low depth", fontsize=11)
fig.tight_layout()
fig.savefig(out, dpi=130)
