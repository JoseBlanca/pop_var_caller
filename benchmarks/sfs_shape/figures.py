"""Figures for doc/devel/reports/sfs_shape_2026-12-08.md.

    uv run --no-project --with numpy --with matplotlib --with scipy python figures.py <counts dir> <out dir>

<counts dir> holds the tomato evaluations (t2, t63f: .eval.json, .groups.json, .npz).
Writes four SVGs:
- sfs_shape_genome_spectra.svg: the genome-wide spectrum versions fitted to each tomato cohort;
- sfs_shape_regional_spectra.svg: tomato2's genome-wide blend against three 200 kb regions' own;
- sfs_shape_regional_gain.svg: what a region's own spectrum adds, by how much evidence it has;
- sfs_shape_groups_regions.svg: spectra per labelled group, per region, and both.
"""

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logit

BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "svg.fonttype": "none"})
VERSIONS = [("pvc4", "pvc's four-number density", BLUE, "-"),
            ("theory", "theoretical shape, fitted", ORANGE, "-"),
            ("empirical", "empirical", INK2, ":"),
            ("blend", "blend (theory + counts)", AQUA, "--")]
TICKS = [1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.9, 0.99, 0.999]


def segregating_share(w):
    w = np.asarray(w)[1:-1]
    return w / w.sum()


def freq_axis(ax, nodes):
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 0.3)
    ax.set_xticks(logit(np.array(TICKS)))
    ax.set_xticklabels([f"{t:g}" for t in TICKS], fontsize=7)
    ax.set_xlabel("non-reference allele frequency in the population (logit scale)")
    ax.set_ylabel("share of segregating sites in the cell")
    ax.grid(True, color=GRID, lw=0.6)


def genome_spectra(cdir, out):
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, (c, title) in zip(axes, [("t2", "tomato2: 59 samples, ~6×"),
                                    ("t63f", "tomato1: 63 samples, ~11×")]):
        r = json.load(open(os.path.join(cdir, c + ".eval.json")))
        nodes = np.array(r["nodes"])
        x = logit(nodes[1:-1])
        for k, lab, col, ls in VERSIONS:
            ax.plot(x, segregating_share(r["weights"][k]), color=col, ls=ls, lw=2, label=lab)
        freq_axis(ax, nodes)
        ax.set_title(title, fontsize=9, color=INK)
    axes[0].legend(fontsize=7, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=80)


def regional_spectra(cdir, out):
    r = json.load(open(os.path.join(cdir, "t2.eval.json")))
    z = np.load(os.path.join(cdir, "t2.npz"))
    contigs = list(np.unique(z["contig"]))
    nodes = np.array(r["nodes"])
    x = logit(nodes[1:-1])
    by_id = {row["region"]: row for row in r["regions"]}
    def rid(ctg, mb):
        return contigs.index(ctg) * 10 ** 10 + int(mb * 1e6) // 200000
    picks = [(rid("SL4.0ch05", 59.5), "ch05 59.4–59.6 Mb (the high-frequency stretch)", ORANGE)]
    # a region at the median of the genome-wide-blend score gain, and one at the 90th centile
    gains = sorted(by_id.values(), key=lambda row: row["scores"]["region_blend_to_genome"]
                   - row["scores"]["genome_blend"])
    for q, col in ((0.5, AQUA), (0.9, MAGENTA)):
        row = gains[int(q * (len(gains) - 1))]
        ctg = contigs[row["region"] // 10 ** 10]
        start = (row["region"] % 10 ** 10) * 0.2
        picks.append((row["region"], f"{ctg[6:]} {start:.1f}–{start + 0.2:.1f} Mb "
                      f"({'median' if q == 0.5 else '90th centile'} gain)", col))
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(x, segregating_share(r["weights"]["blend"]), color=INK, lw=2.5,
            label="whole genome (blend)")
    for reg, lab, col in picks:
        if reg in by_id:
            ax.plot(x, segregating_share(by_id[reg]["empirical_w"]), color=col, lw=1.6, label=lab)
    freq_axis(ax, nodes)
    ax.set_title("tomato2, 59 samples: one spectrum per 200 kb region (empirical fit)",
                 fontsize=9, color=INK)
    ax.legend(fontsize=7, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=80)


def evidence_bins(cdir, c, bp):
    r = json.load(open(os.path.join(cdir, c + ".eval.json")))
    z = np.load(os.path.join(cdir, c + ".npz"))
    pos = z["position"].astype(np.int64)
    code = np.unique(z["contig"], return_inverse=True)[1]
    w = z["weight"]
    region = code * 10 ** 10 + pos // bp
    train = ((pos // 20000 + code) % 2) == 0
    ev_tr = dict(zip(*np.unique(region[(w == 1) & train], return_counts=True)))
    ev_te = dict(zip(*np.unique(region[(w == 1) & ~train], return_counts=True)))
    bins = [0, 250, 500, 1000, 2000, 10 ** 9]
    out = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = [x for x in r["regions"] if lo <= ev_tr.get(x["region"], 0) < hi]
        nte = sum(ev_te.get(x["region"], 0) for x in sel)
        g = sum(x["scores"]["region_blend_to_genome"] - x["scores"]["genome_blend"] for x in sel)
        out.append((f"{lo}–{hi}" if hi < 10 ** 9 else f"≥{lo}", len(sel), 1000 * g / max(nte, 1)))
    return out


def regional_gain(cdir, out):
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    for ax, (c, bp, title) in zip(axes, [("t2", 200000, "tomato2, 59 samples at ~6×, 200 kb regions"),
                                         ("t63f", 100000, "tomato1, 63 samples at ~11×, 100 kb regions")]):
        rows = evidence_bins(cdir, c, bp)
        xs = np.arange(len(rows))
        ax.bar(xs, [g for _, _, g in rows], width=0.6, color=BLUE)
        for i, (_, n, g) in enumerate(rows):
            ax.text(i, g + 8, f"{n} regions", ha="center", fontsize=7, color=INK2)
        ax.set_xticks(xs)
        ax.set_xticklabels([b for b, _, _ in rows], fontsize=7)
        ax.set_xlabel("positions with non-reference evidence in the region's training half")
        ax.set_title(title, fontsize=9, color=INK)
        ax.set_ylim(0, None)
        ax.grid(True, axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("nats gained on held-out reads,\nper 1,000 positions with evidence")
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=80)


def groups_regions(cdir, out):
    keys = [("cohort_blend", "one spectrum,\nwhole genome"),
            ("cohort_region_blend", "one spectrum,\nper region"),
            ("groups_blend", "per labelled group,\nwhole genome"),
            ("groups_region_blend", "per group\nand per region")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    for ax, (c, title) in zip(axes, [("t2", "tomato2, 59 samples at ~6×, 4 groups, 200 kb regions"),
                                     ("t63f", "tomato1, 63 samples at ~11×, 5 groups, 100 kb regions")]):
        r = json.load(open(os.path.join(cdir, c + ".groups.json")))
        n = r["test_rows_with_evidence"]
        vals = [1000 * (r["scores"][k] - r["scores"]["cohort_blend"]) / n for k, _ in keys]
        xs = np.arange(len(keys))
        ax.bar(xs, vals, width=0.6, color=[INK2, BLUE, ORANGE, AQUA])
        for i, v in enumerate(vals):
            ax.text(i, v + 15, f"{v:+.0f}", ha="center", fontsize=8, color=INK)
        ax.set_xticks(xs)
        ax.set_xticklabels([l for _, l in keys], fontsize=7)
        ax.set_title(title, fontsize=9, color=INK)
        ax.set_ylim(0, None)
        ax.grid(True, axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("nats gained on held-out reads over one\ngenome-wide spectrum, per 1,000\npositions with evidence")
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=80)


def main(cdir, odir):
    os.makedirs(odir, exist_ok=True)
    genome_spectra(cdir, os.path.join(odir, "sfs_shape_genome_spectra.svg"))
    regional_spectra(cdir, os.path.join(odir, "sfs_shape_regional_spectra.svg"))
    regional_gain(cdir, os.path.join(odir, "sfs_shape_regional_gain.svg"))
    groups_regions(cdir, os.path.join(odir, "sfs_shape_groups_regions.svg"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
