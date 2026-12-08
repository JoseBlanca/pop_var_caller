"""The spectrum curves, for eyeballing: what each fitted form looks like as its numbers change, and
how the fitted versions change from one sample to a thousand.

    uv run --no-project --with numpy --with scipy --with matplotlib python curves.py <out dir> <grid2 dir> <regions dir>

Writes:
- sfs_shape_curves_parameters.svg: pvc's Beta and the theoretical shape, one number varied at a time.
  Top row: the share of segregating sites in each 0.02-wide bin of non-reference allele frequency.
  Bottom row: the same curve as the textbook site frequency spectrum of a sample of 20 chromosomes,
  the share of segregating sites at which 1, 2, ... 19 of the 20 carry the non-reference allele.
- sfs_shape_curves_by_samples.svg: the versions fitted to the simulated crop at 3 reads a position,
  with 1 to 1,000 samples.
"""

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit, logit
from scipy.stats import binom

import sfslib as sl

INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
SEQ = ["#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]  # light → dark
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "svg.fonttype": "none"})
TICKS = [1e-3, 1e-2, 0.1, 0.5, 0.9, 0.99]
N_CHROM = 20


def seg(w):
    w = np.asarray(w)[1:-1]
    return w / w.sum()


def sample_sfs(w, nodes, n=N_CHROM):
    """Share of segregating sites at k = 1..n−1 non-reference copies in n chromosomes."""
    f = nodes[1:-1]
    k = np.arange(1, n)
    p = binom.pmf(k[:, None], n, f[None, :]) @ seg(w)
    return k, p / p.sum()


BIN = 0.02


def linear_bins(w, nodes):
    """Share of segregating sites in each frequency bin of width BIN. Each grid cell's weight is spread
    evenly over the frequencies the cell spans, so cells that straddle a bin edge are split."""
    g = sl.make_grid()
    z = logit(g["nodes"][1:-1])
    dz = z[1] - z[0]
    lo, hi = expit(z - dz / 2), expit(z + dz / 2)
    edges = np.arange(0, 1 + BIN / 2, BIN)
    overlap = np.clip(np.minimum(hi[:, None], edges[None, 1:]) - np.maximum(lo[:, None], edges[None, :-1]), 0, None)
    share = overlap / (hi - lo)[:, None]
    return 0.5 * (edges[:-1] + edges[1:]), seg(w) @ share


def linear_axis(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, None)
    ax.set_xlabel("non-reference allele frequency in the population", fontsize=8)
    ax.grid(True, color=GRID, lw=0.6)


def density_axis(ax):
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 0.3)
    ax.set_xticks(logit(np.array(TICKS)))
    ax.set_xticklabels([f"{t:g}" for t in TICKS], fontsize=6)
    ax.set_xlabel("non-reference allele frequency (logit scale)", fontsize=8)
    ax.grid(True, color=GRID, lw=0.6)


def parameters(out):
    grid = sl.make_grid()
    nodes = grid["nodes"]
    x = logit(nodes[1:-1])
    masses = [3.0, -3.0]
    panels = [
        ("pvc's Beta(a, b): a varied, b = 3",
         [(f"a = {a:g}", sl.weights_pvc4(np.array(masses + [np.log(a), np.log(3.0)]), grid))
          for a in (0.01, 0.05, 0.2, 0.5, 1.0)]),
        ("pvc's Beta(a, b): b varied, a = 0.05",
         [(f"b = {b:g}", sl.weights_pvc4(np.array(masses + [np.log(0.05), np.log(b)]), grid))
          for b in (0.5, 1, 3, 10, 30)]),
        ("theory: γ varied, ρ = 1",
         [(f"γ = {g:g}", sl.weights_theory(np.array(masses + [g, 0.0]), grid))
          for g in (0.6, 0.8, 1.0, 1.3, 1.6)]),
        ("theory: ρ varied, γ = 1",
         [(f"ρ = {r:g}", sl.weights_theory(np.array(masses + [1.0, np.log(r)]), grid))
          for r in (0.001, 0.1, 1, 3, 10)]),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(15, 6.6))
    for j, (title, curves) in enumerate(panels):
        top, bot = axes[0, j], axes[1, j]
        for i, (lab, w) in enumerate(curves):
            col = SEQ[i + 1]
            bx, h = linear_bins(w, nodes)
            top.plot(bx, h, color=col, lw=2, label=lab)
            k, p = sample_sfs(w, nodes)
            bot.plot(k, p, color=col, lw=2, marker="o", ms=3, label=lab)
        linear_axis(top)
        top.set_title(title, fontsize=9, color=INK)
        top.legend(fontsize=7, frameon=False, loc="upper right")
        bot.set_ylim(0, None)
        bot.set_xlim(0, N_CHROM)
        bot.set_xticks([1, 5, 10, 15, 19])
        bot.set_xlabel(f"non-reference copies in a sample of {N_CHROM} chromosomes", fontsize=8)
        bot.grid(True, color=GRID, lw=0.6)
    axes[0, 0].set_ylabel(f"share of segregating sites\nper {BIN:g}-wide frequency bin")
    axes[1, 0].set_ylabel("share of segregating sites")
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=75)


def by_samples(out, grid2, regions):
    files = [(1, os.path.join(regions, "crop_n1_d3_r200000.json"))] + \
            [(n, os.path.join(grid2, f"crop_n{n}_d3.json")) for n in (5, 20, 63, 200, 1000)]
    fig, axes = plt.subplots(2, 4, figsize=(15, 6.6))
    keys = [("pvc4", "pvc's four-number density"), ("theory", "theoretical shape"),
            ("empirical", "empirical"), ("blend", "blend")]
    for j, (k, title) in enumerate(keys):
        top, bot = axes[0, j], axes[1, j]
        for i, (n, f) in enumerate(files):
            r = json.load(open(f))
            nodes = np.array(r["nodes"])
            c = r["info"].get("blend_c")
            lab = f"{n} sample{'s' if n > 1 else ''}" + (f" (c = {c:g})" if k == "blend" else "")
            bx, h = linear_bins(r["weights"][k], nodes)
            top.plot(bx, h, color=SEQ[i], lw=1.8, label=lab)
            kk, p = sample_sfs(r["weights"][k], nodes)
            bot.plot(kk, p, color=SEQ[i], lw=1.8, marker="o", ms=3, label=lab)
        linear_axis(top)
        top.set_title(title, fontsize=9, color=INK)
        top.legend(fontsize=6.5, frameon=False, loc="upper right")
        bot.set_ylim(0, None)
        bot.set_xlim(0, N_CHROM)
        bot.set_xticks([1, 5, 10, 15, 19])
        bot.set_xlabel(f"non-reference copies in a sample of {N_CHROM} chromosomes", fontsize=8)
        bot.grid(True, color=GRID, lw=0.6)
    axes[0, 0].set_ylabel(f"share of segregating sites\nper {BIN:g}-wide frequency bin")
    axes[1, 0].set_ylabel("share of segregating sites")
    fig.suptitle("Each version fitted to the simulated crop (a bottleneck; samples inbred in segments, F = 0.9) at 3 reads a "
                 "position, with 1 to 1,000 samples", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(out)
    if os.environ.get("PREVIEW"):
        fig.savefig(out[:-4] + ".png", dpi=75)


if __name__ == "__main__":
    o = sys.argv[1]
    os.makedirs(o, exist_ok=True)
    parameters(os.path.join(o, "sfs_shape_curves_parameters.svg"))
    by_samples(os.path.join(o, "sfs_shape_curves_by_samples.svg"), sys.argv[2], sys.argv[3])
