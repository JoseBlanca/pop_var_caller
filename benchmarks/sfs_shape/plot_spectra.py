"""Plot fitted spectra from evaluate.py's JSON files, one panel per file.

    uv run --no-project --with numpy --with matplotlib python plot_spectra.py <out.png> <a.json> [b.json ...]

x: the non-reference allele's population frequency, on a logit axis (cells are equal width there, so
mass per cell reads as a density on that axis). y: the share of segregating sites in each cell
(point masses at 0 and 1 left out), on a log axis. With `truth` in the matching .npz, the cohort's
true non-reference copy counts are drawn as grey bars at frequency count / 2N, rescaled to the same
axis.
"""

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logit

STYLE = {"pvc4": ("#1f77b4", "-"), "theory": ("#d62728", "-"), "empirical": ("#7f7f7f", ":"),
         "blend": ("#2ca02c", "--"), "pvc_seed": ("#1f77b4", ":")}


def main(out, files):
    n = len(files)
    cols = min(3, n)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(5 * cols, 3.6 * rows), squeeze=False)
    for ax, p in zip(axes.flat, files):
        r = json.load(open(p))
        nodes = np.array(r["nodes"])
        x = logit(nodes[1:-1])
        width = x[1] - x[0]
        for k, (c, ls) in STYLE.items():
            if k not in r["weights"]:
                continue
            w = np.array(r["weights"][k])[1:-1]
            ax.plot(x, w / w.sum(), color=c, ls=ls, label=k)
        npz = p[:-5] + ".npz"
        if os.path.exists(npz):
            z = np.load(npz)
            c = z["cohort_alt_true"]
            N = z["truth"].shape[1]
            c = c[(c > 0) & (c < 2 * N)]
            fx = logit(c / (2 * N))
            h, e = np.histogram(fx, bins=np.arange(x[0] - width / 2, x[-1] + width, width))
            ax.bar(0.5 * (e[:-1] + e[1:]), h / max(h.sum(), 1), width=width, color="#cccccc",
                   zorder=0, label="true counts")
        ax.set_yscale("log")
        ax.set_ylim(1e-5, 1)
        ticks = [1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.9, 0.99, 0.999]
        ax.set_xticks(logit(np.array(ticks)))
        ax.set_xticklabels([f"{t:g}" for t in ticks], fontsize=7)
        ax.set_title(os.path.basename(p)[:-5], fontsize=9)
        ax.set_xlabel("non-reference allele frequency")
        ax.set_ylabel("share of segregating sites per cell")
    axes.flat[0].legend(fontsize=7)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(out, dpi=110)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
