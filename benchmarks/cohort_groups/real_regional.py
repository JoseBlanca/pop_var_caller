"""Grouping by region on pvc's first-pass likelihoods (emissions.py).

    real_regional.py <emissions.bin> <sample names> <hiddenDup tsv or -> <window bp> <out prefix> [plan.json]

Per window: common sites (cohort frequency 0.05-0.95), the Wigner rule's local axis count, and the
window's lostruct matrix (its top two axes). Windows are clustered by k-means on a multidimensional
scaling of the lostruct distances. With the windowed-inbreeding simulation's plan.json, each window
is labelled with the introgressed block it overlaps, and each block window's local two-group split is
compared with the block's carriers."""

import json
import sys

import numpy as np

import emissions
import structure as st
from exp_regional import lostruct_matrix
from real_cohort import load


def main(path, names_path, dup_path, window, out, plan_path=None):
    d, names = load(path, names_path, dup_path)
    L = d["L"]
    f = st.pooled_frequencies(L)
    keep = (f > 0.05) & (f < 0.95)
    Lk, fk = L[keep], f[keep]
    ctg, pos = d["contig"][keep], d["position"][keep]
    win = ctg.astype(np.int64) * 10**10 + pos // window
    wins, idx = np.unique(win, return_inverse=True)
    counts = np.bincount(idx)
    usable = np.where(counts >= 50)[0]
    print(f"# {len(wins)} windows of {window} bp; {len(usable)} with >= 50 common sites; "
          f"common sites a window median {int(np.median(counts))}")
    truth_block, carriers = None, None
    if plan_path:
        plan = json.load(open(plan_path))
        cidx = {c: i for i, c in enumerate(plan["contigs"])}
        truth_block = np.full(len(wins), -1)
        carriers = {}
        for b, (c, s, e, _) in enumerate(plan["pool"]):
            carriers[b] = np.array([n in [x for x in plan["samples"] if b in plan["design"][x].get("blocks", [])] for n in names])
            for w_i, w in enumerate(wins):
                wc, ws = divmod(int(w), 10**10)
                if wc == cidx[c] + (min(d["contig"]) if min(d["contig"]) > 0 else 0) and ws * window < e and (ws + 1) * window > s:
                    truth_block[w_i] = b
    rows, Ms = [], []
    for w_i in usable:
        m = idx == w_i
        C, _ = st.covariance(Lk[m], fk[m, None], fk[m])
        k_loc, _ = st.axes_wigner(C)
        Ms.append(lostruct_matrix(Lk[m], fk[m]))
        extra = ""
        if truth_block is not None and truth_block[w_i] >= 0:
            b = truth_block[w_i]
            lab = st.hard_groups(*_eig(C), 1)
            extra = f"block {b}, split vs carriers ARI {st.adjusted_rand(lab, carriers[b]):.2f}"
        rows.append((w_i, int(m.sum()), k_loc, extra))
    R = len(Ms)
    D = np.array([[np.linalg.norm(a - b) for b in Ms] for a in Ms])
    J = np.eye(R) - 1 / R
    w, v = np.linalg.eigh(-0.5 * J @ (D ** 2) @ J)
    o = np.argsort(w)[::-1][:4]
    Y = v[:, o] * np.sqrt(np.maximum(w[o], 0))
    best = None
    for k in range(2, 9):
        cl = st.kmeans(Y, k)
        sil = []
        for i in range(R):
            a = D[i, cl == cl[i]].sum() / max((cl == cl[i]).sum() - 1, 1)
            b = min(D[i, cl == c].mean() for c in set(cl) if c != cl[i])
            sil.append((b - a) / max(a, b))
        msg = f"clusters {k}: mean silhouette {np.mean(sil):.2f}"
        if truth_block is not None:
            tb = truth_block[usable]
            msg += f", ARI against block / background {st.adjusted_rand(cl, tb):.2f}"
        print(msg)
        if best is None or np.mean(sil) > best[0]:
            best = (np.mean(sil), k, cl)
    _, k, cl = best
    with open(out + ".windows.tsv", "w") as fh:
        fh.write("contig\tstart\tcommon_sites\tlocal_axes\tcluster\tnote\n")
        for (w_i, n, k_loc, extra), c in zip(rows, cl):
            wc, ws = divmod(int(wins[w_i]), 10**10)
            fh.write(f"{wc}\t{ws * window}\t{n}\t{k_loc}\t{c}\t{extra}\n")
    loc = np.array([r[2] for r in rows])
    print(f"# local axes per window: {np.bincount(loc).tolist()} (windows with 0, 1, 2, ... axes); best k {k}")
    if truth_block is not None:
        tb = truth_block[usable]
        print(f"# windows in a block: {int((tb >= 0).sum())}, local axes there {np.bincount(loc[tb >= 0]).tolist()}; "
              f"background windows {int((tb < 0).sum())}, local axes there {np.bincount(loc[tb < 0]).tolist()}")
        for r, t in zip(rows, tb):
            if t >= 0:
                print("   ", r[3], f"sites {r[1]} local axes {r[2]}")


def _eig(C):
    w, v = np.linalg.eigh(C)
    o = np.argsort(w)[::-1]
    return w[o], v[:, o]


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), a[4], a[5] if len(a) > 5 else None)
