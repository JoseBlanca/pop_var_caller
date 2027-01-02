"""freq-loop check 2: the Python copy of calling's loop (seed_vs_grid.dm_loop) against pvc's own loop
on the same genotype likelihoods.

    export:  python loop_parity_check.py export <sim.npz> <seed_json> <out.in.txt> [n_variable n_nonvariable]
    compare: python loop_parity_check.py compare <sim.npz> <seed_json> <in.txt> <pvc_out.txt>

`export` picks n_variable truly variable rows and n_nonvariable non-variable rows (default 5,000
each), evenly spread, and writes them in the format read by pvc's
probe, an ignored test deleted 2027-01-02 (50d5d9f3:src/calling/freq_loop_probe.rs), with the
genome-wide seed seed_vs_grid fitted (read from its JSON). `compare` runs dm_loop on the same
rows and reports how far the two loops' posteriors are apart and how often their calls differ.
"""

import json
import sys

import numpy as np

from seed_vs_grid import dm_loop


def pick_rows(truth, n_var, n_non):
    var = np.flatnonzero(truth.sum(axis=1) > 0)
    non = np.flatnonzero(truth.sum(axis=1) == 0)
    take = lambda idx, n: idx[np.unique(np.linspace(0, len(idx) - 1, min(n, len(idx))).astype(int))]
    return np.sort(np.concatenate([take(var, n_var), take(non, n_non)]))


def dm_loop_pvc_rule(gl, F, seed, threshold=1e-3, max_passes=50):
    """dm_loop with pvc's stopping rule and final pass: stop when the largest change in the cohort's
    expected copies of an allele, divided by the informative samples' chromosomes, is below
    `threshold`; then score every sample once more against the last copies."""
    a_ref, a_alt = seed
    g = gl - gl.max(axis=2, keepdims=True)
    lik = np.exp(g)
    post = lik / lik.sum(axis=2, keepdims=True)
    Fb = F[None, :]
    informative = np.maximum(1, (np.ptp(g, axis=2) > 0).sum(axis=1))
    active = np.ones(len(gl), dtype=bool)

    has_reads = np.ptp(g, axis=2) > 0

    def e_step(post):
        own_alt = (post[:, :, 1] + 2 * post[:, :, 2]) * has_reads
        own_ref = 2 * has_reads - own_alt
        ar = a_ref + np.maximum(0.0, own_ref.sum(axis=1, keepdims=True) - own_ref)
        aa = a_alt + np.maximum(0.0, own_alt.sum(axis=1, keepdims=True) - own_alt)
        A = ar + aa
        d = A * (A + 1)
        p0 = (1 - Fb) * ar * (ar + 1) / d + Fb * ar / A
        p1 = (1 - Fb) * 2 * ar * aa / d
        p2 = (1 - Fb) * aa * (aa + 1) / d + Fb * aa / A
        new = lik * np.stack([p0, p1, p2], axis=-1)
        return new / new.sum(axis=2, keepdims=True)

    for _ in range(max_passes):
        new = e_step(post)
        alt_old = ((post[:, :, 1] + 2 * post[:, :, 2]) * has_reads).sum(axis=1)
        alt_new = ((new[:, :, 1] + 2 * new[:, :, 2]) * has_reads).sum(axis=1)
        moved = np.abs(alt_new - alt_old) / (2 * informative)  # ref copies move by the same amount
        post = np.where(active[:, None, None], new, post)
        active &= ~(moved < threshold)
        if not active.any():
            break
    return e_step(post)


def main():
    mode, npz, seed_json = sys.argv[1], sys.argv[2], sys.argv[3]
    d = np.load(npz)
    gl, truth, F, weight = d["gl"], d["truth"], d["F"].astype(np.float64), d["weight"]
    seed = json.load(open(seed_json))["genome_seed"]
    if mode == "export":
        out = sys.argv[4]
        n_var, n_non = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (5000, 5000)
        rows = pick_rows(truth, n_var, n_non)
        g = gl[rows].astype(np.float64)
        g = g - g.max(axis=2, keepdims=True)
        with open(out, "w") as fh:
            fh.write(f"{gl.shape[1]} {len(rows)} {seed[0]!r} {seed[1]!r}\n")
            fh.write(" ".join(repr(float(x)) for x in F) + "\n")
            for site in g:
                fh.write(" ".join(repr(float(x)) for x in site.ravel()) + "\n")
        np.save(out + ".rows.npy", rows)
        print(f"{len(rows)} rows, {gl.shape[1]} samples, seed {seed}")
        return
    inp, pvc_out = sys.argv[4], sys.argv[5]
    rows = np.load(inp + ".rows.npy")
    S, N = len(rows), gl.shape[1]
    raw = np.loadtxt(pvc_out)
    passes, converged = raw[:, 0], raw[:, 1]
    pvc = raw[:, 2:].reshape(S, N, 3)
    py = dm_loop(gl[rows].astype(np.float64), F, tuple(seed))
    t = truth[rows]
    diff = np.abs(pvc - py)
    call_pvc, call_py = pvc.argmax(axis=2), py.argmax(axis=2)
    differ = call_pvc != call_py
    var_row = t.sum(axis=1) > 0
    print(f"rows {S} ({var_row.sum()} variable), samples {N}, F {sorted(set(F.round(3).tolist()))}")
    print(f"pvc passes: median {np.median(passes):.0f}, max {passes.max():.0f}, "
          f"not converged {int((converged == 0).sum())}")
    print(f"largest posterior difference {diff.max():.3g}; 99.9th percentile {np.quantile(diff, 0.999):.3g}; "
          f"genotypes differing by > 0.01: {int((diff.max(axis=2) > 0.01).sum())} of {S * N}")
    print(f"calls that differ: {int(differ.sum())} of {S * N} "
          f"(at variable rows {int(differ[var_row].sum())}, at non-variable rows {int(differ[~var_row].sum())})")
    for name, call in (("pvc", call_pvc), ("python", call_py)):
        wrong_var = ((call != t) & (t > 0)).sum()
        false = ((call > 0) & (t == 0)).sum()
        print(f"  {name}: wrong at true variant genotypes {wrong_var}, false variant calls {false} (unweighted rows)")
    py_skip = dm_loop(gl[rows].astype(np.float64), F, tuple(seed), skip_no_read=True)
    print(f"python, no-read samples holding no copies: largest difference {np.abs(pvc - py_skip).max():.3g}, "
          f"calls that differ {int((py_skip.argmax(axis=2) != call_pvc).sum())}")
    py_rule = dm_loop_pvc_rule(gl[rows].astype(np.float64), F, tuple(seed))
    d2 = np.abs(pvc - py_rule)
    print(f"python with pvc's stopping rule and final pass: largest difference {d2.max():.3g}, "
          f"calls that differ {int((py_rule.argmax(axis=2) != call_pvc).sum())}")
    import sfslib as sl
    grid = sl.make_grid()
    exact = sl.genotype_posteriors(gl[rows].astype(np.float64), F, grid, sl.weights_beta_seed(*seed, grid))
    w = weight[rows].astype(np.float64)
    nonvar_sp = w[~var_row].sum() * N
    for name, post in (("exact", exact), ("pvc", pvc), ("python", py), ("python, no-read rule", py_skip)):
        call = post.argmax(axis=2)
        fw = (((call > 0) & (t == 0)) * w[:, None])[~var_row].sum()
        print(f"  {name}: false calls at non-variable rows, weighted, per million sample-positions "
              f"{1e6 * fw / nonvar_sp:.1f}")
    if differ.any():
        i, j = np.argwhere(differ)[0]
        print(f"first differing genotype: row {rows[i]} sample {j}: pvc {pvc[i, j].round(4)} python {py[i, j].round(4)} "
              f"truth {t[i, j]}")


if __name__ == "__main__":
    main()
