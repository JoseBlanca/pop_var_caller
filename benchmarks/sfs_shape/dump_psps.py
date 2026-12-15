"""Genotype likelihoods at every position of a cohort's psps, with no selection on the spectrum.

    uv run --no-project --with numpy --with pandas python dump_psps.py \
        <pvc binary> <regions.bed> <calls.vcf.gz with hiddenDup tags> <out.npz> <psp> [<psp> ...]

Why not the first pass's emission file: it keeps only sites the cohort puts at half an expected
non-reference copy or more, which cuts off the rare end of the spectrum, and any spectrum fitted to
it has to describe the cut as well as the population (measured: on a neutral simulation the cut alone
moves the free spectrum's score against pvc's density from −64 to +3,334 nats).

For each region, every sample's psp is printed with `pvc dev inspect-psp` and reduced in memory. At
every one-base generic locus:
- the non-reference base is the non-reference base with the most reads over the cohort;
- a position is **kept whole** (weight 1) when the cohort's reads of that base reach 1 in 100 of
  its depth there (at least 3), or one sample has at least 2 of them making a fifth of its reads;
- otherwise it is kept when `position % 20 == 0` (a choice made by position alone, so it is the same
  in every sample and blind to the reads), with weight 20.

Saved per site: `alt`, the non-reference base's index in ACGT. Per site and sample: `counts` = (n_ref, Q_ref, n_alt, Q_alt, n_other, Q_other), the read
counts n and sums Q of the reads' natural-log base-error probabilities as stored. The genotype
likelihoods are built from them by `sfslib.gl_from_counts`, with pvc's fitted error multipliers.
Positions inside a record the same run tagged hiddenDup are left out.
"""

import gzip
import io
import os
import subprocess
import sys

import numpy as np
import pandas as pd

BASES = "ACGT"
KEEP_EVERY = 20  # evidence-free positions kept, one in this many


def dup_positions(vcf):
    dup = {}
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if "hiddenDup" in f[6]:
                dup.setdefault(f[0], []).append((int(f[1]), int(f[1]) + len(f[3])))
    return dup


def read_region(binary, psp, bed):
    out = subprocess.run([binary, "dev", "inspect-psp", "--psp", psp, "--regions", bed, "--quiet"],
                         capture_output=True, check=True).stdout
    df = pd.read_csv(io.BytesIO(out), sep="\t", comment="#", header=0, low_memory=False,
                     usecols=["contig", "start", "end", "locus_kind", "reference_bases",
                              "observed_bases", "num_obs", "q_sum"])
    df = df.rename(columns={"locus_kind": "kind", "reference_bases": "ref", "observed_bases": "obs",
                            "num_obs": "n", "q_sum": "q"})
    df = df[(df["kind"] == "generic") & (df["start"] == df["end"]) & (df["ref"].str.len() == 1)]
    return df


def main(binary, bed, vcf, out, psps):
    dup = dup_positions(vcf)
    regions = [l.split()[:3] for l in open(bed) if l.strip() and not l.startswith("#")]
    tmpbed = out + ".region.bed"
    rows_pos, rows_contig, rows_gl, rows_w, rows_alt = [], [], [], [], []
    N = len(psps)
    for ri, (ctg, s, e) in enumerate(regions):
        s, e = int(s), int(e)
        open(tmpbed, "w").write(f"{ctg}\t{s}\t{e}\n")
        L = e - s + 2
        n_ref = np.zeros((N, L), np.float32); q_ref = np.zeros((N, L), np.float32)
        n_b = np.zeros((N, 4, L), np.float32); q_b = np.zeros((N, 4, L), np.float32)
        n_oth = np.zeros((N, L), np.float32); q_oth = np.zeros((N, L), np.float32)
        refbase = np.full(L, -1, np.int8)
        for j, p in enumerate(psps):
            df = read_region(binary, p, tmpbed)
            idx = (df["start"].to_numpy() - s).astype(np.int64)
            ok = (idx >= 0) & (idx < L)
            df, idx = df[ok], idx[ok]
            ref = df["ref"].to_numpy().astype(str)
            obs = df["obs"].astype(str).to_numpy()
            n = df["n"].to_numpy(np.float32); q = df["q"].to_numpy(np.float32)
            rcode = np.array([BASES.find(x) for x in ref], np.int8)
            refbase[idx] = rcode
            is_ref = obs == ref
            np.add.at(n_ref[j], idx[is_ref], n[is_ref]); np.add.at(q_ref[j], idx[is_ref], q[is_ref])
            for bi, b in enumerate(BASES):
                m = (obs == b) & ~is_ref
                np.add.at(n_b[j, bi], idx[m], n[m]); np.add.at(q_b[j, bi], idx[m], q[m])
            m = ~is_ref & ~np.isin(obs, list(BASES))
            np.add.at(n_oth[j], idx[m], n[m]); np.add.at(q_oth[j], idx[m], q[m])
        covered = refbase >= 0
        tot_b = n_b.sum(axis=0)  # (4, L)
        alt = tot_b.argmax(axis=0)
        cols = np.arange(L)
        n_alt = n_b[:, alt, cols]; q_alt = q_b[:, alt, cols]
        n_o = n_b.sum(axis=1) - n_alt + n_oth; q_o = q_b.sum(axis=1) - q_alt + q_oth
        depth_j = n_ref + n_alt + n_o
        cohort_alt = n_alt.sum(axis=0)
        strong = ((cohort_alt >= np.maximum(3, 0.01 * depth_j.sum(axis=0)))
                  | ((n_alt >= 2) & (n_alt >= 0.2 * np.maximum(depth_j, 1))).any(axis=0))
        position = s + cols
        sampled = (position % KEEP_EVERY) == 0
        keep = covered & (strong | sampled)
        for a, b in dup.get(ctg, []):
            if b > s and a <= e:
                keep[max(0, a - s):max(0, b - s)] = False
        w = np.where(strong, 1.0, float(KEEP_EVERY))[keep]
        k = np.where(keep)[0]
        nr, qr, na, qa, no, qo = (x[:, k] for x in (n_ref, q_ref, n_alt, q_alt, n_o, q_o))
        counts = np.stack([nr, qr, na, qa, no, qo], axis=-1).transpose(1, 0, 2)  # (sites, N, 6)
        rows_pos.append(position[k]); rows_contig.append(np.full(len(k), ctg)); rows_gl.append(counts.astype(np.float32))
        rows_w.append(w)
        rows_alt.append(alt[k].astype(np.int8))
        print(f"region {ri + 1}/{len(regions)} {ctg}:{s}-{e}: {strong[keep].sum()} kept whole, "
              f"{(~strong[keep]).sum()} sampled", flush=True)
    os.remove(tmpbed)
    names = [os.path.basename(p).split(".")[0] for p in psps]
    np.savez_compressed(out, position=np.concatenate(rows_pos), contig=np.concatenate(rows_contig),
                        counts=np.concatenate(rows_gl), weight=np.concatenate(rows_w), samples=np.array(names),
                        alt=np.concatenate(rows_alt))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
