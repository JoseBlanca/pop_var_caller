# /// script
# dependencies = ["numpy"]
# ///
"""Inbreeding coefficient per sample, genome-wide and over subsets of sites, from a pvc VCF's
genotype likelihoods (PL).

The estimator is the homozygote excess pvc's fit uses, rebuilt outside it so it can be evaluated on
any set of sites: at each biallelic SNP the genotype prior is
    0/0: (1-p)^2 (1-F) + (1-p) F,   0/1: 2p(1-p)(1-F),   1/1: p^2 (1-F) + p F
and F maximises the sum over sites of log(sum_g PL-likelihood(g) * prior(g)). The allele frequency p
of each site is fitted jointly with every sample's genome-wide F (alternating, a few rounds), then
held fixed while F is re-fitted on each subset of sites. PLs do not depend on the prior, so the call
run's own inbreeding does not leak in.

Subsets, per sample: sites inside the sample's het blocks, hom blocks, mixed blocks, outside every
block ("none"), and each benchmark region on its own.

usage: uv run windowed_f.py CALLS.vcf.gz BLOCKS_IN_REGIONS.tsv SOURCE OUT_PREFIX [--all-filters]
  SOURCE is tomato1/crams or tomato2/bams (selects the runs of blocks_in_regions.tsv).
Writes OUT_PREFIX.classes.tsv and OUT_PREFIX.regions.tsv.
"""
import csv
import gzip
import sys
from collections import defaultdict

import numpy as np

F_GRID = np.unique(np.concatenate([np.linspace(0.0, 0.9, 181), 1.0 - np.logspace(-1, -4, 121)]))


def load_vcf(path, all_filters):
    samples, chrom, pos, liks, af, gts, dps = None, [], [], [], [], [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if len(f[3]) != 1 or len(f[4]) != 1 or f[4] in ".*":
                continue
            if not all_filters and f[6] != "PASS":
                continue
            if "STR" in f[7].split(";"):
                continue
            fmt = f[8].split(":")
            ipl, igt, idp = fmt.index("PL"), fmt.index("GT"), fmt.index("DP")
            row_l, row_g, row_d = [], [], []
            for s in f[9:]:
                v = s.split(":")
                pl = v[ipl]
                if pl == "." or pl.startswith("."):
                    row_l.append((0, 0, 0))
                else:
                    row_l.append(tuple(int(x) for x in pl.split(",")))
                g = v[igt].replace("|", "/")
                row_g.append({"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}.get(g, -1))
                row_d.append(int(v[idp]) if v[idp] != "." else 0)
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            chrom.append(f[0])
            pos.append(int(f[1]))
            liks.append(row_l)
            gts.append(row_g)
            dps.append(row_d)
            af.append(float(info.get("AF", "0.5")))
    lik = 10.0 ** (-np.asarray(liks, dtype=float) / 10.0)  # sites x samples x 3
    return samples, np.asarray(chrom), np.asarray(pos), lik, np.asarray(af), np.asarray(gts), np.asarray(dps)


def prior(p, F):
    """p: (sites,) ; F: (k,) -> (sites, k, 3)"""
    p = p[:, None]
    F = F[None, :]
    q = 1.0 - p
    return np.stack([q * q * (1 - F) + q * F, 2 * p * q * (1 - F), p * p * (1 - F) + p * F], axis=-1)


def fit_F(lik, p, mask):
    """lik sites x samples x 3, mask sites x samples -> F per sample, informative-site count."""
    out = np.full(lik.shape[1], np.nan)
    for j in range(lik.shape[1]):
        m = mask[:, j]
        if m.sum() == 0:
            continue
        l = lik[m, j, :]  # n x 3
        ll = np.log(np.einsum("ng,nkg->nk", l, prior(p[m], F_GRID)) + 1e-300).sum(axis=0)
        out[j] = F_GRID[int(np.argmax(ll))]
    return out


def update_p(lik, F, p):
    pr = prior(p, np.array([0.0]))[:, 0, :]  # outbred genotype prior, sites x 3
    # latent (z, g): z=1 autozygous
    q = 1 - p
    Fm = F[None, :]
    w_z0 = (1 - Fm)[..., None] * pr[:, None, :]  # sites x samples x 3
    w_z1 = np.stack([Fm * q[:, None], np.zeros_like(Fm * p[:, None]), Fm * p[:, None]], axis=-1)
    a0 = w_z0 * lik
    a1 = w_z1 * lik
    tot = a0.sum(-1) + a1.sum(-1)
    informative = lik.max(-1) - lik.min(-1) > 1e-12
    alt = (a0[..., 1] + 2 * a0[..., 2]) / tot + a1[..., 2] / tot
    copies = 2 * a0.sum(-1) / tot + a1.sum(-1) / tot
    alt = np.where(informative, alt, 0).sum(1)
    copies = np.where(informative, copies, 0).sum(1)
    return np.clip(np.where(copies > 0, alt / np.maximum(copies, 1e-12), p), 1e-4, 1 - 1e-4)


def main(vcf, bir, source, out, all_filters):
    samples, chrom, pos, lik, af, gts, dps = load_vcf(vcf, all_filters)
    print(f"{len(pos)} biallelic SNP records, {len(samples)} samples", file=sys.stderr)
    informative = lik.max(-1) - lik.min(-1) > 1e-12
    # genome-wide joint fit
    p = np.clip(af, 1e-4, 1 - 1e-4)
    F = np.full(len(samples), 0.9)
    for it in range(4):
        F = fit_F(lik, p, informative)
        p = update_p(lik, F, p)
    F_all = fit_F(lik, p, informative)
    # block classes per sample
    runs = defaultdict(list)
    with open(bir) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["source"] == source:
                runs[r["sample"]].append(r)
    cls = np.full(lik.shape[:2], "none", dtype=object)
    region_id = np.full(len(pos), -1)
    regions = None
    blocks_path = "/Users/jose/devel/pop_var_caller/tmp/introgressions/work/blocks.tsv"
    blocks = defaultdict(list)
    with open(blocks_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            blocks[r["sample"]].append((r["chrom"], int(r["start"]), int(r["end"]), r["state"]))
    for j, s in enumerate(samples):
        for bc, bs, be, st in blocks.get(s.split("_")[0], []):
            m = (chrom == bc) & (pos > bs) & (pos <= be)
            cls[m, j] = st
        if regions is None and s in runs:
            regions = [(r["chrom"], int(r["start"]), int(r["end"])) for r in runs[s]]
    for k, (c, s0, e0) in enumerate(regions):
        region_id[(chrom == c) & (pos > s0) & (pos <= e0)] = k
    known = np.array([s.split("_")[0] in blocks for s in samples])
    with open(out + ".classes.tsv", "w") as fo:
        fo.write("sample\tknown_blocks\tclass\tsites\tF\tF_all\thet_calls\tcalled\tmean_dp\n")
        for j, s in enumerate(samples):
            fo.write(f"{s}\t{known[j]}\tall\t{informative[:, j].sum()}\t{F_all[j]:.5f}\t{F_all[j]:.5f}\t"
                     f"{(gts[:, j] == 1).sum()}\t{(gts[:, j] >= 0).sum()}\t{dps[:, j].mean():.2f}\n")
            for c in ("none", "het", "hom", "mixed"):
                m = informative[:, j] & (cls[:, j] == c)
                if m.sum() == 0:
                    continue
                Fc = fit_F(lik[:, j:j + 1, :], p, m[:, None])[0]
                fo.write(f"{s}\t{known[j]}\t{c}\t{m.sum()}\t{Fc:.5f}\t{F_all[j]:.5f}\t"
                         f"{((gts[:, j] == 1) & (cls[:, j] == c)).sum()}\t{((gts[:, j] >= 0) & (cls[:, j] == c)).sum()}\t"
                         f"{dps[cls[:, j] == c, j].mean():.2f}\n")
    with open(out + ".regions.tsv", "w") as fo:
        fo.write("sample\tregion\tchrom\tstart\tend\tclass\tsites\tF\thet_calls\n")
        for j, s in enumerate(samples):
            for k, (c, s0, e0) in enumerate(regions):
                m = informative[:, j] & (region_id == k)
                if m.sum() == 0:
                    continue
                vals, counts = np.unique(cls[m, j], return_counts=True)
                major = vals[np.argmax(counts)]
                Fr = fit_F(lik[:, j:j + 1, :], p, m[:, None])[0]
                fo.write(f"{s}\t{k}\t{c}\t{s0}\t{e0}\t{major}\t{m.sum()}\t{Fr:.5f}\t"
                         f"{((gts[:, j] == 1) & (region_id == k)).sum()}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], "--all-filters" in sys.argv)
