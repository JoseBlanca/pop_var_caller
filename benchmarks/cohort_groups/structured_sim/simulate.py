"""A structured cohort with known truth: groups with different allele frequencies, admixed samples,
inbred and outbred samples in every group, and contaminated libraries at known fractions.

It exists to measure how population structure moves pvc's fitted inbreeding coefficient and its
contamination fraction (`doc/devel/reports/population_structure_2026-12-07.md`).

**The population.** Every variant has an ancestral frequency drawn uniformly from 0.05 to 0.95.
Each group's frequency is drawn from it by the Balding–Nichols model at the scenario's `F_ST`:
`Beta(p(1 − F)/F, (1 − p)(1 − F)/F)`, which gives frequencies whose variance across groups is
`F_ST · p(1 − p)`. At `F_ST = 0` every group has the ancestral frequency. Variants are placed
independently (no clusters), 1.5 a kb, 15 in 100 indels.

**The samples** (50, in three groups of 24, 16 and 10; the name's prefix is the class):

| prefix | what it is |
|---|---|
| `inb` | inbred: the genome cut into segments of mean length 1 Mb, each autozygous with chance `F` (drawn 0.95 to 0.99); an autozygous segment carries one haplotype twice |
| `out` | outbred: two independent haplotypes everywhere, inbreeding 0 |
| `adm` | admixed outbred: each haplotype cut into segments of mean length 1 Mb, each from one of two groups with chance one half |
| `con` | inbred sample whose library holds a share `c` of reads from another sample of the cohort |

The group is the letter after the prefix (`inbA03` is inbred line 3 of group A; `admAB1` admixed
between A and B). Contaminated libraries: `conA1` 0.02 from an inbred line of C, `conA2` 0.05 from
an inbred line of A, `conB1` 0.02 from an inbred line of A, `conB2` 0.05 from an outbred sample of
B, `conC1` 0.03 from an inbred line of A.

The reads are 150 bp pairs, fragments around 350 bases, base errors drawn from each base's quality
(85 in 100 bases at Q37, 12 at Q25, 3 at Q12) — the read model of `benchmarks/stray_reads_sim`
(branch `stray-reads`) and of the `dup_introg_sim` benchmark before it.

    uv run --with numpy simulate.py plan <reference stretch FASTA> <out dir> <seed> <F_ST>
    uv run --with numpy simulate.py reads <out dir> <sample> <coverage> <R1.fastq.gz> <R2.fastq.gz>
    uv run --with numpy simulate.py samples

`plan` writes `plan.json`, `truth.vcf` (every variant, every sample's genotype) and `samples.tsv`
(class, group, planted inbreeding, realised autozygous share, the inbreeding each sample shows
against its group's true frequencies and against the cohort's, planted contamination).
"""

import gzip
import json
import os
import random
import sys

import numpy as np

READ_LEN = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 350, 40, 200, 600
QUALITIES = [(37, 0.85), (25, 0.12), (12, 0.03)]
MIN_SPACING = 12
MAX_INDEL = 6
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}
BASES = "ACGT"

DENSITY_PER_KB = 1.5
INDEL_SHARE = 0.15
SEGMENT_MEAN = 1_000_000
INBRED_F = (0.95, 0.99)

GROUPS = {
    "A": dict(inb=10, out=8),
    "B": dict(inb=7, out=6),
    "C": dict(inb=5, out=4),
}
ADMIXED = {"admAB1": ("A", "B"), "admAB2": ("A", "B"), "admBC1": ("B", "C")}
# contaminated sample: (its group, contaminant sample, share of reads)
CONTAMINATED = {
    "conA1": ("A", "inbC01", 0.02),
    "conA2": ("A", "inbA01", 0.05),
    "conB1": ("B", "inbA02", 0.02),
    "conB2": ("B", "outB01", 0.05),
    "conC1": ("C", "inbA03", 0.03),
}


def sample_names():
    names = []
    for g, n in GROUPS.items():
        names += [f"inb{g}{i:02d}" for i in range(1, n["inb"] + 1)]
        names += [f"out{g}{i:02d}" for i in range(1, n["out"] + 1)]
    names += list(ADMIXED) + list(CONTAMINATED)
    return names


def sample_class(name):
    return {"inb": "inbred", "out": "outbred", "adm": "admixed", "con": "contaminated"}[name[:3]]


def sample_group(name):
    if name in ADMIXED:
        return "".join(ADMIXED[name])
    if name in CONTAMINATED:
        return CONTAMINATED[name][0]
    return name[3]


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                parts.append(line.strip())
    return name, "".join(parts).upper()


def draw_variants(rng, seq):
    """Positions, REF and ALT of independent biallelic variants, at least MIN_SPACING apart."""
    n = round(DENSITY_PER_KB * len(seq) / 1000)
    taken = np.zeros(len(seq) + 1, dtype=bool)
    out = []
    while len(out) < n:
        p = rng.randrange(1, len(seq) - MAX_INDEL - 2)
        if rng.random() < INDEL_SHARE:
            k = min(MAX_INDEL, 1 + int(rng.expovariate(0.7)))
            if rng.random() < 0.5:
                span, ref, alt = (p, p + k + 1), seq[p:p + k + 1], seq[p]
            else:
                span, ref, alt = (p, p + 1), seq[p], seq[p] + "".join(
                    rng.choice(BASES) for _ in range(k))
        else:
            span, ref = (p, p + 1), seq[p]
            if ref not in BASES:
                continue
            alt = TRANSITIONS[ref] if rng.random() < 2 / 3 else rng.choice(
                [b for b in BASES if b not in (ref, TRANSITIONS[ref])])
        lo, hi = max(0, span[0] - MIN_SPACING), span[1] + MIN_SPACING
        if taken[lo:hi].any() or any(c not in BASES for c in seq[span[0]:span[1]]):
            continue
        taken[lo:hi] = True
        out.append((p, ref, alt))
    return sorted(out)


def segments(npr, length):
    """[start, end) segments with exponential lengths of mean SEGMENT_MEAN covering [0, length)."""
    out, s = [], 0
    while s < length:
        e = min(length, s + max(1, int(npr.exponential(SEGMENT_MEAN))))
        out.append((s, e))
        s = e
    return out


def plan(reference_fa, out_dir, seed, fst):
    rng = random.Random(seed)
    npr = np.random.default_rng(seed)
    contig, seq = read_fasta(reference_fa)
    L = len(seq)
    variants = draw_variants(rng, seq)
    pos = np.array([v[0] for v in variants])
    n = len(variants)
    ancestral = npr.uniform(0.05, 0.95, size=n)
    group_freq = {}
    for g in GROUPS:
        if fst <= 0:
            group_freq[g] = ancestral.copy()
        else:
            a = ancestral * (1 - fst) / fst
            b = (1 - ancestral) * (1 - fst) / fst
            group_freq[g] = npr.beta(a, b)

    def haplotype(g):
        return (npr.random(n) < group_freq[g]).astype(np.uint8)

    gt, planted_f, autozygous_share = {}, {}, {}
    for name in sample_names():
        cls = sample_class(name)
        if cls in ("inbred", "contaminated"):
            g = sample_group(name)
            f = rng.uniform(*INBRED_F)
            h0, h1 = haplotype(g), haplotype(g)
            auto_bp = 0
            for s, e in segments(npr, L):
                if npr.random() < f:
                    inside = (pos >= s) & (pos < e)
                    h1[inside] = h0[inside]
                    auto_bp += e - s
            planted_f[name], autozygous_share[name] = f, auto_bp / L
        elif cls == "outbred":
            g = sample_group(name)
            h0, h1 = haplotype(g), haplotype(g)
            planted_f[name], autozygous_share[name] = 0.0, 0.0
        else:
            ga, gb = ADMIXED[name]
            hs = []
            for _ in range(2):
                ha, hb = haplotype(ga), haplotype(gb)
                h = ha.copy()
                for s, e in segments(npr, L):
                    if npr.random() < 0.5:
                        inside = (pos >= s) & (pos < e)
                        h[inside] = hb[inside]
                hs.append(h)
            h0, h1 = hs
            planted_f[name], autozygous_share[name] = 0.0, 0.0
        gt[name] = np.stack([h0, h1], axis=1)

    samples = sample_names()
    # Only variants some sample carries are variants.
    carried = np.zeros(n, dtype=bool)
    for s in samples:
        carried |= gt[s].any(axis=1)
    keep = np.flatnonzero(carried)
    variants = [variants[i] for i in keep]
    for s in samples:
        gt[s] = gt[s][keep]
    for g in GROUPS:
        group_freq[g] = group_freq[g][keep]

    # The inbreeding each sample shows against its own group's true frequencies (F_IS-like) and
    # against the cohort's allele frequency over all 50 samples (F_IT-like), from true genotypes.
    dosage = np.stack([gt[s].sum(axis=1) for s in samples])
    cohort_freq = dosage.mean(axis=0) / 2
    shown = {}
    for s in samples:
        het = (gt[s][:, 0] != gt[s][:, 1]).astype(float)
        if s in ADMIXED:
            ga, gb = ADMIXED[s]
            own = (group_freq[ga] + group_freq[gb]) / 2
        else:
            own = group_freq[sample_group(s)]
        h_own = (2 * own * (1 - own)).sum()
        h_all = (2 * cohort_freq * (1 - cohort_freq)).sum()
        shown[s] = (1 - het.sum() / h_own, 1 - het.sum() / h_all, int(het.sum()))

    p = dict(contig=contig, length=L, samples=samples, fst=fst, seed=seed,
             variants=variants, gt={s: gt[s].tolist() for s in samples},
             contaminated={k: [v[1], v[2]] for k, v in CONTAMINATED.items()})
    with open(os.path.join(out_dir, "plan.json"), "w") as fh:
        json.dump(p, fh)
    with open(os.path.join(out_dir, "truth.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n"
                 f"##contig=<ID={contig},length={L}>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 + "\t".join(samples) + "\n")
        codes = {0: "0/0", 1: "0/1", 2: "1/1"}
        for i, (vp, ref, alt) in enumerate(variants):
            fh.write(f"{contig}\t{vp + 1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t"
                     + "\t".join(codes[int(dosage[k][i])] for k in range(len(samples)))
                     + "\n")
    with open(os.path.join(out_dir, "samples.tsv"), "w") as fh:
        fh.write("sample\tclass\tgroup\tplanted_inbreeding\tautozygous_share\t"
                 "inbreeding_vs_group\tinbreeding_vs_cohort\ttrue_heterozygotes\t"
                 "planted_contamination\tcontaminant\n")
        for s in samples:
            src, c = (CONTAMINATED[s][1], CONTAMINATED[s][2]) if s in CONTAMINATED else ("", 0.0)
            f_is, f_it, het = shown[s]
            fh.write(f"{s}\t{sample_class(s)}\t{sample_group(s)}\t{planted_f[s]:.4f}\t"
                     f"{autozygous_share[s]:.4f}\t{f_is:.4f}\t{f_it:.4f}\t{het}\t{c}\t{src}\n")


# ---- reads ---------------------------------------------------------------------------------------


def apply(seq, variants):
    out, cursor = [], 0
    for pos, ref, alt in sorted(variants):
        out.append(seq[cursor:pos])
        out.append(alt)
        cursor = pos + len(ref)
    out.append(seq[cursor:])
    return "".join(out)


def chromosome(p, seq, sample, h):
    g = p["gt"][sample]
    return apply(seq, [tuple(v) for v, a in zip(p["variants"], g) if a[h]])


_COMPLEMENT = np.zeros(256, dtype=np.uint8)
for _a, _b in zip(b"ACGTN", b"TGCAN"):
    _COMPLEMENT[_a] = _b
_CODE = np.frombuffer(b"ACGT", dtype=np.uint8)


def _pairs(npr, hap, n_pairs):
    arr = np.frombuffer(hap.encode(), dtype=np.uint8)
    L = len(arr)
    frag = np.clip(np.rint(npr.normal(FRAGMENT_MEAN, FRAGMENT_SD, n_pairs)), FRAGMENT_MIN,
                   min(FRAGMENT_MAX, L)).astype(np.int64)
    start = (npr.random(n_pairs) * (L - frag + 1)).astype(np.int64)
    idx = np.arange(READ_LEN)
    left = arr[start[:, None] + idx[None, :]]
    right_fwd = arr[(start + frag - READ_LEN)[:, None] + idx[None, :]]
    right = _COMPLEMENT[right_fwd[:, ::-1]]
    minus = npr.random(n_pairs) < 0.5
    r1 = np.where(minus[:, None], right, left)
    r2 = np.where(minus[:, None], left, right)
    out = []
    qs = np.array([q for q, _ in QUALITIES])
    share = np.array([w for _, w in QUALITIES])
    for r in (r1, r2):
        r = r.copy()
        qual = qs[npr.choice(len(qs), size=r.shape, p=share / share.sum())]
        err = npr.random(r.shape) < 10 ** (-qual / 10)
        if err.any():
            codes = np.searchsorted(_CODE, r[err])
            codes = np.where(np.isin(r[err], _CODE), codes, 0)
            r[err] = _CODE[(codes + npr.integers(1, 4, size=codes.shape)) % 4]
        out.append((r, (qual + 33).astype(np.uint8)))
    return out[0][0], out[1][0], out[0][1], out[1][1]


def reads(out_dir, sample, coverage, r1_path, r2_path):
    with open(os.path.join(out_dir, "plan.json")) as fh:
        p = json.load(fh)
    _, seq = read_fasta(os.path.join(out_dir, "reference.fa"))
    npr = np.random.default_rng(p["seed"] * 1000 + p["samples"].index(sample))
    if sample in p["contaminated"]:
        donor, c = p["contaminated"][sample]
    else:
        donor, c = None, 0.0
    sources = [(chromosome(p, seq, sample, h), coverage * (1 - c) / 2) for h in (0, 1)]
    if donor:
        sources += [(chromosome(p, seq, donor, h), coverage * c / 2) for h in (0, 1)]
    n_read = 0
    with gzip.open(r1_path, "wb", compresslevel=1) as f1, gzip.open(r2_path, "wb",
                                                                    compresslevel=1) as f2:
        for hap, cov in sources:
            n_pairs = int(round(cov * len(hap) / (2 * READ_LEN)))
            for chunk in range(0, n_pairs, 200_000):
                n = min(200_000, n_pairs - chunk)
                r1, r2, q1, q2 = _pairs(npr, hap, n)
                b1, b2 = [], []
                for i in range(n):
                    name = b"@r%d" % n_read
                    n_read += 1
                    b1.append(b"%s/1\n%s\n+\n%s\n" % (name, r1[i].tobytes(), q1[i].tobytes()))
                    b2.append(b"%s/2\n%s\n+\n%s\n" % (name, r2[i].tobytes(), q2[i].tobytes()))
                f1.write(b"".join(b1))
                f2.write(b"".join(b2))
    return n_read


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "plan":
        plan(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]))
    elif cmd == "reads":
        reads(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5], sys.argv[6])
    elif cmd == "samples":
        print(" ".join(sample_names()))
    else:
        sys.exit(f"unknown command {cmd}")
