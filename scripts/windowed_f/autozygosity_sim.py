"""Simulated cohort with autozygous and non-autozygous segments along each genome, over real tomato
sequence, for measuring pvc's per-site inbreeding coefficient (doc/devel/reports/
windowed_inbreeding_2026-12-06.md).

Each sample's genome is cut into segments of two kinds along each chromosome:

- **autozygous**: both chromosome copies carry the same haplotype, drawn from the population's allele
  frequencies site by site;
- **non-autozygous**: the two copies are drawn independently from the same frequencies.

On top of that, an **introgressed block** replaces one copy over its span with a donor haplotype,
which carries the donor's variants (much denser than the background) and none of the background's.
A block is non-autozygous in the truth.

Four groups, chosen to cover the range the estimator must handle:

- **inbred lines**: autozygous everywhere except 1 to 3 heterozygous introgressed blocks, drawn from a
  pool of shared block locations (so a block is carried by several lines, as resistance
  introgressions are); true F 0.93 to 0.98;
- **F1-like hybrids**: autozygous where the two parents share a haplotype, about 40 % of the genome in
  segments averaging 1.5 Mb, non-autozygous elsewhere;
- **outbred**: non-autozygous everywhere;
- **mixed**: alternating segments, autozygous share drawn between 0.2 and 0.8, segments averaging
  1 Mb.

Reads: the model of `benchmarks/suite/lib/dupintrog.py` on branch sim-dup-introg (150 bp pairs,
fragment 350 +- 40, base qualities 37/25/12 at 85/12/3 %, errors drawn from the quality, no indel
errors, no duplicates), each chromosome copy at half the sample's depth.

    uv run --with numpy python autozygosity_sim.py plan <reference FASTA> <out dir>
    uv run --with numpy python autozygosity_sim.py reads <out dir> <sample> <coverage> <R1> <R2>
"""

import gzip
import json
import os
import random
import subprocess
import sys

import numpy as np

STRETCHES = [("SL4.0ch01", 5_000_001, 9_000_000), ("SL4.0ch03", 58_000_001, 62_000_000),
             ("SL4.0ch05", 60_000_001, 64_000_000)]
SEED = 20261206
GROUPS = [("inbred", 20), ("hybrid", 10), ("outbred", 10), ("mixed", 10)]
BACKGROUND_PER_KB = 1.0          # variant sites a kb in the population
INDEL_SHARE = 1 / 7
MIN_AF, MAX_AF = 0.05, 0.95
DONOR_PER_KB = 6.8               # owner's tomato analysis: 5.9 SNVs + 0.93 indels a kb in blocks
BLOCK_POOL = 8                   # shared block locations
BLOCK_LENGTHS = (150_000, 400_000)
BLOCKS_PER_LINE = (1, 3)
HYBRID_AZ_SHARE, HYBRID_SEGMENT = 0.4, 1_500_000
MIXED_SEGMENT = 1_000_000
MIN_SPACING = 12
MAX_INDEL = 6
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}
BASES = "ACGT"
READ_LEN = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 350, 40, 200, 600
QUALITIES = [(37, 0.85), (25, 0.12), (12, 0.03)]


def contig_name(c):
    return f"{c[0]}_{c[1]}"


def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        seqs[name] = "".join(parts).upper()
    return seqs


def draw_variant(rng, seq, taken, lo, hi):
    for _ in range(1000):
        p = rng.randrange(max(lo, 1), min(hi, len(seq) - MAX_INDEL - 2))
        if taken[max(0, p - MIN_SPACING):p + MAX_INDEL + MIN_SPACING].any():
            continue
        if seq[p] not in BASES:
            continue
        if rng.random() < INDEL_SHARE:
            n = min(MAX_INDEL, 1 + int(rng.expovariate(0.7)))
            if rng.random() < 0.5:
                ref, alt = seq[p:p + n + 1], seq[p]
                if any(b not in BASES for b in ref):
                    continue
            else:
                ref, alt = seq[p], seq[p] + "".join(rng.choice(BASES) for _ in range(n))
        else:
            ref = seq[p]
            alt = TRANSITIONS[ref] if rng.random() < 2 / 3 else rng.choice(
                [b for b in BASES if b not in (ref, TRANSITIONS[ref])])
        taken[max(0, p - MIN_SPACING):p + len(ref) + MIN_SPACING] = True
        return (p, ref, alt)
    raise RuntimeError("no free position")


def alternating(rng, length, az_share, mean_segment):
    """Segments [(start0, end0, 'AZ'|'NAZ')] alternating, with exponential lengths whose means give
    the autozygous share."""
    mean = {"AZ": mean_segment * az_share * 2, "NAZ": mean_segment * (1 - az_share) * 2}
    state = "AZ" if rng.random() < az_share else "NAZ"
    out, at = [], 0
    while at < length:
        L = max(20_000, int(rng.expovariate(1 / max(mean[state], 1))))
        out.append((at, min(length, at + L), state))
        at += L
        state = "NAZ" if state == "AZ" else "AZ"
    return out


def plan(reference_fa, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    rng = random.Random(SEED)
    npr = np.random.default_rng(SEED)
    # the reference: the three stretches as contigs of their own
    ref_path = os.path.join(out_dir, "reference.fa")
    seqs = {}
    with open(ref_path, "w") as fh:
        for c in STRETCHES:
            out = subprocess.run(["samtools", "faidx", reference_fa, f"{c[0]}:{c[1]}-{c[2]}"],
                                 capture_output=True, text=True, check=True).stdout
            seq = "".join(out.splitlines()[1:]).upper()
            seqs[contig_name(c)] = seq
            fh.write(f">{contig_name(c)}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    subprocess.run(["samtools", "faidx", ref_path], check=True)

    samples = [f"{g}_{i:02d}" for g, n in GROUPS for i in range(1, n + 1)]
    contigs = list(seqs)
    taken = {c: np.zeros(len(seqs[c]) + 1, dtype=bool) for c in contigs}

    # shared introgressed block locations, then their donor variants
    pool = []
    for b in range(BLOCK_POOL):
        c = contigs[b % len(contigs)]
        L = rng.randrange(*BLOCK_LENGTHS)
        for _ in range(1000):
            s = rng.randrange(100_000, len(seqs[c]) - L - 100_000)
            if all(not (s < e2 + 50_000 and s + L + 50_000 > s2) for c2, s2, e2, _ in pool if c2 == c):
                break
        n = round(DONOR_PER_KB * L / 1000)
        variants = sorted(draw_variant(rng, seqs[c], taken[c], s, s + L) for _ in range(n))
        pool.append((c, s, s + L, variants))

    # background variants and their frequencies
    background = {}
    for c in contigs:
        n = round(BACKGROUND_PER_KB * len(seqs[c]) / 1000)
        vs = []
        for _ in range(n):
            try:
                vs.append(draw_variant(rng, seqs[c], taken[c], 0, len(seqs[c])))
            except RuntimeError:
                break
        vs.sort()
        background[c] = dict(variants=vs, af=npr.uniform(MIN_AF, MAX_AF, len(vs)).tolist())

    # each sample's segments and blocks
    design = {}
    for s in samples:
        group = s.split("_")[0]
        segs, blocks = {}, []
        for c in contigs:
            L = len(seqs[c])
            if group == "inbred":
                segs[c] = [(0, L, "AZ")]
            elif group == "outbred":
                segs[c] = [(0, L, "NAZ")]
            elif group == "hybrid":
                segs[c] = alternating(rng, L, HYBRID_AZ_SHARE, HYBRID_SEGMENT)
            else:
                segs[c] = alternating(rng, L, design.setdefault("_mixed_share", {}).setdefault(
                    s, rng.uniform(0.2, 0.8)), MIXED_SEGMENT)
        if group == "inbred":
            blocks = sorted(rng.sample(range(BLOCK_POOL), rng.randint(*BLOCKS_PER_LINE)))
        design[s] = dict(group=group, segments=segs, blocks=blocks)
    design.pop("_mixed_share", None)

    # genotypes: per sample per contig, haplotype 0 and 1 for every background variant
    genotypes = {}
    for s in samples:
        d = design[s]
        g = {}
        for c in contigs:
            vs, af = background[c]["variants"], np.array(background[c]["af"])
            pos = np.array([v[0] for v in vs])
            h0 = npr.random(len(vs)) < af
            h1i = npr.random(len(vs)) < af
            az = np.zeros(len(vs), dtype=bool)
            for a, b, st in d["segments"][c]:
                if st == "AZ":
                    az |= (pos >= a) & (pos < b)
            h1 = np.where(az, h0, h1i)
            g[c] = (h0.astype(np.uint8).tolist(), h1.astype(np.uint8).tolist())
        genotypes[s] = g

    plan_doc = dict(contigs=contigs, lengths={c: len(seqs[c]) for c in contigs}, samples=samples,
                    pool=pool, background=background, design=design, genotypes=genotypes)
    with open(os.path.join(out_dir, "plan.json"), "w") as fh:
        json.dump(plan_doc, fh)
    write_truth(out_dir, plan_doc)


def blocks_of(p, s, c):
    return [p["pool"][b] for b in p["design"][s]["blocks"] if p["pool"][b][0] == c]


def truth_states(p, s, c):
    """[(start0, end0, 'AZ'|'NAZ')] with the introgressed blocks cut in as NAZ."""
    segs = list(p["design"][s]["segments"][c])
    for _, a, b, _ in blocks_of(p, s, c):
        new = []
        for x, y, st in segs:
            if y <= a or x >= b:
                new.append((x, y, st))
                continue
            if x < a:
                new.append((x, a, st))
            new.append((max(x, a), min(y, b), "NAZ"))
            if y > b:
                new.append((b, y, st))
        segs = new
    merged = []
    for seg in segs:
        if merged and merged[-1][2] == seg[2] and merged[-1][1] == seg[0]:
            merged[-1] = (merged[-1][0], seg[1], seg[2])
        else:
            merged.append(seg)
    return merged


def write_truth(out_dir, p):
    samples, contigs = p["samples"], p["contigs"]
    with open(os.path.join(out_dir, "truth_segments.tsv"), "w") as fh:
        fh.write("sample\tgroup\tcontig\tstart\tend\tstate\tin_block\n")
        for s in samples:
            for c in contigs:
                for a, b, st in truth_states(p, s, c):
                    in_block = any(a >= x and b <= y for _, x, y, _ in blocks_of(p, s, c))
                    fh.write(f"{s}\t{p['design'][s]['group']}\t{c}\t{a + 1}\t{b}\t{st}\t{int(in_block)}\n")
    records = []
    for c in contigs:
        vs = p["background"][c]["variants"]
        for v, (pos, ref, alt) in enumerate(vs):
            cells = []
            for s in samples:
                h = [p["genotypes"][s][c][0][v], p["genotypes"][s][c][1][v]]
                if any(x <= pos < y for _, x, y, _ in blocks_of(p, s, c)):
                    h[1] = 0
                cells.append(f"{h[0]}|{h[1]}")
            records.append((contigs.index(c), pos, c, ref, alt, "background", cells))
        for bi, (bc, x, y, variants) in enumerate(p["pool"]):
            if bc != c:
                continue
            for pos, ref, alt in variants:
                cells = [("0|1" if bi in p["design"][s]["blocks"] else "0|0") for s in samples]
                records.append((contigs.index(c), pos, c, ref, alt, f"block{bi}", cells))
    records.sort()
    with open(os.path.join(out_dir, "truth.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c in contigs:
            fh.write(f"##contig=<ID={c},length={p['lengths'][c]}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write('##INFO=<ID=SEG,Number=1,Type=String,Description="background or block">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for _, pos, c, ref, alt, seg, cells in records:
            if all(x == "0|0" for x in cells):
                continue
            fh.write(f"{c}\t{pos + 1}\t.\t{ref}\t{alt}\t.\tPASS\tSEG={seg}\tGT\t" + "\t".join(cells) + "\n")


def apply(seq, variants):
    out, cursor = [], 0
    for pos, ref, alt in sorted(variants):
        out.append(seq[cursor:pos])
        out.append(alt)
        cursor = pos + len(ref)
    out.append(seq[cursor:])
    return "".join(out)


def sample_haplotypes(p, seqs, s):
    """[(contig, sequence)] for the sample's two copies of each contig."""
    out = []
    for c in p["contigs"]:
        vs = p["background"][c]["variants"]
        blocks = blocks_of(p, s, c)
        for h in (0, 1):
            alleles = p["genotypes"][s][c][h]
            chosen = []
            for v, var in enumerate(vs):
                if not alleles[v]:
                    continue
                if h == 1 and any(x <= var[0] < y for _, x, y, _ in blocks):
                    continue
                chosen.append(tuple(var))
            if h == 1:
                for _, _, _, variants in blocks:
                    chosen.extend(tuple(v) for v in variants)
            out.append((c, apply(seqs[c], chosen)))
    return out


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
    for r in (r1, r2):
        r = r.copy()
        qs = np.array([q for q, _ in QUALITIES])
        share = np.array([w for _, w in QUALITIES])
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
    seqs = read_fasta(os.path.join(out_dir, "reference.fa"))
    npr = np.random.default_rng(SEED * 1000 + p["samples"].index(sample))
    n_read = 0
    with gzip.open(r1_path, "wb", compresslevel=1) as f1, gzip.open(r2_path, "wb", compresslevel=1) as f2:
        for _, hap in sample_haplotypes(p, seqs, sample):
            n_pairs = int(round(coverage / 2 * len(hap) / (2 * READ_LEN)))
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


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        plan(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "reads":
        reads(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5], sys.argv[6])
    else:
        sys.exit(f"unknown command {sys.argv[1]}")
