"""Duplications, introgressed blocks and uneven depth over real tomato sequence: the planted genomes
and their reads, for measuring segment detection (`examples/segment_detection.rs`).

A copy of `benchmarks/suite/lib/dupintrog.py` (branch `sim-dup-introg`), with three things added:

- each duplication has its own length, divergence and frequency (`duplication.segments`);
- **a duplication may be polymorphic in the samples without it**: a share of them carries, at the one
  copy they have, the haplotype the extra copy came from, so that nine in ten of the copies'
  differences are true homozygous variants there. The samples with the duplication keep the
  reference haplotype at the reference copy;
- **uneven depth**: reads are kept with a probability that varies smoothly along the genome, half of
  the variation shared by every sample and half of its own.

Two situations that a filter against misplaced reads can get wrong, each planted on a stretch of
the real tomato reference, with the rest of the stretch as plain background:

- **A duplication the sample carries and the reference does not.** The extra copy is a copy of a
  reference segment that differs from it at a set divergence. The reference holds the segment once,
  so the copy's reads map onto it at full mapping quality, and where the copies differ they look
  like low-share heterozygotes at extra depth: one read in three for one extra copy on one
  chromosome, one in two for an extra copy on both. **A difference between the two copies is not a
  variant of the reference locus**: it is not in the truth, and a call there is false. Each extra
  copy is written as a sequence of its own in the sample's genome (as if it sat elsewhere), so no
  read spans a junction with the reference copy.
- **An introgressed block.** A haplotype from a distant population replaces the sample's own over a
  block, carrying real SNPs and indels much denser than the background, on one chromosome or both.
  Every one of them is a true variant.

Background variants (SNPs and indels) are drawn everywhere, at the background density, in clusters
(a run of variants each within a few tens of bases of the last, as in real tomato), each cluster
carried together: every sample's genotype for a cluster is drawn once, from an ALT frequency
uniform between 0.05 and 0.95 and an inbreeding coefficient: with probability F the two
chromosomes carry the same allele. Inside an
introgressed block a donor chromosome carries the donor's variants instead of the background.
Inside a duplicated segment the background variants sit on the reference copy only.

Reads are 150 bp pairs, fragment length normal around 350 bases, sequencing errors drawn from each
base's quality (85 in 100 bases at Q37, 12 at Q25, 3 at Q12, so the qualities are calibrated), no
indel errors and no PCR duplicates. Every chromosome copy, extra copies included, is read at half
the sample's depth.

Two commands, run by the benchmark inside the dev container with numpy:

    python dupintrog.py plan <reference segment FASTA> <out dir> <settings JSON>
    python dupintrog.py reads <out dir> <sample> <coverage> <R1.fastq.gz> <R2.fastq.gz>

`plan` writes `plan.json` (everything `reads` needs), `truth.vcf` (every true variant, every
sample's phased genotype), `copy_differences.vcf` (the differences between each duplicated segment
and its copy, which are not variants), `segments.tsv` (each planted segment and every sample's
state there) and `regions.bed`.
"""

import gzip
import json
import os
import random
import sys

import numpy as np

READ_LEN = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 350, 40, 200, 600
# (quality, share of bases): the error probability of a base is its quality's.
QUALITIES = [(37, 0.85), (25, 0.12), (12, 0.03)]
# No two planted differences (variants or copy differences) closer than this, so every one is
# scored as itself and none merge into one record.
MIN_SPACING = 12
MAX_INDEL = 6
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}
BASES = "ACGT"


# ---- the plan ------------------------------------------------------------------------------------


def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                parts.append(line.strip())
    return name, "".join(parts).upper()


class Occupancy:
    """Which reference bases already hold a planted difference, with the spacing around it."""

    def __init__(self, seq):
        self.seq = seq
        self.taken = np.zeros(len(seq) + 1, dtype=bool)
        acgt = np.frombuffer(seq.encode(), dtype=np.uint8)
        self.not_acgt = ~np.isin(acgt, np.frombuffer(b"ACGT", dtype=np.uint8))

    def free(self, start, end):
        lo, hi = max(0, start - MIN_SPACING), min(len(self.seq), end + MIN_SPACING)
        return not self.taken[lo:hi].any() and not self.not_acgt[start:end].any()

    def take(self, start, end):
        self.taken[max(0, start - MIN_SPACING):min(len(self.seq), end + MIN_SPACING)] = True


def draw_difference(rng, seq, occ, lo, hi, indel_share, tries=1000):
    """One SNP or indel at a free position in [lo, hi): (pos0, ref, alt), anchored VCF-style.
    None when `tries` positions are all taken and `tries` is below 1000 (a cluster's neighbour)."""
    if hi - MAX_INDEL - 2 <= lo + 1:
        return None
    for _ in range(tries):
        p = rng.randrange(lo + 1, hi - MAX_INDEL - 2)
        if rng.random() < indel_share:
            n = min(MAX_INDEL, 1 + int(rng.expovariate(0.7)))
            if rng.random() < 0.5:  # deletion of n bases after the anchor
                span = (p, p + n + 1)
                ref, alt = seq[p:p + n + 1], seq[p]
            else:
                span = (p, p + 1)
                ref, alt = seq[p], seq[p] + "".join(rng.choice(BASES) for _ in range(n))
        else:
            span = (p, p + 1)
            ref = seq[p]
            if ref not in BASES:
                continue
            alt = TRANSITIONS[ref] if rng.random() < 2 / 3 else rng.choice(
                [b for b in BASES if b not in (ref, TRANSITIONS[ref])])
        if occ.free(*span):
            occ.take(*span)
            return (p, ref, alt)
    if tries < 1000:
        return None
    raise RuntimeError("no free position left for a planted difference")


def place_segments(rng, length, lengths, margin):
    """Non-overlapping [start, end) intervals of the given lengths, at least `margin` apart and
    from the ends; returned in the order of `lengths`."""
    for _ in range(10_000):
        placed = []
        ok = True
        for L in lengths:
            for _ in range(2000):
                s = rng.randrange(margin, length - L - margin)
                if all(s + L + margin <= a or s >= b + margin for a, b in placed):
                    placed.append((s, s + L))
                    break
            else:
                ok = False
                break
        if ok:
            return placed
    raise RuntimeError("the segments do not fit in the reference stretch")


def carriers(rng, samples, frequency, het_share):
    """{sample: 1 or 2}: round(frequency * n) carriers, round(het_share * carriers) of them on one
    chromosome only."""
    k = round(frequency * len(samples))
    chosen = rng.sample(samples, k)
    n_het = round(het_share * k)
    return {s: (1 if i < n_het else 2) for i, s in enumerate(chosen)}


def plan(reference_fa, out_dir, settings):
    s = settings
    rng = random.Random(s["seed"])
    contig, seq = read_fasta(reference_fa)
    L = len(seq)
    occ = Occupancy(seq)
    cohort = [f"C{i:02d}" for i in range(1, s["cohort_size"] + 1)]
    singles = ["S_het", "S_hom", "S_none"]
    samples = cohort + singles

    # ---- where the segments go
    intro = s["introgression"]
    dup = s["duplication"]
    dup_specs = dup["segments"]
    lengths = list(intro["block_lengths"]) + [g["length"] for g in dup_specs]
    placed = place_segments(rng, L, lengths, s["segment_margin"])
    segments = []
    for i, (start, end) in enumerate(placed[:len(intro["block_lengths"])]):
        segments.append(dict(id=f"I{i + 1}", kind="introgression", start=start, end=end,
                             frequency=intro["frequencies"][i]))
    for j, ((start, end), spec) in enumerate(zip(placed[len(intro["block_lengths"]):], dup_specs)):
        segments.append(dict(id=f"D{j + 1}", kind="duplication", start=start, end=end,
                             divergence=spec["divergence"], frequency=spec["frequency"],
                             one_copy_alternative=spec.get("one_copy_alternative", 0.0)))
    segments.sort(key=lambda g: g["start"])

    # ---- who carries what: the cohort by frequency, the single samples by design
    for g in segments:
        het_share = intro["het_share"] if g["kind"] == "introgression" else dup["het_share"]
        state = carriers(rng, cohort, g["frequency"], het_share)
        state.update({"S_het": 1, "S_hom": 2})
        g["state"] = {x: state.get(x, 0) for x in samples}
        if g["kind"] == "duplication":
            others = [x for x in cohort if g["state"][x] == 0]
            chosen = rng.sample(others, round(g["one_copy_alternative"] * len(others)))
            g["alternative_samples"] = sorted(chosen)

    # ---- the planted differences: introgression donors first (densest), then copy differences,
    # then the background
    for g in segments:
        if g["kind"] == "introgression":
            n = round(intro["density_per_kb"] * (g["end"] - g["start"]) / 1000)
            g["variants"] = sorted(draw_difference(rng, seq, occ, g["start"], g["end"],
                                                   intro["indel_share"]) for _ in range(n))
        else:
            n = round(g["divergence"] * (g["end"] - g["start"]))
            g["copy_differences"] = sorted(draw_difference(rng, seq, occ, g["start"], g["end"],
                                                           dup["indel_share"]) for _ in range(n))
            # which of the differences each one-copy sample of the other haplotype carries
            g["alternative_carried"] = {x: [rng.random() < 0.9 for _ in g["copy_differences"]]
                                        for x in g["alternative_samples"]}
    # The background comes in clusters: a first variant anywhere, then each further one within
    # `cluster_gap` bases of the one before, until a draw of probability `cluster_stop` ends the
    # cluster (so 1 / cluster_stop variants a cluster on average). A cluster is one old haplotype
    # patch: its variants share one ALT frequency and are carried together, by the same samples.
    bg = s["background"]
    n_bg = round(bg["density_per_kb"] * L / 1000)
    background, cluster_of = [], []
    while len(background) < n_bg:
        v = draw_difference(rng, seq, occ, 0, L, bg["indel_share"])
        c = len(set(cluster_of))
        background.append(v)
        cluster_of.append(c)
        while len(background) < n_bg and rng.random() >= bg["cluster_stop"]:
            end = v[0] + len(v[1])
            v = draw_difference(rng, seq, occ, end + MIN_SPACING, min(L, end + bg["cluster_gap"]),
                                bg["indel_share"], tries=50)
            if v is None:
                break
            background.append(v)
            cluster_of.append(c)
    order = sorted(range(len(background)), key=lambda i: background[i])
    background = [background[i] for i in order]
    cluster_of = np.array([cluster_of[i] for i in order])

    # ---- background genotypes: [sample][variant] -> (allele on chromosome 0, on chromosome 1),
    # drawn per cluster
    npr = np.random.default_rng(s["seed"])
    n_c = int(cluster_of.max()) + 1
    af = npr.uniform(0.05, 0.95, size=n_c)
    n_s = len(samples)
    autozygous = npr.random((n_s, n_c)) < bg["inbreeding"]
    h0 = npr.random((n_s, n_c)) < af
    h1 = np.where(autozygous, h0, npr.random((n_s, n_c)) < af)
    bg_gt = np.stack([h0, h1], axis=2).astype(np.uint8)[:, cluster_of, :]  # samples × variants × 2

    plan_doc = dict(contig=contig, length=L, samples=samples, cohort=cohort, singles=singles,
                    background=background, background_gt=bg_gt.tolist(), segments=segments,
                    settings=settings)
    with open(os.path.join(out_dir, "plan.json"), "w") as fh:
        json.dump(plan_doc, fh)
    _write_truth(out_dir, plan_doc)
    _write_copy_differences(out_dir, plan_doc)
    with open(os.path.join(out_dir, "segments.tsv"), "w") as fh:
        fh.write("id\tkind\tstart0\tend0\tdivergence\tfrequency\tplanted\t"
                 + "\t".join(samples) + "\n")
        for g in segments:
            planted = len(g.get("variants", g.get("copy_differences", [])))
            fh.write(f"{g['id']}\t{g['kind']}\t{g['start']}\t{g['end']}\t"
                     f"{g.get('divergence', '')}\t{g['frequency']}\t{planted}\t"
                     + "\t".join(str(g["state"][x]) for x in samples) + "\n")
    with open(os.path.join(out_dir, "regions.bed"), "w") as fh:
        fh.write(f"{contig}\t0\t{L}\n")
    return plan_doc


def _donor_haplotypes(g, sample):
    """Which chromosomes of `sample` carry segment g's event: () none, (0,) one, (0, 1) both."""
    return {0: (), 1: (0,), 2: (0, 1)}[g["state"][sample]]


def _vcf_header(contig, length, samples):
    return ("##fileformat=VCFv4.2\n"
            f"##contig=<ID={contig},length={length}>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##INFO=<ID=SEG,Number=1,Type=String,Description="Planted segment, or background">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")


def _write_truth(out_dir, p):
    samples = p["samples"]
    intro = [g for g in p["segments"] if g["kind"] == "introgression"]
    records = []
    gt = p["background_gt"]
    for v, (pos, ref, alt) in enumerate(p["background"]):
        block = next((g for g in intro if g["start"] <= pos < g["end"]), None)
        cells = []
        for si, x in enumerate(samples):
            a = list(gt[si][v])
            if block is not None:
                for h in _donor_haplotypes(block, x):
                    a[h] = 0  # the donor's chromosome does not carry the background allele
            cells.append(f"{a[0]}|{a[1]}")
        records.append((pos, ref, alt, block["id"] if block else "background", cells))
    for g in intro:
        for pos, ref, alt in g["variants"]:
            cells = []
            for x in samples:
                hs = _donor_haplotypes(g, x)
                cells.append(f"{int(0 in hs)}|{int(1 in hs)}")
            records.append((pos, ref, alt, g["id"], cells))
    for g in p["segments"]:
        for i, (pos, ref, alt) in enumerate(g.get("copy_differences", [])):
            carried = [x in g["alternative_carried"] and g["alternative_carried"][x][i]
                       for x in samples]
            if any(carried):
                records.append((pos, ref, alt, g["id"], ["1|1" if c else "0|0" for c in carried]))
    records.sort()
    with open(os.path.join(out_dir, "truth.vcf"), "w") as fh:
        fh.write(_vcf_header(p["contig"], p["length"], samples))
        for pos, ref, alt, seg, cells in records:
            fh.write(f"{p['contig']}\t{pos + 1}\t.\t{ref}\t{alt}\t.\tPASS\tSEG={seg}\tGT\t"
                     + "\t".join(cells) + "\n")


def _write_copy_differences(out_dir, p):
    with open(os.path.join(out_dir, "copy_differences.vcf"), "w") as fh:
        fh.write(_vcf_header(p["contig"], p["length"], []).replace("\tFORMAT\t\n", "\n"))
        for g in p["segments"]:
            for pos, ref, alt in g.get("copy_differences", []):
                fh.write(f"{p['contig']}\t{pos + 1}\t.\t{ref}\t{alt}\t.\tPASS\tSEG={g['id']}\n")


# ---- the sample's genome and its reads -----------------------------------------------------------


def apply(seq, offset, variants):
    """`seq` (starting at reference position `offset`) with the variants applied."""
    out, cursor = [], 0
    for pos, ref, alt in sorted(variants):
        i = pos - offset
        out.append(seq[cursor:i])
        out.append(alt)
        cursor = i + len(ref)
    out.append(seq[cursor:])
    return "".join(out)


def sample_genome(p, seq, sample):
    """The sample's sequences: its two chromosomes over the stretch, then each extra copy."""
    si = p["samples"].index(sample)
    gt = p["background_gt"][si]
    intro = [g for g in p["segments"] if g["kind"] == "introgression"]
    dups = [g for g in p["segments"] if g["kind"] == "duplication"]
    seqs = []
    for h in (0, 1):
        donor_blocks = [g for g in intro if h in _donor_haplotypes(g, sample)]
        variants = []
        for v, var in enumerate(p["background"]):
            if gt[v][h] and not any(g["start"] <= var[0] < g["end"] for g in donor_blocks):
                variants.append(tuple(var))
        for g in donor_blocks:
            variants.extend(tuple(v) for v in g["variants"])
        for g in dups:
            carried = g["alternative_carried"].get(sample)
            if carried:
                variants.extend(tuple(v) for v, c in zip(g["copy_differences"], carried) if c)
        seqs.append((0, apply(seq, 0, variants)))
        for g in dups:
            if h in _donor_haplotypes(g, sample):
                seqs.append((g["start"], apply(seq[g["start"]:g["end"]], g["start"],
                                               [tuple(v) for v in g["copy_differences"]])))
    return seqs


_COMPLEMENT = np.zeros(256, dtype=np.uint8)
for _a, _b in zip(b"ACGTN", b"TGCAN"):
    _COMPLEMENT[_a] = _b
_CODE = np.frombuffer(b"ACGT", dtype=np.uint8)


def uneven_depth(p, sample):
    """The share of fragments kept at each 100 bases of the reference, its largest value 1: two
    smooth random curves, of 3 kb and 30 kb, each half shared by every sample and half its own."""
    n = p["length"] // 100 + 1
    log_depth = np.zeros(n)
    seed = p["settings"]["seed"]
    for spread, length in p["settings"]["uneven_depth"]:
        half = length // 100
        window = np.exp(-0.5 * (np.arange(-3 * half, 3 * half + 1) / half) ** 2)
        for source in (seed * 77 + half, seed * 77 + half + 1000 * (1 + p["samples"].index(sample))):
            noise = np.random.default_rng(source).normal(size=n + len(window) - 1)
            log_depth += spread * np.sqrt(0.5) * np.convolve(noise, window, "valid") / np.sqrt(
                (window ** 2).sum())
    kept = np.exp(np.clip(log_depth, -1, 1))
    return kept / kept.max(), kept.max() / kept.mean()


def _pairs(npr, hap, n_pairs, offset, kept):
    """(R1, R2, Q1, Q2) arrays of n_pairs × READ_LEN ASCII bytes from one sequence."""
    arr = np.frombuffer(hap.encode(), dtype=np.uint8)
    L = len(arr)
    frag = np.clip(np.rint(npr.normal(FRAGMENT_MEAN, FRAGMENT_SD, n_pairs)), FRAGMENT_MIN,
                   min(FRAGMENT_MAX, L)).astype(np.int64)
    start = (npr.random(n_pairs) * (L - frag + 1)).astype(np.int64)
    keep = npr.random(n_pairs) < kept[np.minimum((offset + start) // 100, len(kept) - 1)]
    frag, start = frag[keep], start[keep]
    n_pairs = len(start)
    idx = np.arange(READ_LEN)
    left = arr[start[:, None] + idx[None, :]]
    right_fwd = arr[(start + frag - READ_LEN)[:, None] + idx[None, :]]
    right = _COMPLEMENT[right_fwd[:, ::-1]]
    minus = npr.random(n_pairs) < 0.5  # the fragment read from the other strand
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
    _, seq = read_fasta(os.path.join(out_dir, "reference.fa"))
    seed = p["settings"]["seed"] * 1000 + p["samples"].index(sample)
    npr = np.random.default_rng(seed)
    n_read = 0
    with gzip.open(r1_path, "wb", compresslevel=1) as f1, gzip.open(r2_path, "wb",
                                                                    compresslevel=1) as f2:
        kept, drawn_for_each_kept = uneven_depth(p, sample)
        for offset, hap in sample_genome(p, seq, sample):
            # Each chromosome copy at half the sample's depth.
            n_pairs = int(round(coverage / 2 * len(hap) / (2 * READ_LEN) * drawn_for_each_kept))
            for chunk in range(0, n_pairs, 200_000):
                n = min(200_000, n_pairs - chunk)
                r1, r2, q1, q2 = _pairs(npr, hap, n, offset, kept)
                b1, b2 = [], []
                for i in range(len(r1)):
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
        with open(sys.argv[4]) as fh:
            plan(sys.argv[2], sys.argv[3], json.load(fh))
    elif cmd == "reads":
        reads(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5], sys.argv[6])
    else:
        sys.exit(f"unknown command {cmd}")
