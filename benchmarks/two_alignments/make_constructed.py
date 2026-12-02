"""Build the constructed cases of one configuration: reference, reads, alignments, expected answer.

    uv run --with pysam python make_constructed.py --out DIR --samples N --depth D \
        [--seed S] [--genomes ~/genomes] [--threads 4]

Every shape of `shapes.py` becomes one contig: 1,000 bases of flank, the window, 1,000 bases of
flank. Each sample's two copies of every contig carry the alleles its genotype names. Reads are
simulated from each copy with wgsim (2 x 150, fragments 350 +- 50, substitution errors at
0.2% a base, no mutations of its own) and aligned to the reference with minimap2 -ax sr, one
read group a sample. No CIGAR is written by hand.

Writes into DIR:
  reference.fa(.fai)        the contigs
  bams/<sample>.bam(.bai)   one sample each
  cases.tsv                 case, category, contig, window start, end (0-based, half-open),
                            shape, samples, depth
  expected.tsv              case, sample, haplotype 1, haplotype 2 (window sequences)
  seeds.tsv                 the wgsim seed and read-pair count of every copy
"""

import argparse
import os
import random
import subprocess
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shapes import SHAPES  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FLANK = 1000
READ_LEN = 150
ERROR_RATE = 0.002
GENOME_FASTA = {
    "grch38": "h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna",
    "tomato": "s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa",
}


def random_flank(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def build_contig(shape, genomes, seed):
    """(contig reference sequence, window start, window end, allele window sequences)."""
    if "genome" in shape:
        fa = pysam.FastaFile(os.path.join(genomes, GENOME_FASTA[shape["genome"]]))
        ws1, we1 = shape["window"]  # 1-based, inclusive
        ws, we = ws1 - 1, we1
        cs = ws - FLANK
        contig = fa.fetch(shape["chrom"], cs, we + FLANK).upper()
        window = contig[ws - cs:we - cs]
        alleles = []
        for edits in shape["edits"]:
            seq, pos = [], ws
            for p, ref, alt in sorted(edits):
                p0 = p - 1
                got = contig[p0 - cs:p0 - cs + len(ref)]
                if got != ref:
                    raise ValueError(f"{shape['name']}: reference at {p} is {got}, not {ref}")
                if p0 < pos or p0 + len(ref) > we:
                    raise ValueError(f"{shape['name']}: edit at {p} outside the window or overlapping")
                seq.append(contig[pos - cs:p0 - cs])
                seq.append(alt)
                pos = p0 + len(ref)
            seq.append(contig[pos - cs:we - cs])
            alleles.append("".join(seq))
        assert alleles[0] == window
        return contig, FLANK, FLANK + len(window), alleles
    rng = random.Random(f"{seed}:{shape['name']}")
    left, right = random_flank(rng, FLANK), random_flank(rng, FLANK)
    window = shape["alleles"][0]
    return left + window + right, FLANK, FLANK + len(window), list(shape["alleles"])


# The calling floor (fewest copies an STR needs), motif lengths 1 to 6, as in the stuttering
# benchmark (`CALLING_FLOOR`, examples/ng_str_stutter_benchmark.rs).
FLOOR = {1: 8, 2: 6, 3: 6, 4: 6, 5: 5, 6: 4}
# The stuttering benchmark's stutter shape (examples/ng_str_stutter_benchmark.rs, ONE_UNIT_SHARE
# and the `pcr` level's shorter share): of the molecules that stutter, 78% come out shorter; 85%
# by one unit, 0.15 x 0.85 by two (three and four units are left out here).
SHORTER_SHARE = 0.78
STEP_SHARE = {1: 0.85, 2: 0.85 * 0.15}


def load_rates(path):
    """{(period, repeats): share of molecules that stutter} from the benchmark's rates table."""
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            _level, p, r, x = line.split()
            out[(int(p), int(r))] = float(x)
    return out


def rate_of(rates, period, repeats):
    top = max(r for p, r in rates if p == period)
    return rates[(period, min(repeats, top))]


def primitive(motif):
    return all(motif[:len(motif) - d] != motif[d:] for d in range(1, len(motif))
               if len(motif) % d == 0)


def tandem_runs(seq, lo, hi):
    """Every pure tandem run inside seq[lo:hi] with at least the calling floor's copies:
    (start, end, period, copies, motif)."""
    runs = []
    for p in range(1, 7):
        i = lo
        while i < hi - p:
            j = i
            while j + p < hi and seq[j] == seq[j + p]:
                j += 1
            copies = (j + p - i) // p
            motif = seq[i:i + p]
            if copies >= FLOOR[p] and primitive(motif):
                runs.append((i, i + copies * p, p, copies, motif))
                i = j + 1
            else:
                i += 1
    return runs


def poisson(rng, lam):
    if lam <= 0:
        return 0
    if lam > 30:
        return max(0, round(rng.gauss(lam, lam ** 0.5)))
    import math
    limit, k, prod = math.exp(-lam), 0, rng.random()
    while prod > limit:
        k += 1
        prod *= rng.random()
    return k


def stutter_molecules(contigs, sample, copy, pairs, total_len, rates, seed):
    """The stutter products of one sample's copy: (contig, its sequence with one STR a unit or two
    shorter or longer, label, read pairs to draw). Each STR stutters at the benchmark's `pcr` rate
    for its motif length and its copies in this allele; the pairs are a Poisson draw around
    (the copy's pairs on this contig) x rate x direction share x step share."""
    rng = random.Random(f"{seed}:stutter:{sample}:{copy}")
    out = []
    for name, seq, ws, we, alleles, shape in contigs:
        gt = shape["genotypes"][sample % len(shape["genotypes"])]
        allele = alleles[gt[copy]]
        hap = seq[:ws] + allele + seq[we:]
        contig_pairs = pairs * len(seq) / total_len
        for (s, e, p, copies, motif) in tandem_runs(hap, ws, ws + len(allele)):
            rate = rate_of(rates, p, copies)
            for step, share in STEP_SHARE.items():
                for sign, dshare in ((-1, SHORTER_SHARE), (1, 1 - SHORTER_SHARE)):
                    n = poisson(rng, contig_pairs * rate * dshare * share)
                    if n == 0 or (sign < 0 and copies - step < 2):
                        continue
                    if sign < 0:
                        variant = hap[:s] + hap[s + step * p:]
                    else:
                        variant = hap[:s] + motif * step + hap[s:]
                    out.append((name, variant, f"{motif}{'-' if sign < 0 else '+'}{step}", n))
    return out


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def run(cmd, **kw):
    subprocess.run(cmd, check=True, **kw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", type=int, required=True)
    ap.add_argument("--depth", type=float, required=True)
    ap.add_argument("--seed", type=int, default=1201)
    ap.add_argument("--genomes", default=os.path.expanduser("~/genomes"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--bwa", default="bwa")
    ap.add_argument("--wgsim", default="wgsim")
    ap.add_argument("--aligner", choices=["minimap2", "bwa"], default="minimap2")
    ap.add_argument("--stutter", choices=["none", "pcr"], default="none",
                    help="pcr: add reads from stutter products of every STR in the window")
    ap.add_argument("--stutter-rates", default=os.path.join(HERE, "stutter_rates_pcr.tsv"))
    args = ap.parse_args()
    category = "constructed" + ("_bwa" if args.aligner == "bwa" else "") + \
        ("_stutter" if args.stutter != "none" else "")
    rates = load_rates(args.stutter_rates) if args.stutter != "none" else None
    out = os.path.abspath(args.out)
    os.makedirs(os.path.join(out, "bams"), exist_ok=True)
    work = os.path.join(out, "work")
    os.makedirs(work, exist_ok=True)

    contigs = []  # (name, ref seq, ws, we, alleles, shape)
    for shape in SHAPES:
        seq, ws, we, alleles = build_contig(shape, args.genomes, args.seed)
        contigs.append((shape["name"], seq, ws, we, alleles, shape))
    reference = os.path.join(out, "reference.fa")
    write_fasta(reference, [(c[0], c[1]) for c in contigs])
    pysam.faidx(reference)
    total_len = sum(len(c[1]) for c in contigs)
    tag = category.replace("constructed", "").lstrip("_")
    tag = (tag + "_" if tag else "") + f"s{args.samples}_d{args.depth:g}"
    if args.aligner == "bwa":
        with open(os.devnull, "w") as dn:
            run([args.bwa, "index", reference], stdout=dn, stderr=dn)

    with open(os.path.join(out, "cases.tsv"), "w") as fh:
        fh.write("case\tcategory\tchrom\tstart\tend\tshape\tsamples\tdepth\n")
        for name, _seq, ws, we, _al, _sh in contigs:
            fh.write(f"{name}@{tag}\t{category}\t{name}\t{ws}\t{we}\t{name}\t{args.samples}\t"
                     f"{args.depth:g}\n")
    exp = open(os.path.join(out, "expected.tsv"), "w")
    exp.write("case\tsample\thaplotype1\thaplotype2\n")
    seeds = open(os.path.join(out, "seeds.tsv"), "w")
    seeds.write("sample\tcopy\twgsim_seed\tread_pairs\terror_rate\n")
    # Read pairs per copy: depth counts both mates; each copy carries half the depth.
    pairs = max(1, round(args.depth / 2 * total_len / (2 * READ_LEN)))
    for i in range(args.samples):
        sample = f"sample{i:02d}"
        fastqs = {1: [], 2: []}
        for copy in (0, 1):
            recs = []
            for name, seq, ws, we, alleles, shape in contigs:
                gt = shape["genotypes"][i % len(shape["genotypes"])]
                recs.append((f"{name}__c{copy + 1}", seq[:ws] + alleles[gt[copy]] + seq[we:]))
            hap_fa = os.path.join(work, f"{sample}_c{copy + 1}.fa")
            write_fasta(hap_fa, recs)
            wseed = args.seed * 1000 + i * 2 + copy
            r1 = os.path.join(work, f"{sample}_c{copy + 1}_1.fq")
            r2 = os.path.join(work, f"{sample}_c{copy + 1}_2.fq")
            with open(os.devnull, "w") as dn:
                run([args.wgsim, "-S", str(wseed), "-e", str(ERROR_RATE), "-r", "0", "-R", "0",
                     "-X", "0", "-d", "350", "-s", "50", "-N", str(pairs), "-1", str(READ_LEN),
                     "-2", str(READ_LEN), hap_fa, r1, r2], stdout=dn)
            fastqs[1].append(r1)
            fastqs[2].append(r2)
            seeds.write(f"{sample}\t{copy + 1}\t{wseed}\t{pairs}\t{ERROR_RATE}\n")
            if rates is not None:
                for k, (cname, cseq, label, n) in enumerate(stutter_molecules(
                        contigs, i, copy, pairs, total_len, rates, args.seed)):
                    sfa = os.path.join(work, f"{sample}_c{copy + 1}_s{k}.fa")
                    write_fasta(sfa, [(f"{cname}__c{copy + 1}__{label}", cseq)])
                    sseed = wseed * 1000 + k + 1
                    s1 = os.path.join(work, f"{sample}_c{copy + 1}_s{k}_1.fq")
                    s2 = os.path.join(work, f"{sample}_c{copy + 1}_s{k}_2.fq")
                    with open(os.devnull, "w") as dn:
                        run([args.wgsim, "-S", str(sseed), "-e", str(ERROR_RATE), "-r", "0",
                             "-R", "0", "-X", "0", "-d", "350", "-s", "50", "-N", str(n),
                             "-1", str(READ_LEN), "-2", str(READ_LEN), sfa, s1, s2],
                            stdout=dn, stderr=dn)
                    fastqs[1].append(s1)
                    fastqs[2].append(s2)
                    seeds.write(f"{sample}\t{copy + 1}:{cname}:{label}\t{sseed}\t{n}\t"
                                f"{ERROR_RATE}\n")
        for mate in (1, 2):
            with open(os.path.join(work, f"{sample}_{mate}.fq"), "w") as dst:
                for f in fastqs[mate]:
                    with open(f) as src:
                        dst.write(src.read())
        bam = os.path.join(out, "bams", f"{sample}.bam")
        rg = f"@RG\\tID:{sample}\\tSM:{sample}\\tLB:{sample}\\tPL:ILLUMINA"
        fq = [os.path.join(work, f"{sample}_1.fq"), os.path.join(work, f"{sample}_2.fq")]
        if args.aligner == "bwa":
            cmd = [args.bwa, "mem", "-t", str(args.threads), "-R", rg, reference] + fq
        else:
            cmd = [args.minimap2, "-ax", "sr", "-t", str(args.threads), "-R", rg, reference] + fq
        mm = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                              stderr=open(os.path.join(work, "aligner.log"), "a"))
        run(["samtools", "sort", "-@", str(args.threads), "-o", bam, "-"], stdin=mm.stdout,
            stderr=open(os.path.join(work, "samtools.log"), "a"))
        if mm.wait() != 0:
            raise SystemExit(f"{args.aligner} failed")
        run(["samtools", "index", bam])
        for name, _seq, _ws, _we, alleles, shape in contigs:
            gt = shape["genotypes"][i % len(shape["genotypes"])]
            exp.write(f"{name}@{tag}\t{sample}\t{alleles[gt[0]]}\t{alleles[gt[1]]}\n")
    exp.close()
    seeds.close()
    for f in os.listdir(work):
        if f.endswith(".fq") or f.endswith(".fa"):
            os.remove(os.path.join(work, f))


if __name__ == "__main__":
    sys.exit(main())
