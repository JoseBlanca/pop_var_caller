"""Where the human benchmarks' data come from: the data checkout if it has them, GIAB otherwise.

On the laptop the data checkout holds every file, and they are used as they are: nothing here
changes a path there, so nothing already measured reruns. On a machine without them (a server), the
suite fetches the same data from their public sources as input steps, made once:

- **GRCh38** (the analysis set with decoys, no alts) from NCBI; its index is byte-identical to the
  laptop's copy.
- **Alignments**: GIAB's 300× novoalign BAMs of HG002, HG003 and HG004, fetched through each BAM's
  index over a benchmark's regions only, given the read group the files lack, and sorted. The
  panel's depths are downsampled with the fractions recorded when the laptop's files were made
  (`data/giab_panel/fractions.tsv`); `samtools view -s` keeps a read by its name and the seed, so
  the same fraction keeps the same reads.
- **Truth**: GIAB's v4.2.1 small-variant VCF and confident regions per sample, and the HG002
  tandem-repeat benchmark v1.0.1, cut to each benchmark's regions **widened by `TRUTH_MARGIN`
  bases a side** (`cut_truth`). The scorers still count only what lies inside the regions
  themselves (vcfeval's `-e`, the tract scorer's `--confident-bed`); the margin only keeps the
  truth records a call crossing a region's edge has to be matched against. Every benchmark cuts its
  truth here, from the whole GIAB file, never from a copy someone cut earlier.

The region lists this project chose (the panel's 100 regions per sample, the trio's 100, the
tandem-repeat benchmark's 50,000) are in `benchmarks/suite/data/`, so every machine uses the same
ground; the 5 Mb set's list is `benchmarks/human_genome_bottle/HG002_bench_azar_merged_1000.bed`.
"""

import csv
import gzip
import os
import shlex

from .measure import run_commands
from .steps import Step, file_identity

q = shlex.quote
SUITE_DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")

FTP = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab"
SAMPLE_DIRS = {
    "HG002": ("HG002_NA24385_son", "NIST_HiSeq_HG002_Homogeneity-10953946"),
    "HG003": ("HG003_NA24149_father", "NIST_HiSeq_HG003_Homogeneity-12389378"),
    "HG004": ("HG004_NA24143_mother", "NIST_HiSeq_HG004_Homogeneity-14572558"),
}
REFERENCE_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/"
                 "seqs_for_alignment_pipelines.ucsc_ids/"
                 "GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz")
REFERENCE_GZ_MD5 = "a056c57649f3c9964c68aead3849bbf8"
REFERENCE_NAME = "GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
LOCAL_REFERENCE = os.path.expanduser(f"~/genomes/h_sapiens/gca_grch38/{REFERENCE_NAME}")
TR_TRUTH_URL = (f"{FTP}/release/AshkenazimTrio/HG002_NA24385_son/TandemRepeats_v1.0/GRCh38/"
                "HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz")


def bam_url(sample):
    family, homogeneity = SAMPLE_DIRS[sample]
    return (f"{FTP}/data/AshkenazimTrio/{family}/{homogeneity}/"
            f"NHGRI_Illumina300X_AJtrio_novoalign_bams/{sample}.GRCh38.300x.bam")


def truth_urls(sample):
    family, _ = SAMPLE_DIRS[sample]
    base = f"{FTP}/release/AshkenazimTrio/{family}/NISTv4.2.1/GRCh38/{sample}_GRCh38_1_22_v4.2.1"
    return base + "_benchmark.vcf.gz", base + "_benchmark_noinconsistent.bed"


def data_file(name):
    """A file the suite carries (benchmarks/suite/data/)."""
    return os.path.join(SUITE_DATA, name)


def _inputs(ctx, *parts):
    return os.path.join(ctx.results_root, "inputs", "giab", *parts)


# ---- the reference ------------------------------------------------------------------------------

def grch38(ctx):
    """(steps, path) of the GRCh38 analysis set: the local copy, or NCBI's, downloaded once."""
    if os.path.exists(LOCAL_REFERENCE + ".fai"):
        return [], LOCAL_REFERENCE
    path = _inputs(ctx, "reference", REFERENCE_NAME)

    def action(d):
        gz = os.path.join(d, REFERENCE_NAME + ".gz")
        m = run_commands([("download",
                           f"curl -fsSL -o {q(gz)} {q(REFERENCE_URL)} "
                           f"&& test \"$(md5sum {q(gz)} | cut -d' ' -f1)\" = {REFERENCE_GZ_MD5} "
                           f"&& gunzip {q(gz)} && samtools faidx {q(path)} "
                           f"&& samtools dict {q(path)} -o {q(path[:-4] + '.dict')}")],
                         os.path.join(d, "logs"))
        return {"measurement": m}

    return [Step("giab/reference", "input", action, {"url": REFERENCE_URL, "md5": REFERENCE_GZ_MD5})], path


# ---- truth ----------------------------------------------------------------------------------------

def whole_truth(ctx, sample):
    """(steps, vcf, bed): GIAB v4.2.1 for one sample, whole genome."""
    local = ctx.data("benchmarks", "giab", "all_bench_regions")
    vcf = os.path.join(local, "vcfs", f"{sample}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz")
    bed = os.path.join(local, "bed", f"{sample}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
    if os.path.exists(vcf) and os.path.exists(bed):
        return [], vcf, bed
    vcf_url, bed_url = truth_urls(sample)
    d_final = _inputs(ctx, "truth", sample)
    vcf, bed = os.path.join(d_final, os.path.basename(vcf_url)), os.path.join(d_final, os.path.basename(bed_url))

    def action(d):
        m = run_commands([("download", f"curl -fsSL -o {q(vcf)} {q(vcf_url)} "
                                       f"&& curl -fsSL -o {q(vcf)}.tbi {q(vcf_url)}.tbi "
                                       f"&& curl -fsSL -o {q(bed)} {q(bed_url)}")],
                         os.path.join(d, "logs"))
        return {"measurement": m}

    return [Step(f"giab/truth/{sample}", "input", action, {"vcf": vcf_url, "bed": bed_url})], vcf, bed


# How far beyond each evaluation region the truth is kept. vcfeval matches a call against the
# truth by haplotype, and its evaluation regions (`-e`) already let a call that crosses a region's
# edge be matched against truth records across it, but only if those records are in the truth file.
# Cutting the truth exactly to the regions removed them: a call spanning the edge, or a deletion
# anchored on the base just before the region, was then counted false (or the truth's own record
# missed) although GIAB carries exactly that change. On the HG002 tandem-repeat benchmark this was
# 263 of 319 "false" indels of one pvc build at 30x, and 16 of its tracts scored wrong
# (doc/devel/reports/reviews/fix_a_tr_regression_2026-12-02.md, sections 2.3 and 3.1). The shape
# found there is a repeat that starts outside a region and ends inside it (an 18-base A run with 2
# of its bases inside, say); 100 bases takes in such a repeat and its truth record, while a call
# that reaches further than that outside a region can still lose its match.
# Keeping more truth outside the regions changes nothing that is counted by itself, since the
# evaluation regions still decide what is.
TRUTH_MARGIN = 100


def padded_regions(lines, margin):
    """BED lines widened by `margin` a side, starts clipped at 0, overlaps merged, sorted.

    Merged so that `bcftools view -R` sees each stretch once and writes each record once.
    """
    spans = {}
    for line in lines:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.split()
        spans.setdefault(f[0], []).append((max(0, int(f[1]) - margin), int(f[2]) + margin))
    out = []
    for chrom in sorted(spans):
        merged = []
        for start, end in sorted(spans[chrom]):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        out.extend(f"{chrom}\t{s}\t{e}\n" for s, e in merged)
    return out


def cut_truth(ctx, name, vcf, regions):
    """(step, path): a truth VCF cut to a benchmark's regions widened by `TRUTH_MARGIN`, indexed.

    The scoring is still restricted to `regions` themselves; see `TRUTH_MARGIN` for why the cut
    is wider. The step and its directory carry the margin, so a different margin makes a new cut
    rather than stopping on the old one.
    """
    path = _inputs(ctx, f"cut_margin{TRUTH_MARGIN}", name, "truth.vcf.gz")

    def action(d):
        padded = os.path.join(d, "regions_padded.bed")
        opener = gzip.open if regions.endswith(".gz") else open
        with opener(regions, "rt") as fh:
            lines = padded_regions(fh, TRUTH_MARGIN)
        with open(padded, "w") as fh:
            fh.writelines(lines)
        m = run_commands([("cut", f"bcftools view --no-version -R {q(padded)} {q(vcf)} "
                                  f"| bcftools sort -Oz -o {q(path)} && bcftools index -t {q(path)}")],
                         os.path.join(d, "logs"))
        return {"measurement": m}

    return Step(f"giab/cut_margin{TRUTH_MARGIN}/{name}", "input", action,
                lambda: {"vcf": file_identity(vcf), "regions": file_identity(regions),
                         "margin": TRUTH_MARGIN}), path


def tr_truth(ctx):
    """(steps, path): the HG002 tandem-repeat benchmark v1.0.1, whole: the data checkout's copy if
    it has one, else GIAB's, downloaded once. Never the checkout's copy cut to the 50,000 regions
    (`..._50000.vcf.gz`), which was cut exactly to them (`TRUTH_MARGIN`)."""
    local = ctx.data("benchmarks", "ssr_hg002", "truth", os.path.basename(TR_TRUTH_URL))
    if os.path.exists(local):
        return [], local
    path = _inputs(ctx, "truth", "tandem_repeats", os.path.basename(TR_TRUTH_URL))

    def action(d):
        m = run_commands([("download", f"curl -fsSL -o {q(path)} {q(TR_TRUTH_URL)} "
                                       f"&& curl -fsSL -o {q(path)}.tbi {q(TR_TRUTH_URL)}.tbi")],
                         os.path.join(d, "logs"))
        return {"measurement": m}

    return [Step("giab/truth/tandem_repeats", "input", action, {"url": TR_TRUTH_URL})], path


# ---- alignments ---------------------------------------------------------------------------------

def fetched(ctx, name, sample, regions, reference):
    """(step, path): a sample's 300× GIAB alignment over `regions`, with a read group, sorted.

    Read from GIAB's server, or, where the machine's profile names local copies of the same
    alignments (`--giab-alignments`, a path with `{sample}`; rick's are GIAB's novoalign 300× BAMs
    as CRAMs of chromosomes 1 to 22), from those: the same reads, at disk speed instead of hours of
    HTTP range requests.
    """
    path = _inputs(ctx, "alignments", name, sample, f"{sample}.300x.bam")
    rg = f"@RG\\tID:{sample}\\tSM:{sample}\\tLB:{sample}\\tPL:ILLUMINA"
    local = ctx.giab_alignments.format(sample=sample) if ctx.giab_alignments else None

    def action(d):
        source = f"-T {q(reference)} {q(local)}" if local else q(bam_url(sample))
        m = run_commands([("fetch",
                           f"samtools view -u -h -M -L {q(regions)} {source} "
                           f"| samtools addreplacerg -m overwrite_all -w -r {q(rg)} -O bam -u - "
                           f"| samtools sort -@ 4 -m 1G -T {q(os.path.join(d, 'sort'))} -o {q(path)} - "
                           f"&& samtools index {q(path)}")],
                         os.path.join(d, "logs"), cwd=d)
        return {"measurement": m}

    def fingerprint():
        source = {"local": file_identity(local)} if local else {"url": bam_url(sample)}
        return {**source, "regions": file_identity(regions)}

    return Step(f"giab/alignments/{name}/{sample}", "input", action, fingerprint), path


def downsampled(ctx, name, sample, source, reference, depth, fraction):
    """(step, path): `source` downsampled with `samtools view -s 42.<fraction>`."""
    path = _inputs(ctx, "alignments", name, sample, f"{sample}.{depth}.seed42.bam")

    def action(d):
        m = run_commands([("downsample",
                           f"samtools view -@ 4 -T {q(reference)} -b -s {42 + fraction:.12f} "
                           f"-o {q(path)} {q(source)} && samtools index {q(path)}")],
                         os.path.join(d, "logs"))
        return {"measurement": m}

    return Step(f"giab/alignments/{name}/{sample}/{depth}", "input", action,
                lambda: {"source": file_identity(source), "fraction": fraction}), path


def panel_fractions():
    """{(sample, depth): fraction} recorded when the laptop's panel files were made."""
    with open(data_file("giab_panel/fractions.tsv")) as fh:
        return {(r["sample"], r["depth"]): float(r["fraction"])
                for r in csv.DictReader(fh, delimiter="\t")}


def self_test():
    """The padding of `padded_regions`: widened, clipped at 0, overlaps and abutments merged."""
    got = padded_regions(["chr2\t500\t600\n", "chr1\t50\t60\n", "chr1\t300\t400\n",
                          "# comment\n", "chr1\t150\t200\n", "\n", "chr1\t1000\t1001\n"], 100)
    want = ["chr1\t0\t500\n", "chr1\t900\t1101\n", "chr2\t400\t700\n"]
    assert got == want, got
    # Abutting after padding (end 200 + 100 == start 400 - 100) merges too.
    assert padded_regions(["c\t100\t200\n", "c\t400\t500\n"], 100) == ["c\t0\t600\n"]
    assert padded_regions(["c\t100\t200\n", "c\t401\t500\n"], 100) == ["c\t0\t300\n",
                                                                           "c\t301\t600\n"]
    assert padded_regions(["c\t10\t20\n"], 0) == ["c\t10\t20\n"]
    print("giab_sources self-test: ok")


if __name__ == "__main__":
    import sys
    if "--self-test" in sys.argv:
        self_test()
