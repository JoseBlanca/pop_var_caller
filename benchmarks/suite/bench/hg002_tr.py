"""HG002 tandem-repeat benchmark: STR genotypes against HipSTR, GATK, DeepVariant and freebayes
(plan §4.4).

GIAB's HG002 tandem-repeat benchmark v1.0.1, 50,000 regions, at seven depths. Each caller's STR
genotypes are judged by `benchmarks/lib/tract_qual_experiment.py`, which rebuilds both copies of the
DNA over each repeat tract from the caller's records and from the truth's, and compares them; and
the small variants in the same regions by vcfeval.

**The repeat tracts are fixed at the first run.** The scorer needs a list of tracts, and HipSTR a
list of loci with their motif. Both come from pvc's typing of the regions (`pvc dev type-regions`),
made once into `inputs/` so that every pvc commit and every competitor is scored over the same
tracts. A later change to pvc's typing does not move the tract list; delete
`inputs/hg002_tr/tracts` to remake it, which also means rerunning HipSTR. `TRACTS_VERSION` and
`HIPSTR_REGIONS_VERSION` are in the step's fingerprint, so a fix to how either list is written
stops the run at the stale list rather than scoring on it.

**The tracts are compared with the scorer's `covering` readout** (`TRACT_READOUT`): the DNA
compared is the tract, widened to take in whole any change of length that alters it from its
flank. Read over the tract alone, a record written over the repeat and its flank that adds bases
and changes a flank base had its added bases dropped, and a call identical to the truth was scored
wrong (doc/devel/reports/reviews/fix_a_tr_regression_2026-12-02.md, section 1).

**The truth is GIAB's whole file cut to the regions widened by 100 bases**
(`giab_sources.TRUTH_MARGIN`); both scorers still count only the regions themselves.

**Two GIAB truth records are flagged, not trusted** (`data/hg002_tr/truth_errors.tsv`). The scorer
scores the tracts they sit at in a class of their own, `flagged_truth_error`, so they are neither
counted against a caller nor dropped unseen.
"""

import os
import shlex

from lib import arms, giab_sources, hostjobs, inputs, vcfeval
from lib.measure import check_alignments, run_commands, warm
from lib.results import row, time_rows
from lib.steps import Step, file_identity

TITLE = "HG002 tandem repeats — STR genotypes, one human sample"
DESCRIPTION = """
Human (GRCh38). GIAB HG002 tandem-repeat benchmark v1.0.1: 50,000 regions (6.09 Mb), 36,497 truth
records inside them, called alone at 5× to 50× (downsampled from the 288× source, seed 42) and at
the full depth ("300x"). STR rows: per repeat tract, split into homopolymers and repeats of period
2 or more, how many tracts the truth calls variant, how many the caller also calls, and how often
the caller's genotype is right — compared as the two rebuilt DNA sequences, and as their repeat
lengths, over the tract widened to take in whole any change of length that alters it from its
flank. Small-variant rows: RTG vcfeval inside the regions. The truth is kept 100 bases beyond each
region, so that a call crossing a region's edge can be matched; only the regions are scored.
HipSTR runs as it was run on this benchmark before (`--use-unpaired --min-reads 5`) over pvc's
typed repeat loci; GATK HaplotypeCaller with 6 pair-HMM threads; freebayes in blocks of regions,
its calls kept at QUAL 20 or more.
pvc runs with --call-satellites (off by default), so repeats too long for its repeat model are
called with the SNP/indel model instead of left uncalled.
"""

DEPTHS = ["5x", "10x", "15x", "20x", "30x", "50x", "300x"]
ARMS = ["pvc_defaults", "pvc_fitted", "gatk", "hipstr", "deepvariant", "freebayes"]
GENOTYPE_METRICS = ["tracts_truth_calls", "tracts_both_call", "genotype_right", "no_call",
                    "genotype_accuracy", "right_as_lengths", "length_accuracy",
                    "called_hom_truth_het", "called_het_truth_hom", "wrong_some_other_way",
                    "right_in_neighbourhood", "neighbourhood_accuracy"]
HIPSTR_ARGS = "--use-unpaired --min-reads 5"
# Raised whenever the tract list's content changes for the same typing. 2: the start is the typed
# row's own 0-based start; version 1 subtracted one more, so every tract began on its left flank's
# last base and a SNP there was charged to the tract (2026-11-30).
TRACTS_VERSION = 2
# Raised whenever HipSTR's region file changes for the same typing. 2: the start column is 1-based,
# as HipSTR reads it; version 1 wrote the 0-based BED start, so every HipSTR region began on its
# left flank's last base and HipSTR's REF allele carried that base (2026-11-30).
HIPSTR_REGIONS_VERSION = 2
# What DNA the tract scorer compares (tract_qual_experiment.py --tract-readout). "covering": the
# tract widened over every change of length that alters it from its flank, and equal-length changes
# split into single-base substitutions. The scorer's other readout, "tract" (the tract's own bases
# only, every run before 2026-12-02), scores a call that writes a flank change together with a
# length change as wrong even when it is the truth's (fix_a_tr_regression_2026-12-02.md, section
# 1.1); it stays in the scorer to reproduce earlier figures, not for the suite.
TRACT_READOUT = "covering"
TRUTH_ERRORS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data",
                            "hg002_tr", "truth_errors.tsv")
HIPSTR_QUAL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lib",
                           "hipstr_qual.py")
q = shlex.quote


def steps(ctx):
    data = ctx.data("benchmarks", "ssr_hg002")
    tier = os.path.join(data, "regions", "HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000.bed")
    if not os.path.exists(tier):
        tier = giab_sources.data_file("hg002_tr/HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000.bed.gz")
    depths = ["10x"] if ctx.slice else DEPTHS
    ref_steps, GRCH38 = giab_sources.grch38(ctx)
    out = list(ref_steps)
    more, catalog, scoring = arms.reference_steps(ctx, "GRCh38", GRCH38)
    out.extend(more)

    # The tier BED is unsorted; sort it, then take the slice's first 200 regions.
    inputs_dir = os.path.join(ctx.results_root, "inputs", "hg002_tr")
    regions = os.path.join(inputs_dir, "regions", "regions.bed")
    whole_tier = os.path.join(inputs_dir, "regions", "tier_sorted.bed")

    def make_regions(step_dir):
        keep = "| awk 'NR<=200' " if ctx.slice else ""
        cat = "gzip -dc" if tier.endswith(".gz") else "cat"
        run_commands([("sort", f"{cat} {q(tier)} | sort -k1,1V -k2,2n | cut -f1-3 > {q(whole_tier)} "
                               f"&& cat {q(whole_tier)} {keep}> {q(regions)}")],
                     os.path.join(step_dir, "logs"))
        return {}

    out.append(Step("hg002_tr/regions", "input", make_regions,
                    {"bed": file_identity(tier), "slice_regions": 200 if ctx.slice else "all"}))

    tracts_dir = os.path.join(inputs_dir, "tracts")
    tracts = os.path.join(tracts_dir, "tracts.bed")
    hipstr_regions = os.path.join(tracts_dir, "hipstr_regions.bed")

    def make_tracts(step_dir):
        # `pvc dev type-regions` reads the catalogue from beside the reference, which is read-only
        # here, so it gets a reference made of links with the catalogue beside them.
        view = os.path.join(step_dir, "reference")
        os.makedirs(view)
        ref = os.path.join(view, "GRCh38.fna")
        os.symlink(GRCH38, ref)
        os.symlink(GRCH38 + ".fai", ref + ".fai")
        os.symlink(catalog, ref + ".repeats.parquet")
        typed = os.path.join(step_dir, "typed_regions.tsv")
        m = run_commands([("type_regions",
                           f"{q(ctx.pvc_bin)} dev type-regions --reference {q(ref)} "
                           f"--regions {q(regions)} --output {q(typed)}")],
                         os.path.join(step_dir, "logs"))
        n = 0
        with open(typed) as fh, open(tracts, "w") as tr, open(hipstr_regions, "w") as hs:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 7 or f[3] != "ssr_locus":
                    continue
                # `pvc dev type-regions` writes BED: 0-based start, half-open
                # (src/cli/typed_regions.rs, `hull_to_bed`). The tract list is BED too, so the
                # start passes through unchanged.
                chrom, start, end, motif, period, copies = f[0], int(f[1]), int(f[2]), f[4], f[5], f[6]
                tr.write(f"{chrom}\t{start}\t{end}\t{period}\n")
                # HipSTR's region file is not BED although its README calls it one: START is
                # 1-based and inclusive, STOP inclusive. HipSTR v0.6.2 (aed5265, the build in the
                # dev image) rejects START < 1 and stores `start-1` (github.com/HipSTR-Tool/HipSTR,
                # src/region.cpp, readRegions), and its VCF reports START=<column 2>. So the BED
                # start gets one added and the end passes through. stutter_sim.py converts the
                # same way.
                hs.write(f"{chrom}\t{start + 1}\t{end}\t{period}\t{copies}\t"
                         f"{chrom}_{start + 1}_{motif}\n")
                n += 1
        return {"measurement": m, "meta": {"tracts": n, "pvc": ctx.commit}}

    out.append(Step("hg002_tr/tracts", "input", make_tracts,
                    lambda: {"regions": file_identity(regions), "tracts_version": TRACTS_VERSION,
                             "hipstr_regions_version": HIPSTR_REGIONS_VERSION}))

    # Alignments and truth: the data checkout's where it has them, else fetched from GIAB and the
    # ladder remade as benchmarks/ssr_hg002/src/subsample_coverages.sh made it: the source's mean
    # depth over the tier measured, each fraction depth / mean to six decimals, seed 42.
    local_bam = lambda depth: os.path.join(data, "bam", depth, f"HG002_TR_v1.0.1_Tier_{depth}.bam")
    bams = {}
    if os.path.exists(local_bam(depths[0])):
        bams = {depth: local_bam(depth) for depth in depths}
    else:
        # A slice reads only its own 200 regions: the whole tier is 50,000.
        fetch_bed = regions if ctx.slice else whole_tier
        step, full = giab_sources.fetched(ctx, "hg002_tr", "HG002", fetch_bed, GRCH38)
        out.append(step)
        mean_file = os.path.join(inputs_dir, "mean_depth", "mean_depth.txt")

        def measure(d):
            run_commands([("depth", f"samtools depth -a -b {q(fetch_bed)} {q(full)} "
                                    "| awk '{t+=$3; n++} END {printf \"%.6f\", t/n}' "
                                    f"> {q(mean_file)}")], os.path.join(d, "logs"))
            return {}

        out.append(Step("hg002_tr/mean_depth", "input", measure,
                        lambda: {"alignment": file_identity(full)}))
        for depth in depths:
            if depth == "300x":
                bams[depth] = full
                continue

            def ladder(d, depth=depth):
                with open(mean_file) as fh:
                    mean = float(fh.read())
                fraction = round(min(0.999999, float(depth.rstrip("x")) / mean), 6)
                return giab_sources.downsampled(ctx, "hg002_tr", "HG002", full, GRCH38, depth,
                                                fraction)[0].action(d)

            path = os.path.join(ctx.results_root, "inputs", "giab", "alignments", "hg002_tr",
                                "HG002", f"HG002.{depth}.seed42.bam")
            out.append(Step(f"giab/alignments/hg002_tr/HG002/{depth}", "input", ladder,
                            lambda: {"source": file_identity(full),
                                     "mean_depth": file_identity(mean_file)}))
            bams[depth] = path
    # GIAB's whole file cut by the suite, with its margin; never the data checkout's copy cut
    # exactly to the 50,000 regions (giab_sources.TRUTH_MARGIN).
    more, whole = giab_sources.tr_truth(ctx)
    out.extend(more)
    step, truth = giab_sources.cut_truth(ctx, "hg002_tr", whole, whole_tier)
    out.append(step)

    for depth in depths:
        bam = bams[depth]
        base = dict(benchmark="hg002_tr", dataset="GIAB HG002 tandem-repeat benchmark v1.0.1",
                    samples=1, depth=depth, region_bp=arms.BedLength(regions))
        for arm in ARMS:
            if arm == "hipstr":
                step, callset = _hipstr_step(ctx, depth, bam, hipstr_regions, base)
            else:
                step, callset = arms.arm_steps(ctx, arm, f"hg002_tr/{depth}", GRCH38,
                                               catalog, {"HG002": bam}, regions, base,
                                               call_satellites=arms.GIAB_CALL_SATELLITES)
            out.append(step)
            out.append(_str_score_step(ctx, callset, base, truth, regions, tracts, depth))
            out.append(arms.score_step(ctx, callset, base, truth, regions, scoring,
                                       call_sample="HG002", truth_sample="HG002"))
    return out


def _hipstr_step(ctx, depth, bam, hipstr_regions, base):
    name = f"hg002_tr/{depth}/hipstr"
    step_dir = os.path.join(ctx.results_root, "competitors", name)
    calls = os.path.join(step_dir, "calls.vcf.gz")
    row_base = dict(base, caller="HipSTR", caller_version=ctx.version("hipstr"))

    def action(d):
        check_alignments([bam, giab_sources.grch38(ctx)[1]])
        warm([bam, giab_sources.grch38(ctx)[1]])
        raw = os.path.join(d, "hipstr.vcf.gz")
        cmd = (f"HipSTR --bams {q(bam)} --bam-samps HG002 --bam-libs HG002 "
               f"--fasta {q(giab_sources.grch38(ctx)[1])} --regions {q(hipstr_regions)} --str-vcf {q(raw)} "
               f"--log {q(os.path.join(d, 'hipstr.log'))} {HIPSTR_ARGS}")
        m = run_commands([("hipstr", cmd)], os.path.join(d, "logs"))
        # HipSTR leaves QUAL empty; both scorers need it (lib/hipstr_qual.py). Not timed.
        plain = os.path.join(d, "calls.vcf")
        run_commands([("qual", f"python3 {q(HIPSTR_QUAL)} {q(raw)} {q(plain)} && "
                               f"bgzip -f {q(plain)} && tabix -p vcf {q(calls)}")],
                     os.path.join(d, "logs"))
        return {"measurement": m, "rows": time_rows(row_base, m, "HipSTR")}

    fingerprint = lambda: {"tool": ctx.version("hipstr"), "bam": file_identity(bam),
                           "regions": file_identity(hipstr_regions),
                           "regions_version": HIPSTR_REGIONS_VERSION, "args": HIPSTR_ARGS,
                           "qual": file_identity(HIPSTR_QUAL)}
    step = Step(name, "competitor", action, fingerprint, attrs={"caller": "hipstr", "depth": depth})
    return step, arms.CallSet("hipstr", name, calls)


def _str_score_step(ctx, callset, base, truth, regions, tracts, depth):
    """tract_qual_experiment.py's genotype comparison, one row per period class and metric."""
    scorer = os.path.join(ctx.project_dir, "benchmarks", "lib", "tract_qual_experiment.py")
    row_base = dict(base, caller=arms.ARM_LABELS[callset.arm],
                    caller_version=ctx.version(arms.ARM_TOOL[callset.arm]))
    kind = arms.ARM_KIND[callset.arm]

    min_qual = arms.MIN_QUAL.get(callset.arm)

    def action(d):
        hostjobs.skip_with(ctx, callset)
        genotype = os.path.join(d, "genotype.tsv")
        query = callset.path
        if min_qual is not None:
            # The scorer gates on no QUAL; freebayes's calls are kept at QUAL 20 or more, as in the
            # small-variant scoring (arms.MIN_QUAL).
            query = os.path.join(d, "calls.min_qual.vcf.gz")
            run_commands([("min_qual", f"bcftools view --no-version -i 'QUAL>={min_qual}' "
                                       f"{q(callset.path)} -Oz -o {q(query)} && "
                                       f"bcftools index -t {q(query)}")],
                         os.path.join(d, "logs"))
        cmd = (f"python3 {q(scorer)} --reference {q(giab_sources.grch38(ctx)[1])} --truth {q(truth)} "
               f"--query {q(query)} --confident-bed {q(regions)} --tract-bed {q(tracts)} "
               f"--arm {callset.arm} --ground hg002_tr --depth {depth} --sample HG002 "
               f"--calibration-out {q(os.path.join(d, 'calibration.tsv'))} "
               f"--sweep-out {q(os.path.join(d, 'sweep.tsv'))} "
               f"--genotype-out {q(genotype)} --genotype-sample HG002 "
               f"--truth-errors {q(TRUTH_ERRORS)} --tract-readout {TRACT_READOUT}")
        run_commands([("tract_score", cmd)], os.path.join(d, "logs"))
        rows = []
        with open(genotype) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                rec = dict(zip(header, line.rstrip("\n").split("\t")))
                cls = rec["period_class"]
                for metric in GENOTYPE_METRICS:
                    value = rec.get(metric, "")
                    if value in (".", ""):
                        continue
                    rows.append(row(row_base, variant_class=f"STR {cls}", stage="tract genotype",
                                    metric=metric, value=value))
        return {"rows": rows}

    return Step(f"{callset.step_name}/score_tracts", "score", action,
                lambda: {"calls": file_identity(callset.path), "truth": file_identity(truth),
                         "tracts": file_identity(tracts), "scorer": file_identity(scorer),
                         "truth_errors": file_identity(TRUTH_ERRORS), "readout": TRACT_READOUT,
                         **({"min_qual": min_qual} if min_qual is not None else {})},
                attrs={"caller": arms.ARM_CALLER[callset.arm], "depth": depth,
                       "home": "pvc" if kind == "pvc" else "competitor"})
