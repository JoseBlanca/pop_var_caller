# Recipes

Calling recipes for some common cases.

Every recipe assumes that the repeat catalogue has been built once for the reference
(`pvc repeat-catalog --reference genome.fa`; see
[Preparing the inputs](inputs.md#the-repeat-catalogue)).

## A cohort

First, create the psp files. This step is done once per sample, so you don't need to redo it
every time you use the same sample in a new calling run. For instance, to add a new sample to
a calling run, you only have to create one new psp, the one for that sample. This is similar to
the GATK gVCF workflow.

```
pvc generate-psps --reference genome.fa --alignment S1.bam --output-dir psps/
pvc generate-psps --reference genome.fa --alignment S2.bam --output-dir psps/
```

Estimate the parameters, such as the stutter and error rates and the inbreeding coefficient (F)
of each sample, using the evidence gathered from the whole genome.

You can set F instead of estimating it: for instance, to set F to 0 in every sample, use
`--inbreeding 0`.

```
pvc estimate-parameters --reference genome.fa --psp psps/ --output cohort.parameters.toml
```

Call the variants.

```
pvc call-from-psps --reference genome.fa --psp psps/ \
    --parameters cohort.parameters.toml --output calls.vcf.gz
```

Before it calls, this command looks for the inbreeding segments of each sample
([Methods § 7](methods.md#inbreeding-segments)). It stores them beside the parameters file and
adds an `[autozygosity]` section to the parameters file. To call with one F per sample instead,
add `--inbreeding-segments off`.

If the cohort has many samples, you might need to raise the open-file limit for the calling
step: `call-from-psps` keeps one file open per sample. pvc checks the limit before starting and
says which value to set.

## One sample in direct mode

Direct mode with the built-in values is faster than psp mode with estimated parameters: on
HG002 at 30×, it took 2 h 56 min and 1.3 GB, against 3 h 49 min for psp mode. The psp and
direct modes are explained in [Calling](calling.md), and the options in [Options](options.md).

```
pvc call-from-alignments --reference genome.fa --alignment sample.bam \
    --output calls.vcf.gz
```

Direct mode with one sample keeps about one core busy, whatever `--threads` says: 1.3 on HG002
at 30×. To finish sooner, call the chromosomes at the same time
([Splitting a run by region](calling.md#splitting-a-run-by-region)). For example, for
chromosome 1, make a BED file that covers it, from the reference's index, and call only that
region:

```
awk -v OFS='\t' '$1 == "chr1" { print $1, 0, $2 }' genome.fa.fai > chr1.bed
pvc call-from-alignments --reference genome.fa --alignment sample.bam \
    --regions chr1.bed --output chr1.vcf.gz --log chr1.log
```

Run one such command per chromosome, each with its own `--log`, and join the VCFs with
`bcftools concat` (see [A large cohort on a cluster](#a-large-cohort-on-a-cluster)).

What psp mode would add is three parameters measured on your own data: the base-quality
calibration of your libraries, the population diversity (here measured as how often the
sample's two chromosome copies differ), and the stutter rates of each kind of repeat. The
built-in calibration doubles every base's error probability, a factor chosen on three human
Illumina genomes, and the built-in stutter is the same for every repeat. If your libraries are
unlike those, or the STR calls matter to you, use the psp-mode commands of
the [cohort recipe](#a-cohort) with one sample. Either way the sample's inbreeding coefficient is taken
as 0 (see [Estimated parameters](parameters.md#what-is-estimated)), and with one sample there
is nothing to impute from.

## Imputation

Imputation fills missing genotypes, and corrects poorly supported ones, using the samples that
share stretches of chromosome. It is off by default. Turn it on in the calling step:

```
pvc call-from-psps --reference genome.fa --psp psps/ \
    --parameters cohort.parameters.toml --refine-genotypes --output calls.vcf.gz
```

Imputation requires diploid samples.

Imputation may use up to `--refine-window-bytes` of memory, 32 GB by default, at once; on
2,176 tomato samples at 48 threads the whole process peaked at about 1.3 times that.
On a smaller machine, lower it.

## A large cohort on a cluster

Each sample is processed on its own up to its psp file, the parameters and the inbreeding segments
are estimated once for the whole cohort, and each chromosome is then called on its own.

1. One job per sample, writing that sample's psp over the whole genome:

```
pvc generate-psps --reference genome.fa --alignment S1.cram --output-dir psps/
```

2. One job estimating the parameters, over every psp:

```
pvc estimate-parameters --reference genome.fa --psp psps/ \
    --output cohort.parameters.toml --threads 16
```

One estimate for the whole genome gives the rarer STR classes more data than one estimate per
chromosome would.

3. One BED per chromosome, from the reference's index. Small contigs can go together in one
BED.

```
mkdir -p beds
awk -v OFS='\t' '{ print $1, 0, $2 > ("beds/" $1 ".bed") }' genome.fa.fai
```

4. One job finding the inbreeding segments, over every psp and the whole genome. An inbreeding
segment is a stretch of a sample's genome in which its two chromosome copies are identical,
because both come from the same recent ancestor; inside one, pvc takes a heterozygote to be less
likely. This job writes no VCF: it stores the segments beside the parameters file, and writes
what it estimated into the parameters file.

```
pvc call-from-psps --reference genome.fa --psp psps/ --parameters cohort.parameters.toml \
    --inbreeding-segments estimate --threads 48
```

Like the parameters, the segments are estimated once, from the whole genome. Wait for this job to
finish before starting the calling jobs.

5. One calling job per chromosome, each reading the same psps and using those segments:

```
pvc call-from-psps --reference genome.fa --psp psps/ --parameters cohort.parameters.toml \
    --inbreeding-segments use --regions beds/chr01.bed \
    --output chr01.vcf.gz --log chr01.log --threads 48
```

Give each job its own `--log`, or its own output directory, so that no two jobs write to the
same log. A job reads only its own chromosome's part of each psp.

Do not leave `--inbreeding-segments use` out: without it each job would estimate the segments
again, from its own chromosome only, and pvc refuses two such jobs running at the same time. If
the psps or the parameters file change, repeat step 4: pvc refuses segments that were estimated
for other psps or other parameters.

6. Join the chromosomes, in the reference's order:

```
bcftools concat -O z -o calls.vcf.gz chr01.vcf.gz chr02.vcf.gz ...
bcftools index calls.vcf.gz
```

Every chromosome's VCF has the same sample columns, because a directory's psps are taken in name
order.

Splitting by chromosome can change a few calls, because the hidden-duplication filter and
imputation then see one chromosome at a time
([Splitting a run by region](calling.md#splitting-a-run-by-region)). A sex chromosome or an
organelle then gets a depth model of its own, and a short contig gives the filter few calls to
learn from.

## When something goes wrong

- **A run is slow.** Direct mode keeps one or a few cores busy, whatever `--threads` says: split
  the run by region ([Calling](calling.md#splitting-a-run-by-region)) or use psp mode, with one
  `generate-psps` per sample at the same time. psps on a spinning disk read faster with a larger
  `--psp-prefetch-bytes`.
- **A run runs out of memory.** During imputation, lower `--refine-window-bytes`; a run killed
  after calling can be finished with `pvc resume-calling`, which the warning names. During
  calling, above about 1,000 samples memory grows with the number of samples
  ([Calling § Large cohorts](calling.md#large-cohorts)).
- **The disk fills.** The hidden-duplication filter's scratch space takes several times the
  compressed VCF: move it with `--tmp-dir`, or turn the filter off with `--hidden-dup-fdr 0`.
- **A variant you expected is missing.** Where to look:
  - `--explain-loci regions.bed out.tsv`, on the calling command, writes, for each locus in the
    BED, the candidate alleles, the genotypes, the qualities and what happened to the record;
  - `pvc dev inspect-psp --psp sample.psp --regions regions.bed` shows whether the sample's reads
    reached the psp there;
  - `--min-site-quality 0` writes the weak sites, and `--hidden-dup-tag` keeps the calls the
    hidden-duplication filter removes, marked `hiddenDup`;
  - the variant may be where pvc does not call: inside a satellite (`--call-satellites`), a
    deletion longer than `--max-locus-span`, or a locus deeper than `--max-depth` (see
    [Limits](limits.md#what-pvc-does-not-call)), or in reads pvc ignores
    ([Read filters](inputs.md#read-filters)).
