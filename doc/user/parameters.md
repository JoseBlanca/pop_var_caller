# Estimated parameters

The caller uses some priors: how often the sequencer is wrong, how diverse the population is, how
inbred each sample is, how often a repeat stutters. pvc estimates them from your reads with
`estimate-parameters` and writes them to a TOML parameters file.

## What is estimated

The table lists the numbers calling uses. The fit estimates a few more that calling does not
use, and some numbers are fixed rather than estimated; [Methods § 6](methods.md#6-parameters-estimated-from-the-data)
lists both.

| Quantity | For each | What it changes |
|---|---|---|
| Base-quality calibration: a correction to the error rates the sequencer reports | read group | how much a base that disagrees with the genotype counts against it |
| Contamination: the share of reads that came from another individual, estimated only for the samples listed with `--sequencing-batches` | read group (one not estimated is treated as uncontaminated) | a few reads of another allele are less likely to be called a heterozygote |
| Inbreeding coefficient F | sample | how likely a homozygote is compared with a heterozygote |
| Population diversity | run | how likely a site is to be variable before the reads are seen |
| Stutter rates | class of repeat (unit length × number of copies) | how many reads a unit short or long a genotype is expected to produce |
| Spread of allele lengths between repeats | class of repeat | how likely a repeat is to carry an allele of a new length |
| Substitution rate inside repeats | class of repeat (the same value is written for every read group) | how much a base difference inside a repeat counts |

**Inbreeding, and how much allele lengths spread between repeats, need a cohort.** One genome
alone cannot show whether it carries too few heterozygotes, so with one sample F is set to 0 and
marked `defaulted` in the file. If you prefer another value, state it with
`estimate-parameters --inbreeding F`.

**The F of the file is one value for the whole genome of a sample.**
`estimate-parameters` also looks for the stretches of each sample's genome that are inbred, the
inbreeding segments, and inside and outside them `call-from-psps` uses its own values instead of
this one ([Methods § 7](methods.md#inbreeding-segments)). It stores the segments in a file beside
the parameters file, named after it with `.autozygosity_segments.tsv` added, and writes what it
estimated for each sample into the parameters file, as the `[autozygosity]` section. For this it
reads the records of the psps once, after estimating the other parameters, and in the same pass
it estimates the rows of the `[misplacement]` section of the samples with fewer than 15 reads a
position. `call-from-psps` does not change the parameters file.

With one sample, pvc estimates which lengths each class of repeat carries, but not how much that
varies from one repeat to the next. That variation is written as the *between-repeat share*, a
number between 0 and 1 that grows as the lengths vary more; with one sample it is held at 1/2,
marked `defaulted`. A class with no estimate at all gets the median of the run's other classes,
or, when the run estimated none (as with one sample), an even spread at 1/11, as with
`--defaults`.

## The built-in values (`--defaults`)

| Quantity | Built-in value |
|---|---|
| base-quality calibration | every base's reported error probability is doubled (about 3 Phred lower), on the assumption that the sequencer's qualities are optimistic. The factor of 2 was chosen on three human Illumina genomes; a fitted file measures it for your own libraries |
| contamination | none |
| inbreeding F | 0, for every sample: outbred, Hardy–Weinberg proportions |
| stutter | HipSTR's built-in values: 1 read in 20 a unit short and 1 in 20 a unit long, and 1 in 100 a part of a unit short and 1 in 100 long, for every repeat |
| spread of allele lengths between repeats | a between-repeat share of 1/11 |
| substitution rate inside repeats | 1 base in 1,000 |
| weight given to a read that fits no allele at a repeat | 0.07, a fixed value that no fit estimates |

## Reading the file

Five kinds of number carry a `warrant` that says where the value came from: the base-quality
calibration, the inbreeding coefficient, the spread of allele lengths between repeats, the
substitution rate inside repeats, and the weight of a read that fits no allele at a repeat.

| `warrant` | Meaning |
|---|---|
| `fitted_here` | estimated from this cohort's reads |
| `supplied` | given by you, for example with `--inbreeding` |
| `defaulted` | a built-in value, because nothing could be estimated; a read group with no usable data gets an error rate of 1 in 1,000 |

Contamination appears only when `--sequencing-batches` was given, and is estimated only for the
samples it lists. A read group with no measurement is treated as uncontaminated. The
`[sequencing_batches]` table records the batches, numbered in the order the file first names them;
samples the file did not list share one more batch.

A number the fit measured also carries a `standard_error` where one could be computed: how far
the number would typically move if the same kind of data were drawn again. No `standard_error`
does not mean an error of zero: nothing determined the number, or no error is computed for it. If
you edit a number, delete its `standard_error` too. The comments the file carries explain each
section.

## Changing a value

Edit the file and pass it to the calling step with `--parameters`. If the file has inbreeding
segments beside it, `call-from-psps` then refuses it, because the segments were estimated with
the values the file had before the edit: add `--no-inbreeding-segments`, and every sample is
called with its genome-wide F. To change one built-in value in
direct mode, run once without `--parameters`. The log of that run contains the values it used,
between the lines `# ---- parameters file begins ----` and `# ---- parameters file ends ----`.
That block is itself a valid parameters file: copy it out, edit it and pass it back with
`--parameters`.

## What a parameters file is bound to

A parameters file was estimated on particular data, and a calling run checks that it is being
used on the same data:

| If the calling run differs in… | the run… |
|---|---|
| the reference | refuses |
| the set of samples (order does not matter) | refuses |
| the read groups, or a read group's library name | refuses |
| `--ploidy` | refuses; leave `--ploidy` out and the file's ploidy is used |
| what counts as a repeat | warns and continues |

To call a different set of samples, estimate the parameters again on that set.

## Contamination on its own

`pvc dev estimate-contamination` runs the same contamination estimate without the rest of the
fit, straight from alignments, and writes the result as JSON. It exists to compare pvc's estimate
with other tools such as verifyBamID. See [Estimating contamination](../help/estimate_contamination.md).
