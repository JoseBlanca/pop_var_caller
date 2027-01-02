# Plan: the artifact tests as odds

*Closed. Steps 1 to 3 were done, the design was not adopted, and the code and its switches were
removed on 2027-01-02; they are in commit 50d5d9f3.*

Implements [`site_quality_artifact_odds.md`](../spec/site_quality_artifact_odds.md), with the
recommendations of its §5 taken (owner, 2026-12-14: "write the plan with your recommendations and
build it"). Branch `read-stray`, on top of the read-stray model, because the problem it fixes
appears there.

**Staged so that the plumbing is built last.** The spec fits each artifact kind's prior rate over
the run, which means moving the correction into the hidden-duplication filter's passes. That
spill holds finished VCF text, and records below the minimum site quality are dropped before it
today, so the move is the largest part of the work. Whether the odds help at all can be measured
before it, with a fixed prior rate, and the fitted rates can be computed offline from a dump. So:

| step | builds | default output changes? |
|---|---|---|
| 1 | the Bayes factors and the combination, inline, behind a research switch, with a fixed prior rate | no |
| 2 | a dump of each record's uncorrected quality and Bayes factors; the rates fitted offline | no |
| 3 | the measurements of spec §6 that run on the laptop; report | no |
| 4 | the fit inside the hidden-duplication passes, the new INFO fields | only if the owner adopts |
| 5 | removing what spec §8 lists | only if the owner adopts |

**Pause after step 3** for the owner's ruling on adoption. Steps 4 and 5 change the default output
and the command line.

## Step 1: the odds, inline

`src/calling/quality/artifact_correction.rs`:

- `ArtifactKind` (allele balance, strand, read position, low base quality) and
  `ArtifactBayesFactors`: the natural log of each kind's Bayes factor, `None` where the kind has
  nothing to judge (no variant read; no carrier; the low-base-quality test off).
- `score_artifact_bayes_factors(counts, low_base_quality_on)`. Per kind, spec §2.1–2.2:
  - strand and read position: beta-binomial of the variant reads' share, real against Jeffreys'
    beta. The real beta is today's (reference reads plus a prior worth 10 reads, centred on ½ for
    strand and on the pooled share for read position), its total weight capped at
    `REFERENCE_READS_WEIGHT_CAP` = 1,000 reads;
  - low base quality: the same real beta from the reference reads' low-quality share; the
    artifact's share uniform above the real beta's mean;
  - allele balance: the real count beta-binomial at the expected share with total weight 1,000;
    the artifact's share uniform below it.
- `correct_site_quality_by_odds(baseline, counts, low_base_quality_on, prior_rate)`: spec §2's
  combination, in log space (a Bayes factor reaches e^150 at a pooled deep site).
- `correct_site_quality` takes this branch when `PVC_ARTIFACT_ODDS=on`. **Research switch, not
  an interface.** `ArtifactPenalties` then records, per test, the Phred of `1 − P(kind | shape)`
  (the larger of strand and read position in the shared field), so `--explain-loci` and the INFO
  fields show something readable. The prior rate is `DEFAULT_ARTIFACT_PRIOR_RATE` = 0.01 per kind,
  overridable for measurement by `PVC_ARTIFACT_PRIOR`.

**Deviations from the spec in this step, each measured or revisited in step 3:**

- the allele-balance expected share is today's (half a heterozygote's depth), not read-stray's
  (spec §2.1). At 10 % contamination a true heterozygote's own share is about 0.45, so the
  difference is small; step 3 says whether it matters;
- the allele-balance kind counts reads, not fragments (spec §5.5). The step's fragment rule fixed
  an exemption; the odds exempt nothing, so the difference is smaller here;
- `ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE` is not applied under the switch (spec §8 expects it to be
  unnecessary).

**Tests**: each Bayes factor against a value computed by hand from the beta and binomial formulas;
the sites of spec §2.3 (the lost heterozygote, HG004's one-sided site, the 2-of-11 heterozygote,
the pooled 53 % and 70 % sites) give the spec's numbers; at 2 variant reads every factor is within
a factor 3 of 1; the corrected quality never exceeds the baseline; with the switch off the output
is byte-identical (the cross-platform checksums do not move).

## Step 2: the dump and the offline fit

`PVC_ARTIFACT_DUMP=<path>` writes one line per record that reached the correction: contig,
position, uncorrected quality, and the four log Bayes factors. A Python script under `tmp/`
fits the four prior rates by the alternation of spec §3.4, weighting each record by its chance of
having a carrier, and reports them per run. Its result sets `DEFAULT_ARTIFACT_PRIOR_RATE` per
kind for step 3, and says how far the rates vary between runs, which decides how much step 4's
fit is worth.

## Step 3: measure

On the laptop, all from psps already made:

- HG002 30x, 50 random 1-Mb windows, with 0, 2, 5 and 10 % HG003 reads, read-stray on;
- HG002 30x, the 63 Mb rich in duplications, read-stray on and off.

Each with today's penalties (already scored), the odds, and no correction (already scored).
Reported as false / missed / wrong genotype for SNPs and indels, with what changed listed by
uncorrected quality and variant read count. The runs of spec §6 that need rick or new psps
(5x and 10x chromosome 20, 300x, tomato) follow once the owner has seen these; they need launches
on rick.

## Step 4: the fit in the hidden-duplication passes (after the owner's ruling)

- Pass one spills every record that reached the correction, with its uncorrected quality and its
  four log Bayes factors beside the line; the minimum-site-quality check moves to pass three.
- Pass two fits the four rates, pulled toward the defaults with a weight of 1,000 records.
- Pass three rewrites QUAL and the artifact INFO fields in the line, then applies the minimum
  site quality and the hidden-duplication verdict.
- The spill runs whenever the correction does, the hidden-duplication filter on or off.
- The header records the fitted rates, the defaults and the weight.
- The INFO fields `ABPEN`, `SPPEN`, `BQPEN` are replaced by one posterior per kind.

## Step 5: removals (after the owner's ruling)

Spec §8's constants and the research switches, once the measurements show the odds cover what
each was added for.
