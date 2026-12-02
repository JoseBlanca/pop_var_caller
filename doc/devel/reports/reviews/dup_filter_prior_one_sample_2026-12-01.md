# The duplication filter on one human sample: a stalled rate fit, and evidence too weak to tag

*2026-12-01, branch `cq-dup-prior` from main c45e3dc2. A measurement; nothing in `src/` changed.
Prompted by the read-linkage study
(`read_linkage_false_calls_2026-12-01.md` on branch `code-quality`), which found a cluster of false
heterozygous SNPs at chr7:97.92 Mb with likelihood ratios favouring a duplication but posteriors
near zero. The filter is `doc/devel/ng/spec/hidden_paralog_filter.md`; scripts and run commands
are in `dup_filter_prior_one_sample_2026-12-01/` beside this file.*

## 1. Verdict

**The question was whether the duplication rate fitted from one sample is so low that evidence
cannot move the posterior. Two separate things are true, and only the second decides what gets
tagged.**

1. **The posterior is wrong, through a fitting defect, not a low rate.** The filter fits one rate
   for every 10,000-base bin from the records within 25,000 bases. That fit is an iteration that
   stops when the rate moves by less than 1 in 10 million (`LOCAL_PRIOR_TOLERANCE = 1e-7`,
   `src/paralog/windowed_prior.rs`). It starts from the rate it is pulled toward. On HG002 over
   the 1,000 confident intervals that starting rate is 1 in a billion, the floor, so the first
   step moves the rate by less than 1e-7 even where the window's own records say otherwise, and
   the iteration stops where it started. At the chr7 cluster at 30x the bin's rate came out at
   9.8 in a billion; the same objective, solved to the end, gives 0.141 (§3). The cluster's
   strongest record then has a posterior of 0.958 instead of 0.000001.
2. **No rate a sensible filter could use would tag the cluster at the default target.** The cut
   flags records only while the mean chance that the flagged ones are real variants stays at or
   below 1 in 100, so the first record flagged needs a posterior of 0.99 by itself. The strongest
   ratio at any of the three depths is +4.95, and reaching 0.99 from it needs a duplication rate
   of 0.41: four records in ten duplication artefacts. At rates of 1e-4, 1e-3, 1e-2 and 0.1, and
   with the stalled fit repaired, **the filter tags no record at 5x, 10x or 30x** (§4).

**The run-wide rate of zero is right for these data, not a defect.** The run-wide rate π is the
maximum-likelihood mixture weight of duplications among all scored records. That maximum lies
at zero exactly when the records' likelihood ratios, exponentiated and averaged, come to less than
1. Over HG002's 1,000 intervals that average is 0.16, 0.08 and 0.06 at 5x, 10x and 30x. The
records argue for a real variant far more often and more strongly than against one, so the data
support no duplication rate above zero. The same sample over GIAB's tandem-repeat regions, which
include harder ground, fits 0.0031 (§2).

**Recommendation.** Repair the bin-rate fit (stop on a change relative to the rate, or solve the
one-dimensional maximum directly), so that `PARALOG_POST` means what its header says. It moves no
tagged record on any of the eight inputs measured here, and no posterior by more than 0.01 on any
input whose fitted rate is above zero. Do **not** add a floor under the rate or swap the fit for a
fixed prior. On HG002 a floor tags nothing. On the inputs where the filter works it moves
hundreds of calls: one tomato accession over 8 Mb goes from 1,011 tagged records to 373 at a fixed
1e-4 and 787 at 0.1. The cluster is lost for want of evidence, not of prior. At 30x, 3 false
variants and 6 true calls have a ratio of +2 or more (§4.2), so on this ground the score cannot
separate the two kinds well enough for any rate to help.

## 2. What the fit sees, input by input

**How the posterior is formed** (spec §3.3). Each scored record carries a log likelihood ratio,
`PARALOG_LR`: positive favours a collapsed duplication, negative a real variant. Pass two fits:

- **π, the run-wide rate**: the share of duplications that best explains all the ratios together,
  by an iteration over a histogram of them (`ParalogPrior::estimate`, `src/paralog/prior.rs`).
- **A rate per bin**: the same fit over the records within 25,000 bases of the bin, pulled toward an
  anchor as if 10 extra records sat in the window at the anchor's rate. It is done twice: once with
  π as the anchor, then with the median bin rate from that first round as the anchor
  (`pull_to` in the header).
- **The posterior**, `PARALOG_POST = σ(LR + logit(bin rate))`, where σ is the logistic function.

A Python copy of the three steps (`prior_model.py`) reproduces every written `PARALOG_POST` to its
six printed decimals on all three HG002 depths and on the 317 kb HG002 input. On the tomato inputs
it reproduces 97% to 100%; the rest differ by at most 0.000016, from the ratio being printed to
four decimals, and none is on the other side of the cut.

**The fitted rates.** One row per input; "records" are the records the filter scored. The mean of
e^LR is the test above: below 1, the best run-wide rate is zero.

| input | samples, depth | records | mean of e^LR | π written | `pull_to` | tagged |
|---|---|---|---|---|---|---|
| HG002, 1,000 confident intervals (5.08 Mb) | 1, 5x | 5,980 | 0.16 | 0.000000 | 0.000000 | 0 |
| same | 1, 10x | 7,480 | 0.08 | 0.000000 | 0.000000 | 0 |
| same | 1, 30x | 7,883 | 0.06 | 0.000000 | 0.000000 | 0 |
| HG002, tandem-repeat benchmark (50,000 regions, 6.09 Mb) | 1, 30x | 19,117 | 5 × 10¹¹ | 0.003053 | 0.002775 | 71 |
| HG002, the gate's 50 benchmark regions (317 kb) | 1, about 290x | 454 | 7.6 × 10⁴ | 0.002217 | 0.001385 | 1 |
| tomato SRR7279481, 80 regions (8 Mb) | 1, native depth | 19,074 | 7 × 10¹⁹ | 0.052217 | 0.015929 | 1,011 |
| tomato3x, the gate's (400 kb) | 1, about 3x | 246 | 0.14 | 0.000000 | 0.000000 | 0 |
| tomato16, one region (100 kb) | 16 | 1,797 | 3.45 | 0.001158 | 0.000034 | 0 |
| tomato63, two regions (200 kb) | 63, about 11x | 5,351 | 2 × 10²⁹ | 0.018691 | 0.015483 | 93 |

The written zeros are 4 × 10⁻¹¹ to 7 × 10⁻¹¹: the run-wide iteration decays toward zero and
stops once a step moves less than 1e-9. The bin fit clamps these to its floor, 1e-9.

**What this says about one sample over 5 Mb.** Having one sample is not what drives the rate to
zero. The same sample at the same depth over the tandem-repeat regions fits 0.003, and one
tomato accession fits 0.052. What drives it is the ground. The 1,000 intervals are GIAB-confident,
which largely excludes segmental duplications, so the largest ratio at any depth is +4.95 and the
average of e^LR falls far below 1. The earlier GIAB panel runs saw the same: the run-wide rate was
zero in 20 of 24 one-sample runs over 100 benchmark regions (`ng_dup_filter_misses_2026-11-01.md`
§7). A whole chromosome is the opposite case: HG002 chromosome 20 alone at 30x fits 0.145, because
one record in seven lies on duplicated ground (same report, §3.2).

**The tomato3x row is from the gate's recorded baseline** (`scripts/code_quality_oracle.sh`, run
on defa9247, the same code as c45e3dc2), where nothing was flagged, so the file holds every
scored record. Every other row is a fresh run with `--hidden-dup-tag`, so that flagged records stay
in the file.

## 3. The chr7 cluster at 30x, and why the bin fit stopped

**The cluster reproduces.** At 30x the four false heterozygotes the read-linkage study listed have
ratios +4.95 (97,924,715), +2.55 (97,925,128), +2.99 (97,925,159) and +0.83 (97,925,178), and
written posteriors of 0.000001 or 0.000000. Five true calls share the window, with
ratios of −25 to −29; they lie 0.3 to 6.6 kb from the cluster.

**The bin rate, step by step** (`chr7_window.py`). The anchor is the floor, 1e-9. The window holds
9 records, and the sum of e^LR over them is 175.5, against 9 records plus the 10-record pull, 19.
Because 175.5 is well above 19, the best rate for this window is not near zero. But each round of
the iteration multiplies a small rate by only about 175.5 / 19 ≈ 9:

| round | rate before | rate after | moved | the code's decision |
|---|---|---|---|---|
| 1 | 1.0 × 10⁻⁹ | 9.8 × 10⁻⁹ | 8.8 × 10⁻⁹ | stop: below 1e-7 |
| 2 (were it run) | 9.8 × 10⁻⁹ | 9.1 × 10⁻⁸ | 8.1 × 10⁻⁸ | would stop |
| 3 (were it run) | 9.1 × 10⁻⁸ | 8.4 × 10⁻⁷ | 7.5 × 10⁻⁷ | continues |

So the code keeps 9.8 × 10⁻⁹. Run with a stop relative to the rate, the same iteration reaches
0.1406 in 31 rounds, which is the exact maximiser of the same objective. That objective is concave
in the rate, so it has one maximum. At 0.1406 the cluster's posteriors are 0.958, 0.676, 0.764 and
0.272.

**Where else it bites.** Comparing pvc's rule with the same rule using exactly solved bin rates
(`stall_count.py`):

| input | bins | bins whose exact rate exceeds 1e-3 | records whose posterior moves by more than 0.01 | highest posterior, as run / exact |
|---|---|---|---|---|
| HG002 1,000 intervals, 5x | 1,056 | 12 | 19 | 1.5 × 10⁻⁷ / 0.674 |
| same, 10x | 1,115 | 7 | 17 | 9.2 × 10⁻⁸ / 0.681 |
| same, 30x | 1,127 | 5 | 10 | 1.4 × 10⁻⁶ / 0.958 |
| HG002 tandem repeats, 30x | 11,849 | 11,818 | 0 | 1 / 1 |
| HG002 317 kb, about 290x | 73 | 22 | 0 | 1 / 1 |
| tomato SRR7279481, 8 Mb | 762 | 642 | 0 | 1 / 1 |
| tomato16 | 11 | 5 | 0 | 0.887 / 0.887 |
| tomato63 | 22 | 20 | 0 | 1 / 1 |

The defect acts only where the anchor is near the floor, which is where the run-wide rate is zero.
An anchor of 3.4 × 10⁻⁵ (tomato16) already moves enough in the first round to keep going.

## 4. What a different rate would tag on HG002

### 4.1 Tagged records by rate and depth

Every call is classified against GIAB v4.2.1 inside its confident regions, by the read-linkage
study's `classify_calls.py` (copied here unchanged). A *false variant* is a call where the truth is
homozygous reference; a *wrong genotype* is a call where the truth has a variant there but not the
one called; *true* means both called haplotypes match the truth. Every scored record on this input
is in the confident regions. At 5x there are 49 false variants, 333 wrong genotypes and 5,598 true
calls; at 10x 57, 111 and 7,312; at 30x 17, 33 and 7,833.

Schemes (`tag_by_prior.py`): **pvc** is the filter as run; **exact bins** is pvc with each bin
rate solved to the end; **floor 1e-2** is exact bins with the anchor never below 0.01; **fixed R**
is one rate R for every record, no windows. Each cell is *tagged false variants / tagged wrong
genotypes / tagged true calls*, at the default target of 1 in 100.

| scheme | 5x | 10x | 30x |
|---|---|---|---|
| pvc | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| exact bins | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| floor 1e-3 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| floor 1e-2 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| fixed 1e-4 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| fixed 1e-3 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| fixed 1e-2 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| fixed 0.1 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

**Loosening the target to 1 in 10** tags one record, the cluster's +4.95 false variant at 30x,
under exact bins, floor 1e-2 and fixed 0.1. Nothing else is tagged at 5x, 10x or 30x.

### 4.2 Why no rate helps here: how the ratios rank the calls

Without any rate, how many calls of each kind reach a given ratio (`lr_ladder.py`), as
*false variants / wrong genotypes / true calls*:

| ratio at least | 5x | 10x | 30x |
|---|---|---|---|
| 0 | 3 / 0 / 128 | 8 / 0 / 69 | 5 / 3 / 38 |
| +1 | 2 / 0 / 41 | 5 / 0 / 29 | 3 / 1 / 16 |
| +2 | 2 / 0 / 14 | 2 / 0 / 7 | 3 / 0 / 6 |
| +3 | 1 / 0 / 5 | 0 / 0 / 3 | 1 / 0 / 1 |
| +4 | 0 / 0 / 0 | 0 / 0 / 0 | 1 / 0 / 0 |

A rate shifts every posterior by the same amount on the log-odds scale, so it can only move the
cut along this ladder. At 30x every threshold from 0 to +3 admits at least as many true calls as
false ones; only at +4 is the single record left a false variant. A cut at +2 would remove 3 false variants (the chr7 cluster) and 6 true calls. At 10x the
cluster is weaker (+1.9, +2.4, +1.2, −0.8). At 5x it has no records in the window: those calls
were not made.
Under fixed 0.1 at 30x, the records with a posterior of a half or more are 3 false variants and 5
true calls.

**Why the cluster's evidence is weak.** The read-linkage study reports depth 38 to 47 against a
mean of 30 and about a quarter of reads showing the variant. That is between the one-copy story
(1.0 copies, half the reads) and a three-copy story (1.5 copies, a third of the reads). At about
40 reads, the read split and the depth each favour a duplication by a few log units at most. The
largest ratio one sample produced anywhere in these 5 Mb is +4.95.

## 5. The cohort: how many calls a fixed rate would move

Tagged records under each scheme, at the default target. Without truth for tomato, these are
counts of calls moved, not verdicts.

| input | pvc | exact bins | floor 1e-3 | floor 1e-2 | fixed 1e-4 | fixed 1e-3 | fixed 1e-2 | fixed 0.1 |
|---|---|---|---|---|---|---|---|---|
| tomato63 (63 samples) | 93 | 93 | 93 | 93 | 75 | 84 | 91 | 102 |
| tomato16 (16 samples) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |
| tomato SRR7279481, 8 Mb (1 sample) | 1,011 | 1,011 | 1,011 | 1,011 | 373 | 466 | 604 | 787 |
| HG002 tandem repeats, 30x (1 sample) | 71 | 71 | 71 | 72 | 10 | 15 | 29 | 59 |
| HG002 317 kb, about 290x (1 sample) | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |

**Repairing the bin fit moves nothing on any of them**, and floors at 1e-3 or 1e-2 move one record
in all of them (tandem repeats, 71 to 72), because their fitted anchors are already above 1e-3
(0.0014 to 0.016), or, on tomato16 (3.4 × 10⁻⁵), no window holds a ratio large enough to matter. A fixed rate in place of the windowed fit moves up to 638
records (tomato SRR7279481: 1,011 to 373 at 1e-4). That is the windowed rate doing the job it was
adopted for: on these inputs the bin rates run from 0.00015 to 0.80.

## 6. Recommendation

**Change: solve each bin's rate to its maximum.** Either stop the iteration when the change is
small relative to the rate (for example below 1e-6 of it) with a cap well above the 31 rounds the
chr7 window needs, or find the root of the one-dimensional derivative directly by bisection on the
log-odds scale, as `prior_model.py` does. The objective is concave, so the answer is unique. The
run-wide π can stay as it is: at zero its tolerance only picks which negligible number is written.

- **At one sample**, `PARALOG_POST` then reports what the window's records say. At the chr7 cluster
  that is 0.958 instead of 0.000001. Tagging is unchanged on the 5 Mb set at all three depths.
- **From one sample to many**, it changes nothing measured here: on every input with a run-wide
  rate above zero, from 1 to 63 samples and from tomato at native depth to HG002 at 290x, no posterior moved by more
  than 0.01. A bin's work grows from one or two rounds to about 30 where the anchor is at the floor,
  and is unchanged elsewhere. The per-bin cost is the number of records in its window times the
  rounds, which is flat in the sample count.
- **From 3x to hundreds of reads**, the defect fires wherever the run-wide rate is zero, which is
  clean ground at any depth: here HG002 at 5x to 30x. The tomato accession at 3x also has a rate of
zero, but no window there holds a ratio that would move.

**Not recommended:**

- **A floor under π or the anchor.** π = 0 is the maximum-likelihood answer for these ratios. A
  floor of 0.01 tags nothing on HG002's 5 Mb, and to tag the cluster's best record at the default
  target a floor would have to be 0.41. On the tandem-repeat regions it adds one tag.
- **A fixed prior.** On the 5 Mb set a fixed prior tags nothing at 1e-4 to 0.1. Where the filter
  does work it moves hundreds of calls (§5).
- **A minimum region size or a pooled rate across runs.** Neither would raise the evidence, which
  is the limit. At 30x a ratio of +2 already admits 6 true calls for 3 false ones (§4.2).

**What would catch this cluster** is a signal the duplication filter does not use. One is the
read-linkage pattern the other study found: every read carrying one cluster variant carries the
others, as reads from a third copy would. Another is a lower target on records whose posterior
is the only evidence. Both are outside this report.

## 7. What was not measured

- **Truth for the tandem-repeat regions and the tomato inputs.** §5 counts calls moved, not
  whether they were right.
- **A larger HG002 input such as chromosome 20**, whose data is not on this laptop. Its rates are
  quoted from `ng_dup_filter_misses_2026-11-01.md`.
- **Thousands of samples.** The largest cohort here is 63. The fix concerns the fit's stopping
  rule, which does not depend on the sample count.
- **The repaired fit inside pvc.** Every figure for "exact bins" comes from the Python
  re-implementation, which matches pvc's written posteriors as run.

## Reproducing

From the worktree root, with `target/release/pvc` built (`cargo build --release --bin pvc`) and
`tmp/catalog/grch38.repeats.parquet` a GRCh38 catalog from `pvc repeat-catalog` (here the gate's
recorded one):

```
S=doc/devel/reports/reviews/dup_filter_prior_one_sample_2026-12-01
bash $S/run_hg002.sh 30x 10x 5x          # tmp/hg002/<depth>/calls.vcf.gz, classified.tsv
bash $S/run_gate_inputs.sh               # tmp/gate/{tomato63,tomato16,tomato1,hg002_317kb}.vcf
D=/Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002
target/release/pvc call-from-alignments --reference <GRCh38> --catalog tmp/catalog/grch38.repeats.parquet \
  --alignment $D/bam/30x/HG002_TR_v1.0.1_Tier_30x.bam \
  --regions $D/regions/HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000.bed \
  --output tmp/hg002_tr/calls_30x.vcf.gz --defaults --threads 3 --call-satellites --hidden-dup-tag
cd $S; T=../../../../../tmp
uv run --with numpy python fit_report.py 30x=$T/hg002/30x/calls.vcf.gz ...     # §2
uv run --with numpy python chr7_window.py $T/hg002/30x/calls.vcf.gz             # §3
uv run --with numpy python stall_count.py 30x=$T/hg002/30x/calls.vcf.gz ...    # §3
uv run --with numpy python tag_by_prior.py --calls $T/hg002/30x/calls.vcf.gz \
  --classified $T/hg002/30x/classified.tsv --rates 1e-4,1e-3,1e-2,0.1 --floors 1e-3,1e-2  # §4, §5
uv run --with numpy python lr_ladder.py 30x=$T/hg002/30x/calls.vcf.gz:$T/hg002/30x/classified.tsv  # §4.2
```

The mean depth over the 1,000 intervals is 301.3 (`samtools depth -a`), so 30x keeps
30 / 301.3 of the reads (`samtools view -s 42.099552`).

## Addendum, 2026-12-02: the bin-rate fit repaired

**What changed.** `local_rate` (`src/paralog/windowed_prior.rs`) no longer repeats the update
until a step is small. It finds the same fixed point by bisection on the rate's log-odds, between
the floor (1e-9) and its complement, halving until the bracket is narrower than 1e-6: 26 halvings,
every bin. Nothing else about the prior changed: the pull of 10 records, the floor, the 10,000-base
bins, the 50,000-base window and the two rounds of fits are as before.

**Why bisection, not a relative stop with a higher cap.** The update repeated from a rate near the
floor multiplies it by about `Σ e^LR / (n + K)` a round: 9 at the chr7 window, but as little as
1.01 in a window whose evidence only just favours a duplication, which would need about 2,000
rounds to leave the floor. A relative stop can also stop early where the iteration converges
slowly. Bisection cannot miss: the window's log-likelihood, with the pull counted as 10 extra
records, is concave in the rate, so the update's excess over the rate is positive below the fixed
point and negative above it. Its precision is set on the log-odds, which is what a record's
probability is computed from: the bracket moves no `PARALOG_POST` by more than 1.3 in 10 million,
below the sixth decimal it is written to.

**HG002 over the 1,000 intervals** (`run_hg002.sh`'s commands, the repaired build): the records
that move by more than 0.01 are those §3 predicted, 19 at 5x, 17 at 10x and 10 at 30x, and the
highest posteriors are 0.674, 0.681 and 0.958. At 30x the chr7 cluster reads 0.958, 0.676, 0.764
and 0.272. **No record is tagged at any depth, before or after**, and no column but
`PARALOG_POST` changes. The written posteriors match the Python model with exactly solved bin
rates (`match_solved.py`) to within 0.00003, the size the ratio's four printed decimals allow.

**The gate** (`scripts/code_quality_oracle.sh`, three passes against the baseline recorded on
defa9247): five VCF checksums move, and in each only `PARALOG_POST` changes, by tiny amounts. No
FILTER, genotype or other field moves, and no window-coverage file or psp changes.

| output | records | records whose `PARALOG_POST` changed | largest change |
|---|---|---|---|
| tomato16, from psps, from alignments, and refined (three files) | 1,791 | 8 | 0.000019 |
| tomato63 | 5,258 | 1 | 0.000001 |
| tomato1 (one accession, 8 Mb) | 18,063 | 49 | 0.000002 |

HG002's 317 kb, tomato3x and tomato315 are unchanged. On tomato16 the old rule's absolute step of
1e-7 was coarse against its anchor of 1.1 in 100,000, so it stopped about 1% short of the fixed
point; the repaired fit removes that. tomato3x's anchor is at the floor, as on HG002, but no window
there holds a ratio that moves a printed posterior.

**Cost.** The old rule took a median of 1 to 5 rounds a bin fit, depending on the input, and at
most 37 (tomato1); on every floor-anchored input it took exactly 1, which was the defect
(`rounds_summary.py` over a build that printed each fit's rounds). The bisection takes 26 rounds
everywhere, so the logistic evaluations in the fit grow 2.7-fold (tomato16) to 28-fold (HG002 at
5x to 30x, where the old fit did almost nothing). In whole-process instructions retired this is
small: tomato1, the largest input, went from 113.03 to 113.36 billion (+0.3%), and every other
calling step in the gate moved by 0.2% or less, all inside the gate's 2% tolerance and no more
than steps the change cannot touch (tomato315's generate-psps, +0.3%). On HG002's 1,000
intervals the increase is 0.04% to 0.15%. The work per bin is the records in its window times 26,
flat in the sample count.
