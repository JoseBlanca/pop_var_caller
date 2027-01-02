# Handoff: pvc's false SNPs against DeepVariant — the shared baseline (2026-12-13)

*For two parallel sessions: **read-stray** (a stray-read term in the read likelihood, with a better
use of mapping quality) and **paralog-review** (the hidden-duplication filter). Both start from this
document. It gives the measurements both are judged against, so that their results add up. Every
figure names its data. All of it is on one sample, HG002, at one depth, 30x, unless it says
otherwise: that is a corner of the range, not the range (CLAUDE.md, "the range, not the example").*

## 1. Where this comes from

Branch `principled` (430dccfa) gathers the accuracy work to be compared with main together. On
rick, the accuracy suite compared it with main (165dbe91, the same code as main today) and
DeepVariant. On HG002's whole genome at 30x, at defaults, counting SNP calls with no quality
cut-off:

| | false SNPs | missed SNPs | missed at DeepVariant's false count |
|---|---:|---:|---:|
| DeepVariant | 8,253 | 22,402 | 22,402 |
| main | 10,545 | 26,748 | 29,665 |
| principled | 11,845 | 25,742 | 29,297 |

**The owner's reading** (2026-12-13), which this work starts from: principled makes more false
SNPs than main because base-quality recalibration no longer inflates read error. Main's fit
multiplied every read's error chance by about 5 to 7. That was a principled change, measured right,
and it stays. The question now is **why pvc makes more false SNPs than DeepVariant**.

**A quality cut-off does not close the gap.** Principled at QUAL ≥ 20 has 8,867 false SNPs and
28,025 missed. Held to exactly DeepVariant's false count it misses 29,297, about 6,900 more than
DeepVariant. The gap is in how QUAL orders pvc's calls, and §3 shows why.

## 2. What principled's false SNPs are

Per-site data on rick: `~/pop_var_caller-principled-ma/tmp/fp_breakdown/defaults30/sites.tsv`.
Scripts (`collect.sh`, `breakdown.py`) and the printout `breakdown_defaults30.txt` are in the
principled worktree's `tmp/fp_breakdown/`.

- **12,007 false SNP records** (vcfeval genotype mode, defaults arm). 10,130 of them were already
  false in main.
- **4,739 are at positions where DeepVariant is also wrong.** That is 57 in 100 of DeepVariant's
  own false SNPs: hard sites for any short-read caller.
- **7,268 are principled's own**, where DeepVariant is right or makes no call. They are the gap:

| kind | count | regions (first match: segmental duplication, low mappability, repeat) | evidence |
|---|---:|---|---|
| **invented variant**: no truth variant | 5,627 | segdup 1,995; repeats and homopolymers 1,640; low mappability 1,041; easy 787 | 2,552 below QUAL 20. **1,946 at QUAL ≥ 45** |
| **homozygous called heterozygous**: truth homozygous alternative ("Kind A") | 1,483 | 1,213 in low mappability or segmental duplications | confident: 1,239 at QUAL ≥ 100. DeepVariant right on 1,409 |
| other | 158 | | |

**The 1,483 homozygous sites called heterozygous.**
- Most reads carry the alternative allele: 60 to 90 in 100.
- The reads showing the reference allele are often poorly mapped: their mean mapping quality is
  below 40 at 788 of the sites.
- Depth is low at 789: under 20 reads, against 30 at true calls.

**The 1,946 confident invented variants** (QUAL ≥ 45, DeepVariant right or silent):
- **Their depth is normal**, not raised. The median is 31 in segmental duplications, where true
  calls have 28. Only 217 of 908 reach 1.5 times that, and only 7 of 1,946 fall in HG002's own
  copy-number or structural-variant regions (GIAB v4.2.1 `CNVsandSVs`).
- **The hidden-duplication filter gives them a probability under 0.01** at 1,623 of 1,946.
- **About half have well-mapped reads on both alleles**: alternative-read mapping quality is 55 or
  more at 1,005.

## 3. QUAL and GQ calibration

What "calibrated" means: of the calls at QUAL 30, about 1 in 1,000 is wrong.
- **QUAL** claims a variant exists. Its observed error is the share of calls with no truth allele
  (vcfeval allele mode).
- **GQ** claims the genotype. Its observed error is the share of genotypes vcfeval's genotype mode
  marks wrong, among calls with a truth allele.

Each is shown as observed Phred against the band's median claimed Phred. Full tables:
`tmp/fp_breakdown/calib30.txt`. Scripts: `calib.sh`, `calib.py`. Regions are GIAB v3.3
stratifications, on rick at `/media/giab/genome/giab_stratifications_v3.3_GRCh38/GRCh38@all/`.

**pvc's QUAL is far too confident, even in easy regions; DeepVariant's is close to calibrated.**
Observed QUAL (claimed in brackets):

| QUAL band | principled, easy | principled, segdup | DeepVariant, easy | DeepVariant, segdup |
|---|---|---|---|---|
| 20–30 | 9.5 (25) | 3.0 (25) | 32.7 (25) | 13.6 (25) |
| 30–45 | 13.5 (38) | 4.2 (37) | 47.2 (40) | 24.9 (39) |
| 45–60 | 16.4 (53) | 4.9 (53) | no error in 281,358 | 41.1 (47) |
| 100–200 | 29.8 (164) | 9.5 (153) | | |
| 200+ | 43.7 (638) | 19.7 (609) | | |

- **In easy regions**, a principled call at QUAL 45 to 60 is wrong 1 time in 44 (49 of 2,146); it
  claims about 1 in 200,000.
- **In segmental duplications**, 1,075 of 100,356 calls at QUAL ≥ 200 have no truth allele.
- **Main is the same** (easy, 45–60: 20.4 observed), so this is not new in principled.

**GQ is better, but overconfident where QUAL is.** At GQ 60 to 99 the observed GQ is:
- easy regions: 46.6 (58 wrong of 2.6 million);
- segmental duplications: 21.1 (753 wrong of 95,896), the homozygous-called-heterozygous kind;
- low mappability: 26.8.

DeepVariant's GQ is calibrated within a few Phred in every region.

**What this means for both sessions.** QUAL is computed from the likelihoods. Calls this
overconfident say the likelihood treats some reads as solid evidence when they aren't. So **the
measure of success for both sessions is calibration by region**: observed against claimed QUAL and
GQ, from `calib.py`. The missed-SNPs-at-DeepVariant's-false-count figure is the second measure.

## 4. Contamination: the cohort case

On the structured simulation (`benchmarks/cohort_groups/structured_sim/`: 48 samples, three groups,
F_ST 0.25, 30x), the five contaminated libraries carry 2 to 5 in 100 reads from another sample.
Their false heterozygotes:

| | false hets |
|---|---:|
| main, defaults | 242 |
| principled, defaults (contamination not fitted) | 440 |
| principled, `--sequencing-batches` (contamination fitted) | 11 |

- **Main's error multiplier hid the contamination by accident.** It was 7.0 to 7.2 here, while the
  simulation's qualities are honest. Principled's recalibration gives 1.0.
- **The contamination fit works when it runs.** Planted 0.02/0.05/0.02/0.05/0.03, fitted
  0.017/0.034/0.017/0.033/0.029, clean libraries 0.
- **But it runs only when the user supplies `--sequencing-batches`**: it takes the contaminating
  reads' alleles from the batch's frequencies. Without the file, contamination isn't modelled at all.
  That is the default.

Data on the laptop: principled worktree `tmp/contam/` (calls, scores, parameters and the run script
`run_batches.sh`). On rick: `~/pop_var_caller-principled-ma/tmp/structsim/` holds all three F_ST
values (0, 0.05, 0.25) at 3x, 10x and 30x, called by main and principled.

## 5. The two sessions

### read-stray: a stray-read term, and mapping quality used better

**The question.** How should the read likelihood allow for a read that didn't come from this
sample's copy of this locus? The owner's framing (2026-12-13):

- **Contamination first.** A stray term must cover contamination **without** knowing the
  sequencing batches, since the contamination module needs that file and the default has none.
  When batches are known, the contamination module stays the better model. The design must say how
  the two combine, so no read is counted as stray twice.
- **Mapping quality.** Where the aligner flags a read (low MAPQ), use that more firmly than today's
  read weight does: a floor of 1 in 1,000, and the rule for reference reads at homozygous sites,
  `PVC_MISPLACE_REF_AT_HOM`, left off when the read weight was merged in 1a460694. Where the aligner
  can't know (a copy missing from the reference gives MAPQ 60), only a term that doesn't depend on
  MAPQ can help.
- **One term, one decision.** Mapping quality and the fitted rate are two inputs to the same
  quantity: each read's chance of being stray. Design them together.
- **First, where QUAL's overconfidence comes from in easy regions.** §3 shows it outside every
  difficult region too: QUAL 45 to 60 is wrong 1 time in 44 (49 of 2,146), where mapping is good
  and qualities are honest. Stray reads may not explain that. Settle whether it lives in the
  likelihoods or in how QUAL is computed from them before designing the term:
  - the site prior;
  - how QUAL is formed (`calling_quality.md`, `src/calling/quality/`);
  - the penalties subtracted after the fact (ABPEN, SPPEN, BQPEN).

  A stray term can't fix a QUAL formula, and a QUAL fix can't remove the Kind A errors.

**Targets:**
- the 1,483 homozygous sites called heterozygous;
- QUAL and GQ calibration by region (§3);
- the contaminated libraries without batches (§4: 440 → near 11).

**Where to start:**
- code: `src/read/misplacement.rs` (the read weight and its switch); `src/calling/likelihood/`
  (`generic.rs`, `mapping_contrast.rs`); `src/parameter_estimation/joint/contamination.rs`;
- specs: `doc/devel/ng/spec/read_likelihoods.md`, `calling_quality.md`;
- reports: `doc/devel/reports/implementations/read_weight_2026-12-11.md`, `het_balance_2026-12-11.md`
  (Kind A), `context_errors_2026-12-11.md`, `dv_gap_misplace_v2_2026-12-05.md`;
- history: `windowed_inbreeding_2026-12-06.md` §11 on branch `windowed-f`, where a fixed stray-read
  constant (0.02, then a fitted 0.0018 a read) was tried in the autozygosity emissions and then
  replaced by the contamination fit.

### paralog-review: the hidden-duplication filter

**The question.** Why does the filter give a probability under 0.01 at 1,623 of the 1,946
confident invented variants? Are those sites duplications at all?

**What the baseline already says.** The filter's model expects two collapsed copies: about twice
the depth, with the heterozygous samples the over-covered ones (`hidden_paralog_filter.md` §1).
These sites have normal depth (§2). So either:
- they come from something other than a hidden duplicate: paralogs present in the reference whose
  reads are placed with high MAPQ, or systematic errors; or
- the filter's depth signal can't see them, for example on one sample with no cohort to compare.

Find out which, by kind of site. Then say what the filter should do, or what other module should
own these sites.

**Scope.** Of the 1,946:
- **study** the 1,328 in segmental duplications (908) and low mappability (420);
- **report only** the 363 in tandem repeats and homopolymers and the 226 in easy regions. They
  aren't duplication questions; say what they look like, without designing for them.

**Targets:**
- the 1,328 confident invented variants in segmental duplications and low mappability;
- QUAL calibration in segmental duplications and low mappability (§3).

**Where to start:**
- code: `src/paralog/` (`locus_score.rs`, `coverage_model.rs`, `prior.rs`, `windowed_prior.rs`);
- specs: `doc/devel/ng/spec/hidden_paralog_filter.md` and the production spec it cites;
- reports: the `ng_paralog_filter_*` implementation reports, `paralog_single_sample_validation_2026-07-02.md`;
- memory: the hidden-duplication filter history (allele balance, HG002 misses, read-sampling noise).

## 6. Rules for both sessions

- **Branch from `principled`** in your own worktree: `../pop_var_caller-read-stray` or
  `../pop_var_caller-paralog-review`. Don't push to GitHub. Don't merge into main or principled
  without the owner.
- **Spec before code, approved by the owner.** Work in phases; stop at each checkpoint.
- **Judge at both ends of the range.**
  - Read-stray: one sample and cohorts (HG002 at 5x to 300x, the structured simulation at
    3x/10x/30x, tomato).
  - Paralog-review: one sample and cohorts (the filter has a cohort path and a one-sample path).
  - A figure from HG002 at 30x alone is a fact about that corner.
- **rick.** Ask the owner before launching anything, and check the load first. Two sessions share
  it, and runs of the accuracy suite may still be going in `~/pop_var_caller-principled-ma`: don't
  touch them. Keep each session's jobs to about 8 threads.
  - Read-only use is fine: `sites.tsv`, the vcfeval outputs, and the CRAMs at
    `/media/giab/coverage_alignments/HG002/HG002.{5x,10x,30x}.seed42.cram`.
  - Calling HG002 only around the sites of §2 (a BED of the 12,007 positions with margins, plus a
    sample of true calls) is minutes, not the genome's 11 hours.
- **The other session.** Each session's report says which of §2's sites it changes, so overlaps
  show. If read-stray's term also removes invented variants, or paralog-review's change touches Kind
  A sites, say so.
- **Writing.** Follow `ai/skills/clear-technical-writing/SKILL.md` for documents and
  `ai/skills/reporting-in-chat/SKILL.md` for chat. Use `./scripts/dev.sh` for cargo, run tests
  without `--release`, and run rustfmt on touched files only.
