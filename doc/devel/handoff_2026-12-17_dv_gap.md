# Handoff: the gap to DeepVariant on HG002 — heterozygotes and hidden duplications (2026-12-17)

This session takes over one of the two problems the read-stray branch was carrying: **why pvc makes
more false SNPs than DeepVariant on HG002, and loses heterozygotes when it tries to remove them**.
The other problem, contamination measured from the floor of the stray-read model, stays with the
read-stray session.

Work in the worktree `../pop_var_caller-dv-gap`, branch `dv-gap`, made from `read-stray` at the
commit that adds this file. Nothing on either branch is pushed or merged; neither may be without
the owner.

## 1. What to read first

1. **`doc/devel/ng/research/read_stray_overview.md`** — the shared vocabulary. §1, the processes
   that put a base disagreeing with the genotype into a read: misreads, misplaced reads from
   another copy, hidden duplications, contamination, reference bias. §2, the signals that tell
   them apart: base quality, mapping quality, mate placement, the read's other differences from
   the reference, allele balance, strand and position, the other samples, coverage. §3, how each
   process shows in each signal. §9, what one sample cannot separate.
2. **`doc/devel/handoff_2026-12-13_false_snps.md`** — the baseline: the false SNPs DeepVariant
   avoids, by kind and region, and QUAL calibration by region.
3. **`doc/devel/reports/implementations/read_stray_phase1_2026-12-13.md`** — where QUAL's
   overconfidence comes from (§3) and the reference-at-homozygous switch (§4).
4. **`doc/devel/ng/impl_plan/read_stray_fingerprint.md`** — the fingerprint and the share rule,
   every run with its numbers.
5. `doc/devel/ng/spec/read_stray.md` — the stray-read model as specified (the misplacement table
   per read group, the floor, where the table is fitted).

## 2. The gap

HG002, whole genome, 30x, pvc at defaults (branch `principled`, 430dccfa), SNP calls with no
quality cut-off (from the 2026-12-13 handoff):

| | false SNPs | missed SNPs | missed when held to DeepVariant's false count |
|---|---:|---:|---:|
| DeepVariant | 8,253 | 22,402 | 22,402 |
| principled | 11,845 | 25,742 | 29,297 |

Of pvc's 12,007 false SNP records (genotype scoring), 4,739 are at positions where DeepVariant is
wrong too. **The gap is the other 7,268**, where DeepVariant is right or makes no call:

- **5,627 invented variants** (no truth variant). 1,946 of them at QUAL ≥ 45; their depth is
  normal (median 31 in segmental duplications, against 28 at true calls), so the depth-based
  hidden-duplication filter cannot see them, and it gives 1,623 of the 1,946 a probability under
  1 in 100.
- **1,483 homozygous variants called heterozygous.** DeepVariant is right at 1,409. 60 to 90 in
  100 reads carry the variant; the reference reads' mean mapping quality is under 40 at 788 sites.
- **QUAL is overconfident everywhere**, easy regions included: calls at QUAL 200+ in easy regions
  are right at the rate QUAL 44 promises. DeepVariant's QUAL is close to calibrated. So a QUAL
  cut-off does not close the gap: held to DeepVariant's false count, pvc misses about 6,900 more
  SNPs.

The owner's success measure for this work (2026-12-13) is QUAL calibration by region, beside the
false and missed counts.

## 3. Signals tried, and what each gave

Every row is HG002 at 30x unless it says otherwise. **The tables come from different scoring
scripts and baselines; compare within a table, not across tables** (for example, read-stray's own
scoring counts 9,099 false SNPs for the model off, where the 2026-12-13 handoff counts 11,845 for
principled at defaults).

### 3.1 Mapping quality and mate placement: the misplacement table (read-stray model)

Signal: a read's mapping-quality band and where its mate is (§2 of the overview), turned into a
measured chance that the read came from another copy, fitted per read group on sites that look
homozygous for the variant. It replaces the aligner's MAPQ. The hard part was which sites may
teach the fit, because a hidden duplication looks like a homozygous site with extra reference
reads (overview §7).

Whole genome, GIAB confident regions:

| | model off | set-aside by fixed share | set-aside against the fit (`genome2`) |
|---|---:|---:|---:|
| false SNPs | 8,959 | 6,169 | 5,350 |
| missed SNPs | 23,107 | 25,438 | 26,717 |
| wrong genotype at true SNPs | 2,931 | 2,527 | 2,307 |

It removes about 3,600 false SNPs and loses about 3,600 true ones; every SNP lost is a
heterozygote, most with variant reads at MAPQ 30–59. **This is the trade that every later attempt
also hit.**

### 3.2 The reference base at a homozygous variant (`PVC_MISPLACE_REF_AT_HOM`)

Signal: a reference read at a site its column shows homozygous for the variant counts that base as
one more unexplained difference, raising its chance of being misplaced. On by default whenever the
read-stray model is on. Measured on 63 Mb of HG002 30x (phase-1 report §4), genotype scoring:

| | off | on |
|---|---:|---:|
| false SNPs | 11,227 | 10,964 |
| missed SNPs | 8,419 | 8,177 |

It turns 210 of the 1,483 homozygous-called-heterozygous sites into `1/1`, at a cost of 11 true
heterozygotes; QUAL calibration does not move. **Why so little:** a stray reference read has one or
two such bases against about 148 compared, so its misplacement chance rises only a little. A
depth-aware version (more weight when many reads agree on the homozygous variant) was listed on
2026-12-12 and never designed. **This is the recommended first step** (§4).

### 3.3 The other copy's fingerprint, as a key of the read class

Signal: a read pair that shares, with another pair of the same sequence, a nearby difference from
the reference (base quality ≥ 20, within 800 bases) at a position with no call. At truth
homozygous sites with extra reference reads, 89 in 100 of the reads so marked are misplaced; at
clean sites 280 of 76,712 own reads are marked. Built as a third key of the read class, so a
marked read gets its own misplacement rate (commits dc6aaac5 to 37f43c82).

| | `genome2` | fingerprint as built | with the set-aside fixed | fixed, floor from the plain class |
|---|---:|---:|---:|---:|
| false SNPs | 5,478 | 5,426 | 5,292 | 5,359 |
| missed SNPs | 26,718 | 26,831 | 27,456 | 27,085 |

Every variant removes false SNPs at a cost of two to five times as many missed ones. **Why:** the
signal is real, but true heterozygotes whose haplotype carries other variants pvc did not call are
marked too (211 of 780 lost heterozygotes carry it; with the truth's variants counted as called,
8). The cost sits in pvc's own missed variants, which a single sample cannot recover.

### 3.4 The share of marked read pairs, as a rule on the allele (`PVC_FOREIGN_SHARE`)

Signal: the same mark, judged per sample at a heterozygous call: if at least 2 of the variant's
read pairs, and at least half of them, carry a shared difference at an uncalled position, the call
becomes `./.` (or `0/0`). Built in dc7bf9d8 (psp format 1.7). Predicted from sampled sites: 1,148
false SNPs held against about 500 true heterozygotes. Measured, whole genome, SNPs and indels
together:

| depth | records held | false calls | true variants found | F |
|---|---:|---:|---:|---|
| 10x | 3,748 | 23,494 → 22,893 (−601) | 3,696,077 → 3,695,569 (−508) | unchanged |
| 30x | 12,982 | 6,822 → 6,131 (−691) | 3,855,386 → 3,854,390 (−996) | 0.9946 → 0.9945 |

A near-even trade at 10x and a losing one at 30x. Why the measured cost is about twice the
prediction has not been looked into: the prediction was made on single-base SNPs, and the rule
also holds indels.

### 3.5 Coverage and allele balance across samples (the hidden-duplication filter)

Not part of this branch's work, but the reason the invented variants survive. The filter judges a
site on coverage and allele balance; the confident invented variants have normal depth. Its
shared-difference rule (`foreignDiff`, `hidden_paralog_filter.md` §12) drops 10,641 records in
`genome2` but is gated on the filter's probability ≥ 1 in 1,000, because without the gate it
removes more true calls than false; 1,607 of the 1,812 marked false SNPs fall under the gate. The
paralog-review session (2026-12-13) closed with the filter and the rule unchanged.

### 3.6 Base quality

Per-quality recalibration, the run-length class and the per-read weight are merged into
`principled` (1a460694). They make the qualities honest, which is why principled has more false
SNPs than main; the owner keeps that. Not a lever for this gap.

## 4. Where to go next

1. **Recommended: a depth-aware reference-at-homozygous rule.** The 1,483 sites are the
   largest well-defined group DeepVariant gets right, 1,239 of them at QUAL ≥ 100. First measure,
   on the existing 30x runs, how much more each stray reference read would need to weigh for
   these sites to turn `1/1`, and how many true heterozygotes the same weight would turn: that
   tells whether a rule exists before any build.
2. **QUAL calibration** by region. It would not reduce the false count, but it would let a QUAL
   cut-off work. The phase-1 report §3 locates the overconfidence in the likelihoods (the reads
   are not all this sample's).
3. The invented variants at normal depth (5,627) remain without a signal that separates them at
   one sample; the overview §9 explains why a cohort can and one sample cannot.

## 5. Data and tools on rick

Reach rick as `joxi@rick.comav.upv.es`. **Ask the owner before launching anything**; read-only
ssh is fine. Keep the machine's load near 30 in total, and check the load first: other sessions
use it. Do not modify `~/pop_var_caller-principled-ma`; reading its inputs is fine.

- Read-stray work: `~/read-stray-work/rs2/` — `genome2`, `genome3`, `genome4` (fingerprint runs),
  `night`, `probe5` (per-site probes), `share/{10x,30x}` (share-rule arms `base`, `nocall`, `ref`,
  `nogate`, each with `vcfeval_{allele,genotype}`).
- Baseline per-site table: `~/pop_var_caller-principled-ma/tmp/fp_breakdown/defaults30/sites.tsv`.
- GIAB inputs, truth, confident bed, SDF and RTG: under
  `~/pop_var_caller-principled-ma/benchmark_results/inputs/` and `.../tmp/tools/rtg-tools-3.13/`.
- Laptop scripts: `tmp/rs/` in the read-stray worktree (`score3.sh`, `probe/probe5.py`,
  `share/rick_share.sh`). Scratch belongs in the worktree's own `tmp/`.

A note on scoring: pvc's `FOREIGN_SHARE` INFO key is undeclared (a research key), and bcftools
refuses to subset samples while a record carries an undeclared key; add the header line with
`bcftools annotate -h` first (`tmp/rs/share/rick_share_rescore.sh`).
