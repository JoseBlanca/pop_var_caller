# Fix A: how an STR record should use the bases beside the repeat (2026-12-02)

**What this is.** Fix A (merged 67562442) calls every STR as one record over the repeat and up to
six bases of fixed sequence on each side, the *window flanks*. A read's bases there become part of
the STR allele, and a flank base read below Phred 20 is written as `N`, which every comparison
treats as matching any letter. Two problems were reported against it: false variants in the
window flanks (77 more than pre-fix-A `main` on HG002 at 30×), and heterozygous calls lost at low
read counts. This report finds why at example sites, builds eleven alternatives, and measures them
against fix A as it stands on `main` (9cf8421b). Nothing is merged.

**Answer.** Two changes together fix most of the false flank variants and lose nothing fix A
gained:

1. **write a low-quality flank base as `N` only where it differs from the reference** (keep it as
   a letter where it agrees); and
2. **price a flank change in the genotype prior as the SNP/indel path prices a SNP**: a genotype
   carrying a change to a window-flank base pays the square root of the SNP/indel path's
   alternative-to-reference prior ratio (about 1 in 32 at the default heterozygosity of 1 in
   1,000), relaxed as other samples in the cohort carry the same change.

On HG002 this cuts the false flank variants called where pre-fix-A `main` called none from 44 / 80
/ 77 to 28 / 46 / 41 at 5× / 10× / 30×, and the tracts whose flank bases are called wrong to at or
below `main`'s at 10×–50×. Every tract score is at or above fix A at every depth; the heterozygous
tracts at 5× and 10× are unchanged (1,768 and 3,379 right, against fix A's 1,768 and 3,381). On
the tomato cohort it writes the same 7 of the 11 flank-SNP windows as fix A, and the stuttering
benchmark and the case catalogue do not move. The cost is fewer true flank variants at low depth:
50 / 52 / 11 that `main` calls and this does not at 5× / 10× / 30×, against fix A's 39 / 28 / 6.

**What did not work.** Keeping low-quality bases as letters scored at a 10% error rate; writing as
`N` every flank base a read reaches after a homopolymer of 8 or more; the full-strength SNP prior;
and letting a read that stops inside the far window flank count as complete. Each is in §3 with
its numbers. The last is the one alternative that recovers low-coverage heterozygous calls (+36
heterozygous tracts right at 10×), but it invents more alleles than it recovers.

## 1. How the arms were built and measured

At the measurement commit (069cce05), one binary built from this branch ran every alternative, chosen by the environment variable
`PVC_FLANK_ARM` (`FlankArms` in `src/locus_generation/mod.rs`). Unset, its calls are fix A's byte
for byte (checked on HG002 at all four depths). This is measurement scaffolding, not a proposed
interface.

| arm | what it changes | where |
|---|---|---|
| `nref` | a flank base below Phred 20 is written as `N` only where it differs from the reference's base; one that agrees keeps its letter (the refinement proposed in `two_alignments_fix_a_final2_2026-12-01.md` §2.4) | psp writer |
| `lowq` | a flank base below Phred 20 keeps its letter in lower case; every comparison treats it as `N` except the read likelihood, which scores it at a 10% error rate | psp writer, likelihood |
| `afterrun` | next to a homopolymer of 8 bases or more, the window flank a read reaches after the run (in its sequencing direction) is written as `N` whatever its quality, so a flank change there is read only from reads that reached it before the run (the coordinator's proposal) | psp writer |
| `pad` | a read that crossed the repeat and stopped inside the far window flank, after at least 3 bases that match that flank and do not continue the repeat, is a complete read with the missing flank bases as `N` | psp writer |
| `prior` (allele) | each candidate's prior weight times the SNP/indel prior ratio (1 in 1,000) per flank change | calling |
| `gprior` | each genotype's prior times that ratio once per distinct flank change it carries | calling |
| `gpriorhalf` | `gprior` at the square root of the ratio (about 1 in 32) | calling |
| `gpriorsub` | `gprior`, counting substitutions only, not flank length changes | calling |
| cohort form | `gpriorhalf`, with the ratio θ replaced by (θ + c)/(1 + c), c the expected copies of that change in the other samples | calling |

A *flank change* is any difference between a candidate allele and the reference in the bases
before the first reference run of the repeat or after the last one: one per substituted base, one
for a change of length. The SNP/indel ratio is that path's alternative concentration over its
reference concentration, 1 in 1,000 under `--defaults`.

Measurements reuse the earlier fix-A reports' data and scripts, so the numbers compare directly:

- **HG002** (GIAB tandem-repeat benchmark v1.0.1, the 50,000 tier regions, one sample) at 5×,
  10×, 30×, 50×, `--defaults --call-satellites`: the tract scorer, here with the corrected readout
  of `cq-fix-a-tr-regression` (`--tract-readout covering`, b8fbd462); the atomised score (every
  change within 10 bases of the tract); haplotypes over the tract ±15; the count of flank variants
  against `main` from the flank-SNP report; the classification of real gains and losses against
  pre-fix-A `main`.
- **Tomato** (63 accessions at about 3×, 80 regions): the 11 windows where the hidden-duplication
  filter once dropped a flank SNP, counted mechanically (`windows_written.py`, which reproduces the
  earlier reports' 3 and 7); flank changes against `main`.
- the **stuttering benchmark** (50 simulated samples at 15×), the **two-alignment case catalogue**,
  and the **gate** (`scripts/code_quality_oracle.sh`) for cost.

`main` below means pre-fix-A `main` (c72e8e66), as in the earlier reports; `fix A` means `main`
today.

## 2. Why: the example sites

The sites in the brief (chr1:50,836,947, chr1:53,933,151, chr3:14,888,168, chr1:37,751,196,
chr1:226,169,553) come from the benchmark suite on rick, which reads a different 30× subsample of
HG002. On the local 30× file fix A calls the first four right, so the mechanisms were traced at
local sites of the same shapes, with `call-from-alignments --explain-loci` (`run_explain.sh`;
rows in `results/explain_*`).

### 2.1 False flank variants: the base after a homopolymer, read by reads that just crossed it

The dominant false call at 30× is a homozygous tract called heterozygous, its second allele the
right length with the junction base turned into one more copy of the run. At chr11:7,014,799
(truth: one A deleted inside a 26-base A run, homozygous) fix A called `1/2`, the extra allele
`TCTAA·A₂₆` instead of `TCTAAC·A₂₅`:

- all 8 reverse-strand reads, which sequence the run before reaching the `C`, read the `C` as `A`
  or below Phred 20 (`N`); all 4 forward reads read it as `C`;
- the reads with `N`s, filled in with the reference's letters by candidate selection, pool into the
  `A`-for-`C` allele, so it clears the two-read candidate bar;
- the misread-after-a-run model charges a 12% chance of reading that base as `A`, which does not
  explain 8 reads in 8; the genotype likelihoods differ by 0.7 nats (−43.0 for `1/2`, −43.8 for
  the true `2/2`);
- **and the prior does nothing to stop it**: the STR prior is keyed by repeat length, and an
  allele with a flank change takes its length's full weight. On the SNP/indel path the same change
  would cost a SNP's prior, about 7 nats.

Of the 89 HG002 tracts at 30× whose flank went from right in `main` to wrong in fix A, most are
this shape (`results/flank_lost_30x.tsv`; examples chr12:4,338,977, chr17:73,798,789,
chr18:7,972,513, chr1:243,793,776). With the recommended change, 4 of those 5 are called right
(`results/junction_sites_30x_*.vcf`).

### 2.2 Heterozygous calls lost at few reads: reads that stop inside the window

At chr10:61,440,514 at 10× (truth: one A deleted from a 20-base run, heterozygous) `main` had 5
complete reads, 2 carrying the deletion, and called it. Fix A has 3 complete reads, 1 carrying it:
the others end inside the 6 window bases, so they are partial, and the deletion falls below the
two-read candidate bar. At chr10:132,474,036 (two alleles, 2 and 3 Gs shorter) `main` had 9
complete reads and called the heterozygote; fix A has 6 and calls a homozygote at GQ 3. On HG002,
though, fix A gains more heterozygous tracts than it loses at every depth (at 5×, 203 gained and
122 lost by the atomised score), so these losses are a cost inside a net gain.

## 3. Results

### 3.1 HG002 (one sample, 5× / 10× / 30× / 50×)

Tracts right, by the corrected tract scorer, homopolymer and longer (of 3,944 and 3,397); then the
tracts right in pre-fix-A `main` and wrong here, and the reverse:

| depth | `main` | fix A | recommended (`nref` + `gpriorhalf`) |
|---|---|---|---|
| 5× | 1,981 / 1,423 | 2,104 / 1,513; −174 +385 | 2,103 / 1,514; −170 +381 |
| 10× | 2,922 / 2,359 | 2,995 / 2,427; −235 +376 | 3,009 / 2,428; −223 +378 |
| 30× | 3,543 / 2,928 | 3,602 / 2,994; −111 +236 | 3,615 / 3,002; −93 +239 |
| 50× | 3,613 / 2,961 | 3,662 / 3,033; −79 +200 | 3,674 / 3,038; −68 +206 |

The coordinator's report counts 99 right-to-wrong and 246 wrong-to-right for fix A at 30× with the
same scorer; this report's 111 and 236 come from the local 30× calls, so read the columns against
each other rather than against that report.

The other HG002 measures, fix A → recommended (every arm in `results/hg002_all_arms.txt`):

| measure | 5× | 10× | 30× | 50× |
|---|---|---|---|---|
| real tract gains minus real losses against `main` (fix A was +166 / +76 / +50 / +39) | +164 | +88 | +66 | +51 |
| tracts whose 10 flank bases a side are called wrong (`main`: 638 / 385 / 243 / 230) | 656 → 640 | 410 → 392 | 263 → 234 | 243 → 218 |
| false flank variants called where `main` calls none | 44 → 28 | 80 → 46 | 77 → 41 | — |
| true flank variants `main` calls and this does not | 39 → 50 | 28 → 52 | 6 → 11 | — |
| true flank variants this calls and `main` does not | 41 → 32 | 36 → 31 | 11 → 11 | — |
| heterozygous tracts with every change within 10 bases right (of 4,967) | 1,768 → 1,768 | 3,381 → 3,379 | 4,506 → 4,507 | 4,597 → 4,605 |
| homozygous tracts, the same (of 2,374) | 1,798 → 1,802 | 2,059 → 2,078 | 2,153 → 2,176 | 2,172 → 2,184 |
| haplotypes over tract ±15: invented | 1,278 → 1,253 | 862 → 803 | 569 → 522 | 495 → 468 |

Counting true and false flank variants together against `main`, fix A makes 10 / 11 fewer errors
at 5× / 10× and 10 more at 30×; the recommended change makes 7 / 19 / 25 fewer.

The alternatives that were not recommended, against fix A:

| arm | 5× | 10× | 30× / 50× |
|---|---|---|---|
| `nref` alone | small gains everywhere: flank wrong 656 → 645, false flank variants 44 → 41 | 80 → 71 | 77 → 64; flank wrong 253 / 231 |
| `gpriorhalf` alone | flat | flank wrong 393, invented 804 | flank wrong 236 / 228 |
| `gprior` (full strength) | heterozygous tracts 1,768 → 1,702; 123 true flank variants `main` calls are lost | heterozygous 3,381 → 3,327 | best flank (236 / 217) |
| `prior` (allele weight) | homozygous tracts 1,798 → 1,745: a homozygous flank change pays the penalty twice | | |
| `gpriorsub` | heterozygous 1,716 | | flank wrong 251 / 221 |
| `lowq` | heterozygous 1,744 | homopolymer tracts right 2,995 → 2,932 | 3,602 → 3,516 homopolymer tracts right |
| `afterrun` | flank wrong 656 → 739; homopolymer tracts 2,104 → 2,032 | flank wrong 458 | flank wrong 261 / 224 |
| `pad` | heterozygous 1,768 → 1,782 | heterozygous 3,381 → 3,417, but invented haplotypes 862 → 954 | right-to-wrong 127 / 83 against fix A's 111 / 79 |
| recommended + `pad` | heterozygous 1,778 | heterozygous 3,415, invented 885 | 30× real gains +55 against +66 |

Why the two that failed hardest fail:

- **`lowq`.** A low-quality base after a homopolymer is a misread far more often than 1 in 10, so
  letting it count at that rate restores the misreads `N` was hiding.
- **`afterrun`.** Masking every flank base read after a run of 8 or more halves the reads that see
  a flank next to a homopolymer. At 5× that leaves a flank with one or two reads, and true flank
  changes are lost (flank wrong 656 → 739).

### 3.2 Tomato (63 accessions at about 3×)

| measure | fix A | recommended, cohort form | recommended, single-sample form | `gprior` |
|---|---|---|---|---|
| the 11 windows: flank change written (drop mode / tag mode) | 7 / 7 | 7 / 7 | 7 / 7 | 6 / 6 |
| flank changes `main` calls and this does not, sample-loci (loci) | 2,570 (522) | 2,618 (540) | 3,869 (777) | 4,899 (952) |
| flank changes this calls and `main` does not | 2,526 (447) | 2,284 (393) | 1,326 (272) | 1,118 (203) |
| records written | 185,999 | 185,994 | 185,991 | 185,987 |

The single-sample form charges every carrier the full penalty however common the change is in the
cohort, which drops 1,300 flank-change genotypes that `main` calls; the cohort form charges a
change the others carry little, and stays within 48 sample-loci of fix A on that count. Neither
side can be scored against a truth on tomato.

Writing `N` only where the base differs from the reference cuts the STR rows holding an `N` in the
tomato psps from 989,045 to 115,575, and the rows per STR locus and sample from 7.1 to 4.9 (fix A
before `N`s, the masked build, had 4.7). The distinct sequences selection sees stay at 1.24 per
locus and sample (fix A 1.25). The psps are 0.2% smaller.

### 3.3 Stuttering benchmark and case catalogue

| | fix A | recommended, cohort form | single-sample form |
|---|---|---|---|
| segment cells, variant right / wrong / called reference; reference false calls | 57,338 / 2,172 / 1,742; 2,693 | 57,347 / 2,162 / 1,744; 2,690 | 57,324 / 2,165 / 1,763; 2,691 |
| bundle cells, the same | 10,504 / 173 / 214; 242 | 10,501 / 173 / 218; 240 | 10,429 / 195 / 266; 240 |

The case catalogue scores the same cases right, split and wrong in every category, direct and
psp mode (HG002 sites 63 / 2 / 19, earlier STR-edge sites 54 / 4 / 37, tomato 9 / 0 / 6). Within
the cases, 2 more constructed samples are right (581 against 579), and the earlier STR-edge sites
invent one haplotype fewer and miss one more (`results/catalogue_*.txt`).

### 3.4 Cost

`scripts/code_quality_oracle.sh`, three passes, `CQ_BIN` this branch's binary
(`results/gate_*.out`). Other work ran on the laptop at the same time, so the instruction counts
are the measure and the wall times are not.

- **With no switch set** every output matches the recorded baseline (all 66 checksums), and every
  step's instructions are within 0.5% of it: the branch is fix A as on `main` until a switch is
  set.
- **With the recommended switches** the outputs differ, as they must. Every calling step retires
  fewer instructions than the baseline, by 0.2% to 2.8% (`tomato16-call-from-psps` −2.8%,
  `hg002-call-from-psps` −1.1%, `tomato315-call-from-psps` −1.7%), because the psps hold fewer
  rows with an `N`. Psp writing and the parameter fit are within 0.1%. On the 63-accession tomato
  cohort, calling from psps retired 2.80 against 2.88 trillion instructions (−2.9%).
- One memory flag, `tomato16-estimate-parameters` at 31.4 MB against 29.9 MB (+7.9%, tolerance
  3.4%); that step reads psps but none of the changed calling code, and is the only memory rise.

## 4. Recommendation

**Adopt `N`-only-where-it-differs and the cohort form of the half-strength flank prior together;
do not adopt the others.** The change keeps every gain fix A made on HG002 and tomato, removes
about half of the false flank variants fix A added (77 → 41 at 30×), and costs a few true flank
variants at 5× and 10× (11 and 24 more missed than fix A). It does not recover the low-coverage
heterozygous calls fix A loses to reads that stop inside the window: the one alternative that does
(`pad`) invents more alleles than it recovers, and should be redesigned rather than adopted — for
example by letting such a read count towards the candidate bar without being scored as complete.

**The half-strength penalty is a measured choice, not a derived one.** The full SNP prior (1 in
1,000) loses 66 heterozygous tracts at 5×; half strength (1 in 32) loses none. The likeliest reason
is that the STR likelihood scores every flank base at one flat error rate while the SNP/indel path
uses each base's quality, so a flank change carries less evidence here than the same SNP does
there; that was not measured.

**One sample to thousands, 3× to 300×.** At one sample the cohort form is the single-sample form
(measured: HG002's calls are identical). In a cohort a change common among the other samples costs
almost nothing, which is what kept tomato at fix A's level; the stuttering benchmark (50 samples)
showed the single-sample form losing 75 bundle cells and the cohort form none. Measured on HG002
(one sample, 5×–50×), tomato (63 samples at about 3×) and the 50-sample benchmark only.

## 5. The adopted change (owner's approval, 2026-12-02)

The owner approved the two recommended changes. They are now the caller's default behaviour on this
branch; the switches and the code of every other alternative are removed. §1–§4 above are the
record of the measurement, made at commit 069cce05.

**What is in the code.**

- `SsrLocus::mask_window_flanks` (`src/locus_generation/ssr.rs`): a window-flank base read below
  Phred 20 is written as `N` only where it differs from the reference's base at the same place,
  counted from the window's outer edge. It applies wherever the window is masked: a complete read
  at both ends, a partial read at the end it held.
- `genotype_prior::flank_change` (`FlankChangePrior`): the charge of §1's cohort form, built once
  per STR bundle beside the seed (`summarise_condition.rs`), kept in the calling scratch, and added
  to each sample's prior row on every seeded pass (`score_one_sample`). Its logarithm is the
  project's cross-platform one (`crate::float::ln`).
- Tests: the `N` rule for a complete read (both ends, a read one repeat unit longer than the
  reference), and for a partial read from each end; the prior at one sample, a heterozygous and a
  homozygous carrier charged the same, a change the cohort shares charged less, a shared change
  charged once and two changes twice, a right-flank change, and a length change charged nothing.

**Specs.** `str_bundle_loci.md` §7.4.1 (new: the flank-change prior), `calling_priors.md` §5.2 (a
pointer to it), `psp_file_format.md` ("Format 1.2": the `N` rule; the format version does not
change, since a kept letter is a valid byte and no file of the earlier rule was released), and
`hidden_paralog_filter.md` §3 ("Low-quality flank bases"). No sentence of `doc/user` became false;
`methods.md` §8 describes the STR prior's seed by length only, which is still true of the seed but
no longer the whole prior at a repeat with a flank change.

**The final build gives the measured numbers exactly** (`final_check.sh`; `results/*_final_build*`):
its HG002 calls at 5×, 10×, 30× and 50× are byte for byte those of the measured arm, so every HG002
figure in §3.1 holds unchanged; on tomato, the same 7 of 11 windows, the same flank-change counts
(2,618 and 2,284 sample-loci) and the same psp row counts; the stuttering benchmark's cells and the
case catalogue's table are the same as in §3.3.

**Gate** (`results/gate_final_build.out`, three passes, against the baseline recorded on
126eaf48): 35 of the 66 outputs differ, as for the measured arm, and the passes agree with each
other. Instructions: every step within 0.1% of the baseline except calling, which retires 0.2% to
3.0% fewer (`tomato16-call-from-psps` −3.0%, `tomato315-call-from-psps` −2.0%, `hg002-call-from-psps`
−1.2%). One memory flag, `tomato16-estimate-parameters` 31.2 MB against 29.9 (+7.2%, tolerance
3.4%). Total wall time 132.8 s against 133.2 s (−0.3%). **The gate's baseline is not re-recorded on
this branch**; it is re-recorded when the change reaches `main`.

**Cross-platform digests: one re-recorded, on macOS only.** The 21-sample fixture's calls moved:
at the STR record chrV:195 one sample's GQ rises from 41 to 51, its genotype and PL unchanged; no
other byte of the VCF and no byte of the fitted parameters moves. `OF_21_SAMPLES_CALLS_MD5` is
re-recorded (`a65d655d…` → `3d719b48…`). Linux has not been compared, as for fix A's own
re-recording.

**Tests.** The library and integration tests pass (5,377 library tests; 9 ignored, as on `main`);
clippy is clean on all targets and `scripts/check_float_ban.sh` passes.

## Files

`fix_a_flank_handling_2026-12-02/`:

- `run_all.sh` — every measurement, in order, at commit 069cce05;
- `final_check.sh` — the measurement set on the final build;
- `hg002_arm.sh`, `hg002_run.sh`, `hg002_score.sh`, `hg002_score_cov.sh`, `common_scoring.sh`,
  `summary_hg002.py`, `het_tracts.py` — HG002 calls and scores (the earlier reports' scripts, with
  outputs moved to this worktree);
- `flank_hg002.sh` — the flank-SNP report's flank-variant count;
- `tomato_arm.sh`, `tomato_flank.sh`, `windows_written.py` — tomato;
- `stutter_run.sh` — the stuttering benchmark;
- `run_explain.sh` — `--explain-loci` over a few regions;
- `results/` — the tables behind §2 and §3.

Code: `src/locus_generation/ssr.rs` (`mask_window_flanks`), `src/calling/genotype_prior/flank_change.rs`,
`src/calling/inference/summarise_condition.rs` (where the prior is built and charged),
`src/calling/scratch.rs`. The removed alternatives are at commit 069cce05.
