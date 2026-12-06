# The merge candidate `candidate-main`: what it holds, its tests, and what it changes (2026-12-06)

*Branch `candidate-main`, from `combined-next` (6534673d: main, fix A, the allele-balance step
version 2 and the shared-difference rule version 2). Built as the research synthesis of 2026-12-06
recommends (`tmp/cross_review/SYNTHESIS.md` §1 in the main checkout). Not merged; the owner decides.
HG002 figures are one human sample. Tomato figures have no truth. All runs on the laptop, 4 threads
a pvc run.*

> **Later the same day: the owner chose version 2 of the shared-difference rule.** On reading §4
> (85 of the 312 tomato records version 1 alone removes at ~3x have five or more homozygous
> carriers, against version 1's gain of 12–16 false calls on HG002), the owner chose version 2: a
> record the hidden-duplication filter flags counts as a call. A later commit makes version 2 the
> built-in behaviour, still without the `PVC_FOREIGN_FLAGGED_CALLED` switch. The version 1 figures
> below are kept as the measurement behind that choice; the candidate's outputs for tomato1 and
> tomato315 return to `combined-next`'s, and only the inbreeding cap's tomato16 changes remain.

## Answer

- **Built and tested.** Four commits on `combined-next`; 5,475 library tests and every integration
  test pass, clippy is clean, no cross-platform digest moved.
- **The oracle moves only where items 1 and 3 say it should**: 8 of 66 checksums against
  `combined-next`. `combined-next` with version 1 switched on reproduces every one of them except the
  four of the 16-accession case with fitted parameters, and there only the capped `[inbreeding]`
  values differ in its parameters file (§2).
- **Version 1 on HG002 chromosomes 19–22**: it removes 204 false heterozygous SNP calls against 16
  true at 30x (version 2: 192 / 7), and 105 against 9 at ~10x (version 2: 89 / 9) (§3).
- **Version 1 on 63 tomato accessions** removes 1,464 records against version 2's 961 with
  `--defaults`, 22 of them with five or more homozygous carriers against 2. **At ~3x with parameters
  estimated, 85 of the 312 records it adds have five or more homozygous carriers**, which is the case
  version 2 was built for. No truth; the owner should weigh it (§4).
- **The cap on 63 tomato accessions**: 94 genotypes change at full depth and 590 at ~3x, nearly all
  toward heterozygous; homozygous-variant calls beside reference reads fall from 47,080 to 47,041 and
  from 13,003 to 12,795 (§5).
- **Cost**: instructions within a thousandth of `combined-next` on every run (§6).

## 1. What the branch holds

Four commits on top of `combined-next`:

| commit | what it does | changes output? |
|---|---|---|
| `155ed1f1` | **Shared-difference rule, version 1.** A record the hidden-duplication filter flags counts as *no call* when the rule asks whether a neighbouring difference is called. The switch `PVC_FOREIGN_FLAGGED_CALLED` is removed: version 1 is the only behaviour. Spec `hidden_paralog_filter.md` §12. psp 1.2 is still refused. | yes: records removed |
| `cdb0aa1e` | **Decision log** (cherry-pick of `model-layer1`'s 4ea86769): `--explain-loci` prints each genotype's prior and posterior beside its likelihood. | no VCF change |
| `087a8685` | **Fitted inbreeding capped at 0.99**, as `calling_priors.md` §7 and `calling_prerequisites.md` A2 require. | yes: genotypes |
| `b9e27e68` | **Allele-balance step labelled interim** in `calling_quality.md` §6.2 and §7, with the test that decides whether it stays. | spec only |

Plus this report.

**Why the switch is removed rather than kept.** The owner prefers optimised defaults over options,
and the choice it offered has been measured (§3). Keeping it would leave one more code path that no
run exercises. `PVC_FOREIGN_GATE`, which sets the rule's gate or turns it off, stays as an experiment
switch.

**Where the cap sits, and what the parameters file shows.** The fit measures each sample's
*homozygote excess*: how much less heterozygous the sample is than the cohort's allele frequencies
predict. `fitted_inbreeding_of` (`src/parameter_estimation/joint/fit/inbreeding.rs`) turns that
excess into the inbreeding coefficient that calling uses, and the cap is applied there: any excess
above 0.99 becomes a coefficient of exactly 0.99. Both `estimate-parameters` and
`call-from-alignments` go through it. **The parameters file shows both numbers**: `[inbreeding]` holds
the capped coefficient, which calling reads, and the fit's `homozygote_excess` rows keep the uncapped
measurement. An excess of exactly 1, which before was left out (so the sample fell to the default of
0), is now capped to 0.99. A coefficient the user supplies is not capped, as the spec says.

The clamp existed once: it was deleted in 373bd37d (2026-09-11) along with the runs-of-homozygosity
estimator it lived in, and the homozygote excess that replaced it reached calling uncapped.

## 2. Tests

- `cargo test --lib --tests` (test profile, no `--release`): **5,475 library tests passed, 11
  ignored; every integration test passed.** No cross-platform digest moved, so none was re-recorded.
- `cargo clippy --lib --tests`: **clean** (the only warnings are two unused functions in the vendored
  `noodles-cram`).
- Tests changed: the rule's tests already built `RecordPlaces` as version 1, so they lose only the
  removed field; `a_neighbour_the_hidden_duplication_filter_flags_is_no_call` and
  `a_flank_record_counts_only_where_its_window_record_is_flagged` pin version 1. For the cap,
  `an_excess_above_the_cap_becomes_the_cap_and_one_below_it_is_kept` replaces the test that an
  excess of 1 is left out, and the joint fit's Newton-step test now checks the excess itself near 1
  and the coefficient at the cap.

### The oracle (`scripts/code_quality_oracle.sh --identity`)

Its baseline is main's, and `combined-next` already differs from it at 39 of 66 checksums (psp format
1.3, fix A, the step, the rule). So the oracle was run three times, each from a release build: on
`combined-next`, on the candidate, and on `combined-next` with `PVC_FOREIGN_FLAGGED_CALLED=0`, which
is version 1 through the old switch.

**Candidate against `combined-next`: 8 of 66 checksums move, in 3 cases.**

| case | outputs that move | explained by |
|---|---|---|
| tomato16 (16 accessions, 100 kb, parameters estimated) | `parameters.toml`, both calling routes' VCF, the refined VCF | the cap |
| tomato1 (one accession, 8 Mb, `--defaults`) | the VCF | version 1 |
| tomato315 (315 samples at ~3x, 30 kb, `--defaults`) | both routes' VCF, the refined VCF | version 1 |

Every psp, both catalogs, every window-coverage file, HG002 at ~290x, tomato3x and tomato63 are
unchanged.

**The split is exact.** `combined-next` with the switch at 0 reproduces the candidate on every
checksum except the four tomato16 outputs, so tomato1 and tomato315 move by version 1 and nothing
else. In tomato16 the only lines of `parameters.toml` that move are 13 of 16 samples' `[inbreeding]`
values, from 0.9904–0.99999999 to 0.99; the `homozygote_excess` rows are unchanged. That moves 3
genotypes and 5 QUAL values in its VCF (two `1/1` become `0/1`, one `4/4` becomes `3/3`); no record
is added or lost. tomato1 loses 107 of 17,675 records and nothing else changes but the phase
orientation of 21 genotypes, since a removed record no longer anchors read-backed phase. tomato315
loses 1 of 767 records; its refined VCF then changes 902 genotypes, because refinement builds its
templates from the records around it.

The decision-log commit moves no checksum; the oracle does not run `--explain-loci`.

## 3. Shared-difference rule, version 1 against version 2: HG002 chromosomes 19–22

**The rule** removes a heterozygous call when two or more of its variant read pairs share a
difference from the reference at a position where pvc calls no variant, at a record whose
`PARALOG_POST` (the hidden-duplication filter's probability that the record comes from duplicated
sequence) is at least 1 in 1,000. Version 1 and version 2 differ only in whether a record the
hidden-duplication filter flags counts as "called".

**Runs.** The candidate (version 1) and `combined-next` (version 2), each on the reads the
foreign-diff report used: chr19, chr21 and chr22 from the 30x CRAMs of
`tmp/low_share_linkage/data/`, chr20 from `tmp/inputs/chr20/HG002.30x.seed42.bam`, and the four
thinned ~10x BAMs of `tmp/low_share_linkage/thin/10x/` (all in the main checkout).
`call-from-alignments --defaults --call-satellites --hidden-dup-tag`, the default gate, the calling
regions of `tmp/low_share_linkage/fixA/<chrom>/calling.bed`. Calls are labelled as in the
foreign-diff report (§3.2): with the analysis's per-call table `het_calls_rule.parquet`, *true*
where GIAB v4.2.1 has the heterozygote, *false* where it has no variant, inside its confident
regions. Counted: heterozygous SNP calls outside repeat tracts, QUAL at least 1, not flagged by the
hidden-duplication filter.

**False / true heterozygous SNP calls removed by the rule**, four chromosomes together:

| depth | het SNP calls: true / false | version 2 (`combined-next`) | **version 1 (candidate)** | version 1 adds |
|---|---|---|---|---|
| 30x | 141,851 / 865 | 192 / 7 | **204 / 16** | 12 false, 9 true |
| ~10x | 128,817 / 2,148 | 89 / 9 | **105 / 9** | 16 false, 0 true |

- **At 30x version 1 removes 204 of the 865 false heterozygous SNP calls and 16 of 141,851 true
  ones**: 12 more false and 9 more true than version 2.
- **At ~10x it removes 105 of 2,148 false and 9 true**: 16 more false calls, no more true ones.
- This matches the direction of the foreign-diff report's table, built on `foreign-diff` without the
  allele-balance step (version 1 / version 2 at 30x: 213 / 17 and 205 / 8; at ~10x: 127 / 21 and
  112 / 21). Both versions remove fewer calls here at ~10x, about 20 false and 12 true fewer. That
  fits the synthesis's open question C: the step writes more calls at a copy's other differences,
  which leaves the rule fewer uncalled shared differences. It was not checked further here.

**Outside the scored calls.** Every record the rule removes, any type, and how many lie inside the
confident regions (`tmp/low_share_linkage/data/confident.bed`):

| depth | version 2: removed, inside / outside | version 1: removed, inside / outside |
|---|---|---|
| 30x | 3,211: 234 / 2,977 | 3,977: 264 / 3,713 |
| ~10x | 2,304: 130 / 2,174 | 3,552: 147 / 3,405 |

Version 1 removes 766 more records at 30x and 1,248 more at ~10x, nearly all outside the confident
regions, where nothing here can score them.

## 4. The tomato cohort with the rule's version 1

**Runs.** 63 tomato accessions over the 80 benchmark regions (8 Mb), psps written once by the
candidate (the psps of both builds are identical, §2), then `call-from-psps --hidden-dup-tag` with
each build. Two depths: the CRAMs as they are (about 11 reads a sample at a called record), and the
same accessions thinned to about 3x (the allele-balance step's `in_x3` BAMs, copied from
`../pop_var_caller-ab-step/tmp/ab/tomato/`). With `--defaults`, as the foreign-diff report ran it, and
with parameters estimated by each build from the same psps. No truth: what follows is what the
removed records look like. A *homozygous carrier* is an accession called homozygous for the
alternative; in these inbred lines a real variant is mostly homozygous. `MQDIFF` is the variant reads'
mean mapping quality minus the reference reads'; strongly negative means the variant reads map
worse, the profile of reads placed from elsewhere.

**Records the rule removes**, of those the hidden-duplication filter does not flag:

| depth, parameters | version 2 (`combined-next`) | version 1 | with 5 or more homozygous carriers: v2 / v1 | candidate (version 1 and the cap) |
|---|---|---|---|---|
| full, `--defaults` | 961 of 186,116 | **1,464** | 2 / **22** | 1,464 (the cap has no effect at `--defaults`) |
| full, estimated | 538 of 180,627 | **887** | 10 / **33** | 886, 33 |
| ~3x, estimated | 465 of 162,585 | **777** | 19 / **104** | 818, 113 |

Version 1 with parameters estimated is `combined-next` run with `PVC_FOREIGN_FLAGGED_CALLED=0`, so the
cap does not enter; the candidate's last column adds it (at ~3x the cap calls more heterozygotes,
§5, and so gives the rule more records to judge).

The `--defaults` row reproduces the foreign-diff report's (§3.2, built without the allele-balance
step): 924 and 1,407 records, 2 and 22 with five or more homozygous carriers.

**What version 1 adds.** The records version 1 removes and version 2 keeps (version 2 removes none
that version 1 keeps):

| depth, parameters | records | median heterozygous / homozygous carriers | no homozygous carrier | 5 or more homozygous carriers | median `MQDIFF` |
|---|---|---|---|---|---|
| full, `--defaults` | 503 | 2 / 0 | 398 | 20 | −2.4 |
| full, estimated | 349 | 1 / 0 | 211 | 23 | −1.0 |
| ~3x, estimated | 312 | 1 / 2 | 92 | 85 | −0.5 |

For comparison, the records both versions remove have a median `MQDIFF` of −11.3 (full depth,
`--defaults`), and the records kept 0.0.

- **At full depth most of what version 1 adds looks like version 2's removals**: no homozygous
  carrier in 398 of 503 with `--defaults`, 211 of 349 with parameters estimated. But its reads map
  only a little worse than the reference reads (median `MQDIFF` −2.4 and −1.0, against −11.3 for what
  both remove).
- **At ~3x, with parameters estimated, it does not.** 85 of its 312 records have five or more
  homozygous carriers and only 92 have none; the median is 1 heterozygous and 2 homozygous carriers.
  That is the case version 2 was built for: records that inbred lines carry homozygous, removed
  because the hidden-duplication filter flagged their neighbours. Nothing here says whether they are
  real.
- The synthesis read the same choice off HG002 and the simulation, where version 1 is better or level
  (§3; simulation report). This tomato-at-3x result points the other way, without truth. The owner's
  decision 1 in the synthesis should weigh it.

## 5. The cap's effect on 63 tomato accessions

**Runs.** The same psps and parameters files as §4. The fitted homozygote excess exceeds 0.99 in 8 of
63 accessions at full depth (up to 0.9933) and in 29 at ~3x (up to 0.999995). The candidate's
parameters files differ from `combined-next`'s in exactly those 8 and 29 `[inbreeding]` values, now
0.99, and nowhere else. To isolate the cap, the candidate is compared with `combined-next` run with
`PVC_FOREIGN_FLAGGED_CALLED=0` (version 1 through the old switch, uncapped); the last column is the
candidate against `combined-next` as it is, which adds version 1's removals.

*Genotype changes are counted at records both runs write, PASS only, phase order ignored (`0|1`
equals `1|0`).* A homozygous-variant call beside reference reads is a `1/1` at a biallelic record
whose reference read count is at least 1.

| | full depth | ~3x |
|---|---|---|
| genotypes changed | **94** | **590** |
| … homozygous variant → heterozygous | 56 | 392 |
| … homozygous reference → heterozygous | 28 | 179 |
| … homozygous variant → homozygous reference | 9 | 14 |
| … heterozygous or reference → homozygous variant | 1 | 4 |
| records added / removed | 15 / 1 | 104 / 31 |
| `1/1` calls beside reference reads | 47,080 → **47,041** | 13,003 → **12,795** |
| … of which on 1–3 variant reads | 2,850 → 2,827 | 4,983 → 4,816 |
| heterozygous calls | 78,998 → 79,148 | 46,482 → 47,200 |
| candidate against `combined-next` as is: records added / removed | 13 / 348 | 85 / 324 |

- **The cap moves genotypes toward heterozygous, as a weaker prior should.** At ~3x, 392 homozygous
  variant calls become heterozygous and 179 homozygous reference calls become heterozygous, of about
  1.1 million carrier calls. Homozygous-variant calls beside reference reads fall by 208 (1.6 in 100).
- **It creates almost no homozygous call**: 1 at full depth, 4 at ~3x.
- The model agent's check of the cap alone, on `fixA-main` and another set of psps, found 105 and
  647 genotypes changed (counting phase order), `1/1` beside reference reads 47,226 → 47,189 and
  13,168 → 12,962, records +15 / −2 and +130 / −16 (`tmp/cross_review/probability model.md` §5).
  The same comparison here, counting phase order as that script does, gives 103 and 603.

## 6. Cost

Instructions retired (macOS `/usr/bin/time -l`), which hardly move with machine load; the laptop was
shared with other agents' work (load average 7 to 8), so wall times are given only as a check.

| run | `combined-next` | candidate | change |
|---|---|---|---|
| HG002 chr19–22, 30x: instructions, four runs summed | 7.3366 × 10¹² | 7.3383 × 10¹² | +2 in 10,000 |
| … largest peak memory footprint of the four | 176.5 MB | 161.7 MB | noise: chr21 alone differs by 15 MB, the other three by 5 MB or less |
| HG002 chr19–22, ~10x: instructions | 2.7214 × 10¹² | 2.7217 × 10¹² | +1 in 10,000 |
| … largest peak memory footprint | 139.2 MB | 139.4 MB | |
| tomato 63, full depth, `estimate-parameters` | 1.13978 × 10¹⁴, 242 MB | 1.13983 × 10¹⁴, 242 MB | +4 in 100,000 |
| tomato 63, ~3x, `estimate-parameters` | 6.5162 × 10¹³, 215 MB | 6.5161 × 10¹³, 214 MB | level |
| tomato 63, full depth, `call-from-psps`, estimated | 2.9337 × 10¹², 345 MB | 2.9319 × 10¹², 354 MB | −6 in 10,000 |
| tomato 63, ~3x, `call-from-psps`, estimated | 1.7728 × 10¹², 302 MB | 1.7741 × 10¹², 306 MB | +7 in 10,000 |

Nothing in the four commits adds work in a loop: version 1 drops a field and a branch, and the cap is
one comparison per sample. The differences are within a thousandth.

## 7. Files

Under the worktree's `tmp/` (not committed): `bin/pvc_cand`, `bin/pvc_base` (release builds of the
candidate and of `combined-next`); `hg/run.sh`, `hg/eval.py` (§3); `tom/psps.sh`, `tom/run.sh`,
`tom/tomcmp.py`, `tom/removed_profile.py` (§4, §5); `vcfcmp.py` and `cq_base/`, `cq_cand/`,
`cq_base_v1/` (the oracle runs of §2).
