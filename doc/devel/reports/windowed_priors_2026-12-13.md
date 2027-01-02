# Windowed inbreeding on principled: merge, checks and laptop measurements (2026-12-13)

This report covers step 1 of `doc/devel/handoff_2026-12-12_windowed_priors.md`, and the work the
owner approved after it (items a–d): the windowed inbreeding (branch `windowed-f`) merged into
principled on branch `windowed-priors`, the tests and the identity check, the meeting points of the
handoff's §3, and a re-measurement on the laptop. Nothing ran on rick. Nothing is pushed or merged
into main.

Branch `windowed-priors`, laptop worktree `../pop_var_caller-windowed-priors`:

| commit | what |
|---|---|
| bf9743d8 | merge of `windowed-f` into principled |
| 07824958 | test: every calling route takes the segments' coefficient |
| 1bb062d3 | parameters file format 13, spec notes |
| 369f69a6 | comparison with each sample's genetic groups, behind a switch, off by default |

## 1. The merge

One file conflicted: `src/parameter_estimation/joint/fit.rs`, where both branches had changed the
same re-export line. The resolution keeps both names
(`fitted_inbreeding_of`, `fitted_inbreeding_with_groups`).

One test then failed. The first-pass parity test compared the first pass's allele frequency with the
frequency calling uses; principled's calling now uses the exact posterior, which gives a slightly
different frequency (2.3209 against 2.3177 allele copies in the test). The first pass deliberately
keeps the frequency loop, so the test now compares it with calling run in loop mode
(`first_pass.rs`).

**Tests:** the whole suite passes (`cargo test --lib --tests`, in the container).

**Identity check:** `scripts/code_quality_oracle.sh --identity` against a baseline recorded on
principled: every output byte-identical with the feature off.

## 2. The §3 meeting points

| | point | what was done | recommendation |
|---|---|---|---|
| 1 | first pass keeps the frequency loop | the loop is still in principled (contaminated sites, STRs use it); spec says the first pass runs it whatever calling runs | keep |
| 2 | genetic groups in the first pass | built behind `PVC_AUTOZYGOSITY_FREQUENCIES=groups`, off; measured in §4 | leave off; the tomato numbers show no gain |
| 3 | every exact-posterior route reads the segments | all routes read `inbreeding_coefficient_by_row`, filled at the one place the merge patches; new test covers 2 and 3 alleles × whole cohort and two groups × exact posterior and loop | done |
| 4 | parameters file format | format 13 for the `[autozygosity]` section; a format-12 file with the section is refused; six cross-platform md5s re-pinned | done |
| 5 | one-sample rule | `judge_sample` and its test kept unchanged | keep |
| 6 | default | — | keep off until rick's accuracy suite has run it |

## 3. Laptop measurements

All runs on the laptop, one at a time, 6 threads. "Segments" means the windowed inbreeding on
(`estimate-and-call`); "base" means the per-sample coefficient as in principled. Every figure is from
the binary of 369f69a6.

### 3.1 Which samples are trusted

A sample is stopped when its segments are not trustworthy: more than 5 expected switches a megabase,
or fewer than 0.75 of sites decided.

| cohort | contamination | stopped |
|---|---|---|
| tomato1, about 3x | not fitted | SRS3394697 (25.9 switches/Mb), SRS3394709 (45.7) |
| tomato1, about 3x | fitted | SRS3394697 |
| tomato1, full depth | not fitted | SRS3394697 (29.4), SRS3394709 |
| tomato1, full depth | fitted | SRS3394697 |
| tomato2 | not fitted | SRS1839242, SRS1839272 |
| tomato2 | fitted | SRS1839242 |
| HG002 chr20, 10x and 30x | — | none; judged not inbred |
| simulation | — | none; 10 of 10 outbred samples judged not inbred |

**SRS3394709, the sample that blocked windowed-f-en2:** with each read group's contamination fitted
it gets 2.77 switches a megabase and 0.979 of sites decided, and is trusted (windowed-f: 2.6). The
fit finds 2 of its 61 read groups contaminated, the largest at 0.015. Without contamination it is
stopped, as on windowed-f-en2.

### 3.2 tomato1 at about 3x, scored against full depth

Truth is the full-depth run with every coefficient at 0; stopped samples are left out.

| | runs | true hets found, base → segments | hom-alt called het | 0/0 called het |
|---|---|---|---|---|
| contamination not fitted | 61 | 24,468 → 27,370 (+2,902) | 383 → 466 | 299 → 374 |
| contamination fitted | 62 | 24,888 → 27,890 (+3,002) | 522 → 752 | 291 → 361 |

So segments find about 2,900–3,000 more true heterozygotes for 158 (not fitted) to 300 (fitted)
more false ones. windowed-f measured +3,311 for +224.

### 3.3 tomato2, contamination fitted

Counts of heterozygous calls inside the samples' known homozygous and heterozygous blocks.

| | base | segments |
|---|---|---|
| SRS1839220 + SRS1839258, hom blocks | 2,701 | 64 |
| 58 samples, hom blocks | 8,801 | 4,109 |
| SRS1839250, het blocks | 17,138 | 15,729 |
| 58 samples, het blocks | 71,408 | 69,910 |
| outside blocks | 185,083 | 175,898 |

Segments remove more than half the heterozygous calls in homozygous blocks and lose 2% of them in
heterozygous blocks.

### 3.4 HG002 chr20

Not inbred at 10x and at 30x; the segments run writes the same VCF as base (0 differing lines out of
113,000 and 121,000 records).

### 3.5 Simulation

windowed-f's simulated cohorts (10 and 50 samples; 3x, 10x, 30x). The fit found one genetic group in
every case. Third column: true segments given to the caller.

True heterozygotes found inside inbred samples' non-autozygous blocks, of 77,952 (50 samples) and
17,450 (10 samples):

| cohort, depth | base | segments | true segments |
|---|---|---|---|
| 50, 3x | 25,441 | 39,285 | 39,416 |
| 50, 10x | 43,558 | 44,876 | 44,883 |
| 50, 30x | 67,411 | 67,424 | 67,424 |
| 10, 3x | 5,402 | 7,550 | 7,607 |
| 10, 10x | 13,894 | 14,338 | 14,338 |

Other classes at 50 samples, 3x:

| | base | segments | true segments |
|---|---|---|---|
| hybrid samples, true hets found (of 27,366) | 14,985 | 16,721 | 16,824 |
| mixed samples, true hets found (of 21,870) | 11,409 | 13,186 | 13,301 |
| outbred samples, true hets found (of 43,803) | 26,605 | 26,738 | 26,740 |
| hybrids' autozygous blocks, false hets | 371 | 13 | 12 |
| inbred samples' blocks, false hets | 2,027 | 4,313 | 4,345 |

The estimated segments recover 99.7% of what the true segments recover at 3x. Outbred samples no
longer lose heterozygotes (windowed-f lost 847 at this point). With every coefficient at 0, the same
blocks give 48,626 true hets, at the cost of 19,897 false hets in autozygous regions.

The full table is in the worktree, `tmp/measure/sim_table.md`.

### 3.6 Genetic-group frequencies (the switch of meeting point 2)

tomato1 splits into 3 groups and tomato2 into 2; the simulation into 1, so the switch was not
tested there.

- tomato1 at 3x, same 61 runs: true hets 27,762 → 28,075 (+313) for hom-alt called het 743 → 854
  and 0/0 called het 351 → 408.
- It stops one more sample (SRS3394705 at 3x, SRS3394701 at full depth) and judges SRS3394640 not
  inbred.
- tomato2: outside blocks 176,739 against 175,898 for whole-cohort frequencies; blocks about the
  same.

So, on tomato, group frequencies cost about as many false heterozygotes as they gain true ones, and
stop more samples. A cohort with strongly separated groups (rick's structsim) is where they could
help; that needs a run on rick.

### 3.7 Cost

| case | calling wall time, base → segments | peak memory |
|---|---|---|
| tomato1 3x | 45 → 164 s | 0.45–0.52 GB → 0.8–1.1 GB |
| tomato1 full depth | 42 → 121 s | |
| tomato2 | 71 → 283 s | |
| HG002 chr20 30x | 12.6 → 25.2 s | |

The first pass and the model fit cost 2.6–4.0 times calling's wall time on these small regions.

## 4. rick: the structured cohort (owner's go-ahead 2026-12-13)

The cohort of `benchmarks/cohort_groups/structured_sim/`: 48 samples in three groups (24, 16 and 10)
over 3 Mb of SL4.0ch01, at F_ST 0, 0.05 and 0.25, depths 3x, 10x and 30x, and a 10-sample subset.
Classes:

- inbred lines (`inb`), F drawn 0.95 to 0.99 in 1 Mb segments;
- outbred (`out`);
- admixed outbred (`adm`);
- contaminated (`con`): inbred lines whose library holds 2–5% of another sample's reads.

Arms: main (165dbe91) and principled (430dccfa) at their defaults, run overnight by
principled-ma's script; principled with segments; and principled with segments and group
frequencies. The two segments arms reuse principled's reads, psps and fits, which this branch does
not change. Those fits declare no sequencing batches, so **contamination is not fitted**: the
condition under which tomato1 stopped SRS3394709.

**Decisions:** no sample was judged untrustworthy. Of the 48, 22 to 24 were judged not inbred and
24 to 26 got segments.

The 48-sample cohort at 3x: true heterozygotes found, and false heterozygotes (hom-alt or ref called
het), principled → segments.

| F_ST | class | true hets | found | false hets |
|---|---|---|---|---|
| 0 | inbred | 3,072 | 1,914 → 2,144 | 123 → 226 |
| 0 | outbred | 29,382 | 20,087 → 20,335 | 1,699 → 1,930 |
| 0 | contaminated | 0 | — | 764 → 1,403 |
| 0.25 | inbred | 440 | 241 → 295 | 18 → 43 |
| 0.25 | outbred | 22,282 | 15,007 → 15,221 | 1,178 → 1,350 |
| 0.25 | contaminated | 586 | 345 → 399 | 562 → 1,060 |

So at 3x, without contamination fitted, segments gain about one true heterozygote for each false one
in inbred and outbred samples (F_ST 0: +478 true, +334 false). In contaminated samples the false
ones nearly double (+639 at F_ST 0, +498 at F_ST 0.25). At 10x the changes shrink to a few dozen,
except in contaminated samples (1,072 → 1,272 false at F_ST 0). At 30x the arms are within a few
calls of each other.

Outbred samples change too, although every one is judged not inbred. The cause is that the
not-inbred state calls at inbreeding 0, where principled uses each sample's fitted coefficient.

**Group frequencies** change almost nothing. The fit found 2 groups at F_ST 0.05 and 3 at 0.25 in
the 48-sample cohort (1 in every 10-sample cohort). Across those six cases the group arm differs from
the cohort arm by at most 3 true heterozygotes. The one larger difference is worse: contaminated
samples at F_ST 0.25, 10x, 885 → 1,114 false heterozygotes. **Recommendation: drop the group switch.**
Neither tomato nor a cohort with F_ST 0.25 between groups shows a gain.

The full table, every case and both cohort sizes: worktree `tmp/rick/structsim_table.md`, made by
`scripts/windowed_f/structsim_table.sh`.

**A bug this found, fixed in ac87dc94:** run on a format-12 parameters file (fitted by an older
build), the step wrote `[autozygosity]` and left `format_version = 12`, and the next read refused the
file. The step now raises the version to 13, and the parameters fingerprint leaves the version
out. The binary on rick predates the fix, so the script raises the copied fits' version itself.

## 4b. rick: the accuracy suite with segments on (2026-12-13)

Base: principled-ma's run of 430dccfa. Only the fitted arm (`pvc (fitted)`) can change. Results:
`~/pop_var_caller-windowed-priors/benchmark_results/pvc/369f69a6/results.tsv` on rick.

- **Human chromosome 20 and the human panel:** no accuracy figure changes. Only time and memory
  differ.
- **Trio and tandem repeats:** changes only at 5x, all small gains (trio SNP Mendelian errors 66 → 54;
  HG004 SNP false 28 → 24, missed 89 → 83).
- **Simulated inbreeding (`inbreeding_sim`): worse in every inbred group at every depth below 30x.**

That benchmark has 50 samples, 10 each at F = 0, 0.25, 0.5, 0.75 and 1. Its inbreeding **acts site by
site, with no runs of homozygosity** (the benchmark's own description). The segment model finds no
runs in the F = 0.25, 0.5 and 0.75 samples, judges all 30 not inbred, and calls them at
inbreeding 0. Principled called them at their fitted coefficient. The F = 1 samples get segments
(coefficient 0.99) and do not change.

Homozygotes called heterozygous, principled → segments:

| depth | F 0 | F 0.25 | F 0.5 | F 0.75 | F 1 |
|---|---|---|---|---|---|
| 3x | 1,081 → 1,147 | 484 → 1,889 | 39 → 2,572 | 35 → 3,291 | 20 → 18 |
| 5x | 375 → 399 | 156 → 677 | 46 → 915 | 54 → 1,234 | 15 → 15 |
| 10x | 63 → 65 | 41 → 67 | 29 → 80 | 34 → 118 | 3 → 3 |
| 15x | 21 → 21 | 13 → 19 | 8 → 27 | 4 → 40 | 0 → 0 |
| 30x | 5 → 5 | 0 → 7 | 0 → 3 | 1 → 8 | 0 → 0 |

Fewer true heterozygotes are called homozygous (3x, all samples: 13,211 → 10,854), but less than
the other error grows: at 3x the two errors together go from 14,870 to 19,771. The segments arm's
calls for these 30 samples match `pvc (defaults)`, which takes F = 0 for every sample (3x, F 0.75:
3,291 against 3,321 homozygotes called het).

**This is the design doing what spec §3.6 says** ("not inbred: no segments, coefficient 0
everywhere"; §1: the fitted coefficient "is not read anywhere on this path, not even for a sample the
step finds not inbred"). The simulation is unrealistic for selfing or sib-mating, which make runs.
But excess homozygosity that acts site by site is real: a sample from a structured population, scored
against the whole cohort's frequencies, shows it (the Wahlund effect). The fitted coefficient
absorbed that; the not-inbred state throws it away. The outbred samples' changes in the structured
cohort (§4) have the same cause.

**Fixed in 49181a75 (owner's decision, 2026-12-13):** a sample judged not inbred is called at its
fitted genome-wide coefficient, as principled did before the merge, instead of at 0. Samples with
segments are unchanged; their non-autozygous state stays at 0. Checked: in the cross-platform
fixtures, where every sample is found not inbred, the VCF records are byte-identical to a run with
the step off; the oracle's records do not change.

**What this does to the other rick results.** They were made before the fix. In them, every
sample judged not inbred was called at 0:
- the trio and the human panel and chromosome 20 (every sample not inbred): after the fix their
  calls are the base's exactly, so the small 5x gains in the trio (above) go too;
- the structured cohort (§4): its outbred samples' changes (+248 true, +231 false heterozygotes
  at F_ST 0, 3x) go; the inbred and contaminated samples, which have segments, are unchanged;
- the STR simulation, the whole genome and the structured cohort with contamination fitted, still
  running on the old binary, measure the same thing and need the same reading.

## 4c. rick: the structured cohort with contamination fitted, after the fix (2026-12-13)

Binary 40f57f73 (49181a75's fix: a sample found not inbred is called at its fitted coefficient).
Each case refitted with every sample in one sequencing batch (`--sequencing-batches`, started from
principled's fit), then called with the step off (base) and on (segments), samples the rule calls
untrustworthy called as not inbred (none were). Script `scripts/windowed_f/rick_rerun_fix.sh` →
`structsim_contam.sh`; results `~/pop_var_caller-principled-wp/tmp/structsim_contam/` on rick.
18 cases, none failed.

The 48-sample cohort. True heterozygotes found and false heterozygotes (hom-alt or ref called het),
base → segments, both with contamination fitted:

| F_ST | depth | inbred: found | inbred: false | outbred: found | outbred: false | contaminated: false |
|---|---|---|---|---|---|---|
| 0 | 3x | 1,923 → 2,151 | 165 → 265 | 20,081 → 20,080 | 1,737 → 1,734 | 590 → 197 |
| 0 | 10x | 2,992 → 3,004 | 27 → 28 | 28,590 → 28,590 | 104 → 103 | 141 → 38 |
| 0.05 | 3x | 510 → 638 | 55 → 109 | 19,241 → 19,251 | 1,716 → 1,716 | 507 → 172 |
| 0.05 | 10x | 950 → 954 | 18 → 8 | 27,447 → 27,447 | 86 → 84 | 87 → 31 |
| 0.25 | 3x | 243 → 295 | 71 → 96 | 15,064 → 15,076 | 1,268 → 1,274 | 430 → 222 |
| 0.25 | 10x | 420 → 426 | 21 → 20 | 21,668 → 21,667 | 98 → 98 | 131 → 62 |

At 30x every class is within 4 calls of the base, except contaminated false heterozygotes (17 → 8
at F_ST 0, 14 → 6 at 0.05, 11 → 7 at 0.25). Admixed samples change by at most 6 calls anywhere.

What this shows:

- **With contamination fitted, segments cut the contaminated samples' false heterozygotes** to a
  third or half (590 → 197 at F_ST 0, 3x). Without it (§4) they nearly doubled (764 → 1,403). The
  contamination fit is what made segments safe for these samples, as it was for SRS3394709.
- **Inbred samples at 3x gain about two true heterozygotes per false one** (F_ST 0: +228 true,
  +100 false; 0.05: +128, +54; 0.25: +52, +25). At 10x the changes are a dozen calls or fewer.
- **Outbred and admixed samples are unchanged** within a dozen calls: after the fix they are called
  at their fitted coefficient, like the base. Before it (§4) the outbred samples moved by +248 true
  and +231 false heterozygotes at F_ST 0, 3x.

Fitting contamination itself (base without it, §4, against base with it, here) raises the inbred
samples' false heterozygotes at 3x (123 → 165 at F_ST 0, 18 → 71 at 0.25) and lowers the
contaminated ones' (764 → 590). That is the contamination fit's effect, not the step's.

## 4d. rick: the inbreeding simulation after the fix (2026-12-14)

Binary 40f57f73, `run_suite.sh --only inbreeding_sim --caller pvc --threads 8`, with
`PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred` as in §4b. Results
`~/pop_var_caller-principled-wp/benchmark_results/pvc/49181a75/` on rick. Every depth (3x, 5x,
10x, 15x, 30x) was called and scored afresh; the run's exit status 2 and its 252 failed steps are
the input-fingerprint refusals of the simulated reads and alignments, which were copied from
another worktree and are reused as they stand.

**The `pvc (fitted)` arm matches principled before the merge (430dccfa) exactly**, at every depth
and in every F class: homozygotes called heterozygous, heterozygotes called homozygous, false
variant genotypes and non-reference concordance are the same numbers (3x, all samples: 1,659,
13,211, 115 and 0.84616 in both). The F 0.25–0.75 samples, found not inbred, are now called at
their fitted coefficient, as principled called them; the harm of §4b (1,659 → 8,917 homozygotes
called heterozygous at 3x) is gone. The F 1.00 samples, which have segments, also give the same
numbers.

**Without `PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred` the run does not call at all.** A first
rerun with the default stopped at 3x before calling: all 20 of the F 0.5 and F 0.75 samples were
judged untrustworthy (19 to 30 state switches a megabase, 0.40 to 0.61 of their sites decided),
because inbreeding planted site by site has no runs for the segment model to find. The default
stops the run when any sample is untrustworthy; the suite then skipped the other depths. Whether
that default should instead call such samples at their fitted coefficient and list them in the
log is an open decision (§5).

## 5. What is left before merging into principled

1. Done: the accuracy suite (§4b), the structured cohort with contamination fitted (§4c) and the
   inbreeding simulation after the fix (§4d). The whole genome and the STR simulation were stopped
   on the old binary and not rerun; after the fix their samples, all found not inbred, are called
   as the base calls them.
2. Done (owner, 2026-12-14): an untrustworthy sample is called at its fitted coefficient and named
   in the log, instead of stopping the run (§4d); `PVC_AUTOZYGOSITY_UNTRUSTWORTHY` is gone.
3. Done (owner, 2026-12-14): the genetic-group frequency switch (`PVC_AUTOZYGOSITY_FREQUENCIES`)
   is dropped (§3.6, §4); the first pass always compares each sample with the cohort.
4. Done (2026-12-14): the step's lines go into the run's log; one command writes one log.
5. Then the windowed spectrum: R5–R7 running on rick, then R8, R9 and items A–F of the handoff.

## Scripts

- `scripts/windowed_f/queue_principled.sh` — the measurement driver for this report.
- `scripts/windowed_f/decision_principled.py` — recomputes each sample's decision from the
  `[autozygosity]` rows.
- `scripts/windowed_f/true_segments.py` — sample line now carries the outcome field of the
  segments file.
