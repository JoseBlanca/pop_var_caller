# Accuracy improvements in progress: one section per branch (status on 2026-12-07)

This document lists every line of work currently open to close pvc's accuracy gap to DeepVariant.
For each it says which problem it addresses, what was changed, how far it has got, which checks
have been run with their results, and what is still open. It is a snapshot: the branches keep
moving, and each section names the report where the full evidence lives.

## How to read the numbers

- **HG002** is the GIAB human reference sample, scored against the GIAB v4.2.1 truth set. It is one
  outbred sample, so it says nothing about cohorts or inbreeding. **chr20** means chromosome 20
  only; **whole genome** means chromosomes 1 to 22.
- **Depth** (3x, 10x, 30x) is the average number of reads covering a position. Lower depths are
  made by randomly thinning the 30x reads.
- **Missed at equal false calls.** Two builds are compared at the same number of false SNP calls,
  by moving each build's quality threshold until both make that many. The build that then misses
  fewer true SNPs extracts more signal. Unless a section says otherwise, the reference counts are
  candidate-main's: 138 false SNPs at 30x, 820 at 10x and 4,686 at 3x on chr20.
- **Gap to DeepVariant.** The extra true SNPs pvc misses, on the whole genome at 10x, when held to
  DeepVariant's own number of false calls (33,035).
- **Tomato.** The 63 tomato accessions of the project's test cohort, over 80 regions, at full depth
  (about 11x) and thinned to about 3x. There is no truth set. The owner's introgression blocks
  (from the tomato25 analysis) serve as partial truth: inside a **homozygous block** a plant should
  carry almost no heterozygous calls, inside a **heterozygous block** it should carry many.
  Following the owner, where tomato and the simulations disagree, the simulations decide.
- **Checks on rick.** The project's benchmark suite on the Linux machine: the whole genome, the
  GIAB trio (three samples, 452 kb), the GIAB tandem-repeat regions (HG002, 6.1 Mb, 5x to 300x),
  simulated STRs, the depth series with an inbreeding simulation, and tomato speed and agreement.

## How the branches fit together

Each branch below is built on the one before it, so the later ones contain the earlier ones:

```
main
 └─ candidate-main      the fixes the owner has approved for main
     └─ error-model     correction of the read-error model (steps 1-3, misread after runs)
         └─ em-next     candidate-main + error-model, merged
             └─ lowdepth-gt     the parameter fit weighs each read by its quality
                 ├─ mate-overlap   two overlapping mates count as one fragment
                 └─ noisy-hq       error-prone sites fitted on good-quality reads
error-model
 └─ stray-reads         reads from another genome, modelled in calling
candidate-main
 └─ windowed-f          inbreeding estimated along the genome, not one value per sample
```

## Summary

| Branch | What it does | Status | Next step |
|---|---|---|---|
| candidate-main | fix A, allele-balance step, shared-difference rule, inbreeding cap, decision log, clipped-base rescue | **Owner approved for main**; last four checks running on rick | merge into main when they pass |
| error-model | corrects the read-error model | built; measured on chr20 and tomato | goes forward inside the first batch |
| em-next | candidate-main + error-model | whole genome 10x measured | superseded by the first batch |
| lowdepth-gt | fixes the 3x genotype knife-edge | built; fit does not converge on full-depth tomato | convergence fix being built |
| mate-overlap | overlapping mates counted once | built; chr20 measured | part of the first batch |
| noisy-hq | error-prone sites from good-quality reads | built; mixed result | second batch, judged with stray-reads |
| stray-reads | reads from another genome in the likelihood | built; rates fitted from data | simulation validating it |
| windowed-f | inbreeding along the genome | built; not ready | reliability rule needs more real samples |

**Agreed route (owner, 2026-12-07).** The **first batch** is em-next + lowdepth-gt + its
convergence fix + mate-overlap. It goes to one branch, then rick (whole genome at 3x, 10x and
30x, and every other check), then to the owner for a yes. The **second batch** (noisy-hq,
stray-reads, windowed-f) follows, each on its own evidence.

---

## 1. candidate-main: the fixes approved for main

**Branch** `candidate-main`, head `165dbe91`. **Owner decision:** merge into main once its last
checks show no harm (2026-12-07). Reports: `merge_candidate_2026-12-06.md`,
`softclip_rescue_2026-12-06.md`, `combined_tr_shift_2026-12-06.md`.

**What it contains.**

- **Fix A.** A variant whose supporting reads map clearly worse than the reference reads at the
  same site is charged for it. It targets reads placed at the wrong copy of a duplicated sequence.
- **The allele-balance step.** The allele-balance test (too few variant reads for the genotype)
  no longer penalises a variant seen in only 2 or 3 read fragments across the cohort when every
  carrier is heterozygous. At 2 to 3 fragments the test has too little power to tell a real
  heterozygote from an artefact.
- **The shared-difference rule, version 2.** A heterozygous call is removed when two or more of
  its variant read pairs share a difference from the reference at a position where no variant is
  called, and the site already looks somewhat like a duplication (`PARALOG_POST` ≥ 0.001). Such
  reads come from another copy of the sequence. Version 2 (the owner's choice) counts records the
  hidden-duplication filter flags as calls.
- **The regions fix for that rule.** When pvc calls only inside given regions, a difference the
  reads show outside the regions is unknown, not evidence of another copy.
- **The inbreeding cap.** The fitted inbreeding coefficient is capped at 0.99, as the spec
  requires; the code had lost the cap.
- **The decision log.** `--explain-loci` prints each genotype's prior and posterior. It changes
  no output.
- **The clipped-base rescue.** A read whose variant sits in its soft-clipped end counts as a
  second variant read, when the clipped segment matches the reference except for the variant,
  the allele is also seen in an aligned read of the same sample, and an aligned reference read is
  present. Nothing is realigned.

**Checks done.**

| Check | Result |
|---|---|
| Unit and integration tests | all pass (5,490 library tests) |
| Whole genome 10x | gap to DeepVariant **54,800 → 33,451** without the rescue, **→ 20,114** with it (17,098 with defaults) |
| Whole genome 10x, the rescue alone | 16,168 fewer missed SNPs for 561 more false (parameters estimated); 14,909 for 687 (defaults) |
| Whole genome 30x (without the rescue) | against fix A alone: false SNPs −1,025, missed −1,415 (parameters estimated); −844 / −1,408 (defaults) |
| Trio | within 5 errors of main at every depth |
| Tandem-repeat regions | fewer missed than main at 5x to 30x (from 4 fewer at 5x to 87 fewer at 10x); at 300x 14 to 35 more missed, offset by 10 to 31 fewer false |
| Simulated STRs (without the rescue) | 126 of 144 counts identical to main; none of the rest moves by more than 5 |
| Depth series (without the rescue) | on chr20 at 5x and 10x, against main of November: 129 to 202 fewer false, 93 to 511 fewer missed |
| Tomato (63 accessions) | the shared-difference rule removes 4 in 1,000 calls inside heterozygous introgression windows against 29 in 1,000 in the background |

**Still running on rick:** the simulated STRs, the depth series, tomato and the 30x whole genome,
all with the rescue. The 30x run also answers the owner's open question on the rescue: whether to
use only the clip at the read's start at 30x, where the rescue's trade is weaker (31 true for 9
false SNPs on chr20).

**Open problems:** none blocking. Generating psps takes about 9 in 100 more CPU time with the
rescue; the owner accepted it.

---

## 2. error-model: correcting the read-error model

**Branch** `error-model`, head `faef2b5c`. Reports: `multiplier_verification_2026-12-06.md`,
`error_model_steps_1_2_2026-12-06.md`, `model_audit_2026-12-06.md`,
`error_model_step3_2026-12-06.md`, `error_model_run_misread_2026-12-06.md`.

**The problem.** pvc rescales every read's error probability by one fitted number per read group,
the multiplier. Its formula divided by the geometric mean of the reads' error probabilities where
it needed the arithmetic mean. On HG002 every read was charged about 9 times its real error
(multiplier 6.04, measured truth 0.665). Several rules tuned since then compensated for that
inflation by accident.

**What was changed.**

1. **The multiplier's formula** (arithmetic mean of raw base-quality error), verified on
   simulated reads whose qualities are exact: today's formula gives 4.20 where the right answer
   is 1; the corrected one gives 1.00.
2. **Error-prone sites in the model.** The fit already measured a second class of sites with
   repeated errors; calling now uses it, judged once per site across the cohort.
3. **The fit no longer invents that class on clean data.**
4. **The low-base-quality test off by default.** It duplicated item 2.
5. **Indel errors charged the multiplier again**, reversing an October rule that now worked
   backwards.
6. **The misread after a run.** A read that has just passed a run of identical bases tends to
   read the next base as the run's base (`TGGG` read as `GGGG`). Fitted per read group, by run
   length and base quality.

**Checks done (HG002 chr20, missed SNPs at equal false calls).**

| Build | 30x | 10x | 3x |
|---|---|---|---|
| candidate-main | 547 | 4,527 | 37,919 |
| items 1-2 | 625 | 4,529 | 37,723 |
| items 1-5 | 598 | 4,510 | 37,723 |
| **items 1-6 (branch head)** | **551** | **4,365** | **37,666** |

- **Indels:** no worse at any depth (143 / 1,455 / 6,765 against 150 / 1,488 / 6,811).
- **Tomato, heterozygous calls inside homozygous blocks:** full depth 14,837 (candidate) → 18,025;
  at 3x 7,564 → 9,211. The correction lets stray variant reads win heterozygous calls; see
  stray-reads (section 7).
- **Audit:** every rule tuned while the error was overcharged was listed and switched off in
  turn. The strand test and the allele-balance test and step keep reasons of their own; the
  low-base-quality test did not.
- **Per-quality recalibration** was measured and set aside: even with qualities made exact from
  the truth, it gains at most about 2 in 100 of missed SNPs at 10x. The owner wants to revisit it
  later with about 4 quality buckets.

**Open problems:** the multiplier for `--defaults` (2.0) was chosen for the wrong formula and has
not been re-derived. Calling takes about twice as long.

---

## 3. em-next: candidate-main and error-model merged

**Branch** `em-next`, head `a87b5680`.

**Checks done.**

| Check | Result |
|---|---|
| Tests | all pass (5,580 library tests); no textual conflicts in the merge |
| chr20, missed SNPs at equal false calls, 30x / 10x / 3x | **523 / 4,052** / 50,131 |
| Whole genome 10x, gap to DeepVariant | **20,114 → 11,004** (parameters estimated); 17,098 → 9,250 (defaults) |
| Whole genome 10x, defaults, at pvc's own threshold | 5,732 fewer false SNPs, missed level |
| Whole genome 10x, indels | parameters estimated: 1,498 fewer missed; defaults: 1,736 more missed for 48 fewer false |
| Calling cost | about 2.2 times candidate-main's CPU |

**Open problems.**

- **The 3x knife-edge.** At a site with two variant reads and no reference read, the genotype
  probability sat at almost exactly one half. A tiny shift in the fitted parameters, caused here by
  the rescue, flipped about 10,000 genotypes to heterozygous, the wrong way: the truth is
  heterozygous only 28 times in 100. That explains the 50,131. Fixed on lowdepth-gt (section 4).
- The tomato homozygous blocks, as for error-model.
- **The 30x whole genome** is still running on rick.

**Status:** not for merging as it stands. It continues inside the first batch.

---

## 4. lowdepth-gt: the 3x genotype knife-edge

**Branch** `lowdepth-gt`, head `007f8c1d`. Reports: `lowdepth_genotype_prior_2026-12-07.md`,
`noisy_class_contents_2026-12-07.md`.

**The problem.** For one sample, the genotype prior's ratio of heterozygous to homozygous-variant
comes from the parameter fit. The fit charged every read one flat error rate, so a cluster of
poor-quality bases looked like a heterozygote. It fitted 3.4 to 4.1 heterozygotes per
homozygous-variant site; the GIAB truth at the same positions is 1.85.

**The fix.** The fit now charges each read its own quality, as calling does. The ratio becomes
2.6 to 2.8, and the two-read site's probability of heterozygous falls from 0.50 to 0.41 at 3x, off
the knife-edge.

**Checks done.**

- **Truth measured:** a site with 0 reference and 2 variant reads is heterozygous 28 times in 100
  at 3x and 20 at 10x.
- **chr20, missed SNPs at equal false calls, 3x / 10x / 30x:** 37,108 / 4,026 / 582 with the
  fit's own calibration; 37,111 / 4,014 / 521 with em-next's calibration. Both are better than
  candidate-main (37,919 / 4,527 / 547) except the first at 30x.
- **Why the fit's own calibration loses at 30x:** with reads weighed, the error-prone class shrinks
  to about 650 sites and its rate jumps to 41 times the ordinary one. A diagnosis showed the old
  class was 86 in 100 clusters of poor-quality bases (now handled) and 12 in 100 reads from a
  duplicated copy. What calling needs from the class is its rate (about 16 to 20 times), not its
  size. See noisy-hq (section 6).
- **Tomato:** heterozygous calls inside homozygous blocks fall by 159 at 3x and 67 at full depth.

**Open problem, blocking the first batch:** on tomato at full depth the fit does not converge. All
three starts hit the 200-pass limit and it takes about 4 hours, against 20 minutes before. A fix
is being built.

---

## 5. mate-overlap: overlapping mates counted once

**Branch** `mate-overlap`, head `40f8ba1c`, built on lowdepth-gt. Report:
`mate_overlap_2026-12-07.md`.

**The problem.** When the two mates of a read pair overlap and agree on a base, pvc gave one mate
their combined quality and the other quality 0, but counted both as reads. The pair then scored as
two independent good reads, so an error made in one DNA fragment (during library preparation)
looked like two reads of evidence.

**The measurement.** At true homozygous-reference positions on HG002 30x, when both mates read
the base at Phred 30 or better, they show the same wrong base at 2,361 of 17.1 million positions.
Independent errors would predict about one. The pair's real error is Phred 38.6, close to the
better mate's own 37.4; the old rule claimed 72.

**The fix.** An overlapping pair leaves one observation, at the better mate's quality. The
calibration, the parameter fit, the allele-balance test and the VCF read counts now count
fragments. psp format 1.5.

**Checks done.**

| Check | Result |
|---|---|
| Tests | 5,514 library tests pass; a new test that fails on lowdepth-gt passes here |
| chr20, missed SNPs at equal false calls, 3x / 10x / 30x | 37,212 / **3,868** / 566 (lowdepth-gt 37,108 / 4,026 / 582) |
| 3x at this branch's own false count (4,465) | 130 fewer missed than lowdepth-gt |
| False SNPs at 10x | 1,386 → 1,103; all 130 that came from one fragment counted twice are gone |
| Indels | slightly better at every depth |
| Tomato at 3x | no change (overlapping pairs are rare in those libraries) |
| Cost | none measured; psps 0.4 to 2.6 in 100 smaller |

**Open problems:** the fitted tomato run at full depth waits on the convergence fix. The STR path
still counts mates separately (about 1 read in 100 at 30x is affected). Disagreeing mates keep a
rule (the better mate at 0.8 of its quality) that the measurement suggests could be improved.

---

## 6. noisy-hq: error-prone sites fitted on good-quality reads

**Branch** `noisy-hq`, head `766ff37b`, built on lowdepth-gt. Report:
`noisy_class_hq_fit_2026-12-07.md`.

**The idea.** Fit calling's error-prone class only on disagreeing reads at Phred 20 or better,
so it describes errors that a read's quality does not explain.

**Checks done.**

- **chr20, missed SNPs at equal false calls, 30x / 10x / 3x:** **518** / 4,041 / 37,111, the best
  30x of any build.
- **Tomato:** heterozygous calls in homozygous blocks rise against lowdepth-gt, +309 at 3x and +158
  at full depth, undoing lowdepth-gt's gain there.

**Status:** mixed: better on one human sample, worse on the plant cohort. In a cohort the larger
class probably also caught errors repeated across samples, which is what the stray-read term
models. Second batch: to be judged together with stray-reads.

---

## 7. stray-reads: reads from another genome

**Branch** `stray-reads`, head `8fe63ff2`, built on error-model. Report:
`stray_reads_2026-12-07.md`.

**The problem.** In tomato, error-model added heterozygous calls inside homozygous blocks. Checked
read by read: about 1 in 5 look real. Most of the rest are reads from another genome:

- at 2,208 of 2,956 SNPs the minority reads carry a haplotype of their own;
- on the owner's six resequenced accessions, about 36 in 100 appear in only one library;
- stray reads carry the cohort's common allele, 160 in 10,000 reads where it is common against
  22 in 10,000 where it is rare.

**The fix.** A likelihood term with two parts:

- a background share of every read drawn from the cohort, which is the existing contamination
  term, reused;
- at some sites, one other genome supplying a share of the reads.

The rates are fitted per sample from the data. The term is off, and says so, for a single sample,
a cohort under 8 samples, and too little data. A guard stops hybrids' real heterozygosity being
taken as stray reads.

**Checks done.**

| Check | Result |
|---|---|
| Tests | 5,511 library tests pass; checksums verified on Linux |
| Tomato full depth, het calls in homozygous blocks | 18,025 → **13,460** (candidate 14,837) |
| Tomato 3x, scored against full depth | true heterozygotes 40,573 → 40,512, false 2,737 → **1,998** (about 12 false removed per true lost) |
| Tomato heterozygous blocks | changed by at most 3 in 1,000 |
| tomato2 hybrids | unchanged within 45 calls |
| HG002 chr20 | identical output (the term is off for one sample) |
| Calling cost | tomato1 full depth about 1.9 times; tomato2 1.1 times |

**Open problems.**

- **Not yet validated where the truth is known.** A simulation with known contamination and
  known stray reads is running.
- **Two tomato2 samples** get a large contamination share from the fit and lose about 4,000
  heterozygous calls each: SRS1839242 (share 0.061) and SRS1839272 (0.039). The owner does not know
  whether they are contaminated; the simulation includes a sample with real heterozygosity and no
  contamination, to see whether the fit would wrongly call it contaminated.
- The cost, for the performance review.

---

## 8. windowed-f: inbreeding along the genome

**Branch** `windowed-f`, head `818e0f33`, and `windowed-f-on-error-model`, head `741a7ace`.
Report: `windowed_inbreeding_2026-12-06.md`. Spec: `local_autozygosity.md`. Earlier research:
`local_inbreeding_2026-12-06.md` (branch `local-inbreeding`).

**The problem.** The genotype prior uses one inbreeding coefficient per sample. An inbred line
carrying a heterozygous introgression gets a value between the two (tomato SRS3394641: fitted
0.815, 0.005 inside its blocks, 0.988 elsewhere). Hybrids drop to 0 although half their genome is
homozygous.

**The fix.** A hidden Markov model per sample along each chromosome, as the owner proposed: the
sample can switch between an inbred state (0.99) and a non-inbred state at any site. Each site's
prior is the mix of the two, weighted by how likely each state is there, computed from the other
sites. It replaces the per-sample value and is never applied on top of it (a test checks this).
It runs on the psps after the parameter fit; its results go to a cohort file beside the parameters
file, never into the psps. A reliability rule decides per sample whether the segments are used;
otherwise pvc uses the declared value, then the fitted one.

**Checks done.**

| Check | Result |
|---|---|
| Simulation, 50 samples at 3x | true heterozygotes in blocks 21,544 → 37,311 (true values give 37,424); false heterozygotes in inbred genome 546 → 38 |
| Simulation, segment placement | 99.8 in 100 positions on the right side at every depth and cohort size |
| Simulation, 30x | almost no change |
| Tomato1 at 3x, scored against full depth | 3,311 more true heterozygotes for 224 more false |
| tomato2 hybrids | heterozygous calls in their homozygous blocks 2,102 → 37 |
| HG002 | falls back to today's prior, so calls are unchanged |
| Reliability rule (≤ 5 state changes per Mb) | passes 189 of 189 simulated fits, 62-63 of 63 tomato1 samples, 57 of 59 tomato2 samples; rejects HG002 |
| Read-balance fix (stray reads in the model's first pass) | the model's extra heterozygous calls in homozygous blocks 1,321 → 165 on error-model |
| Cost | tomato 0.5 to 1 CPU-hour per 100 samples; extrapolated to 5,000 samples over 780 Mb, about 47 CPU-hours and 100 GB of temporary disk |

**Open problems.**

- The reliability rule rests on one failing real sample (HG002).
- One tomato2 hybrid (SRS1839250) loses 1,204 of 16,485 heterozygous calls in its blocks; most
  rest on two reads with no read of the other allele, so read balance cannot help.
- 450 to 1,500 segments per sample where about 50 were expected.
- Population structure reads as inbreeding in outbred samples (0.09 to 0.13 against a truth of 0).
- Single-sample estimation is dropped, as the owner asked: where the segments are not
  trustworthy, pvc trusts the user's declared value.

---

## 9. Supporting branches

- **sim-dup-introg** (`64444131`): a benchmark that simulates duplications present only in the
  sample and real introgressions. It showed no fix removes true introgression variants, and that
  the hidden-duplication filter removes sample-only duplication false calls in cohorts (20,411 →
  86 at 30x). Report: `sim_dup_introgression_2026-12-06.md`.
- **multiplier-check** (`8c4d0a28`): the independent verification of the multiplier's formula,
  and the bound on per-quality recalibration.
- **model-audit** (`13fd4a81`): the audit of rules tuned under the inflated error; merged into
  error-model.
- **local-inbreeding** (`fc274771`): the research that motivated windowed-f.

## 10. Decisions still open for the owner

1. **The clipped-base rescue at 30x:** use only the clip at the read's start? Waits on the
   candidate's 30x whole-genome run.
2. **The first batch**, once checked on rick: merge into main?
3. **`--defaults`' multiplier:** re-derive it for the corrected formula (measured later, with the
   first batch).
