# Open topics: the accuracy work and what follows it

One entry per topic, each with the same fields. A topic moves to **Closed** (never deleted) when it is
merged into main, with the commit, or when we decide it is not worth doing, with the reason. The
evidence for each topic lives in the reports named under *measured*; this file only says where things
stand. Started 2026-12-07; keep it current whenever a topic moves.

**Status values:** `in progress` (someone is working on it), `waiting for owner` (a decision is
needed), `open` (not started), `parked` (deliberately postponed, with the condition to resume),
`done`, `dropped`.

**Branches and worktrees.** Laptop worktrees are `/Users/jose/devel/pop_var_caller-<name>`; rick
worktrees are `~/pop_var_caller-<name>` on `joxi@rick.comav.upv.es`. A branch outlives its worktree:
removing a worktree loses no commit.

---

## Accuracy: first in line

### 1. Merge candidate-main into main

- **status:** in progress — owner approved the merge (2026-12-07) once its last checks pass
- **branch:** `candidate-main` (165dbe91); rick worktree `pop_var_caller-candidate-165d`
- **what it is:** fix A, the allele-balance step, the shared-difference rule (version 2, with the
  walked-regions fix), the 0.99 inbreeding cap, the decision log, the clipped-base rescue
- **measured:** whole genome 10x, gap to DeepVariant 54,800 → 20,114 SNPs at equal false calls; whole
  genome 30x, the rescue gains 640 SNPs at equal false calls; trio within 5 errors of main;
  tandem-repeat regions better than main at 5x-30x. Reports: `merge_candidate_2026-12-06.md`,
  `softclip_rescue_2026-12-06.md`, `combined_tr_shift_2026-12-06.md`,
  `improvement_branches_status_2026-12-07.md` §1
- **next:** merge when the simulated STRs and the depth series pass on rick; then re-record the
  output-check baseline. Push only when the owner says.
- **not a gate:** the tomato speed and agreement check runs at low priority, as monitoring.

### 2. em-next2: first batch of the read-error model correction

- **status:** in progress — checks running on rick
- **branch:** `em-next2` (2cbdf156), on top of `overdispersion` = `mate-overlap` + `lowdepth-gt` (with
  the convergence fix) + `em-next` + `candidate-main`; laptop and rick worktrees `pop_var_caller-em-next2`
- **what it is:** the arithmetic-mean multiplier; the misread after a run; indel errors charged the
  multiplier; the low-base-quality test off; the fit weighing each read by its quality (the 3x
  knife-edge fix) and its convergence fix; overlapping mates counted once; the multiplier from the
  owner's truncated fit; calling uses the fit's error-prone class only where it is a determined
  minority at least twice as noisy (interim rule, see topic 3); `--defaults` multiplier 2.0 → 1.0
- **measured:** HG002 chr20, SNPs missed at candidate-main's false counts 547 / 3,937 / 37,210 at
  30x / 10x / 3x (candidate-main 547 / 4,527 / 37,919); tomato heterozygous calls in homozygous
  blocks 18,340 (candidate-main 14,837). Reports: `em_next2_build_2026-12-07.md`,
  `lowdepth_genotype_prior_2026-12-07.md`, `mate_overlap_2026-12-07.md`,
  `error_model_run_misread_2026-12-06.md`, `multiplier_verification_2026-12-06.md`
- **next:** rick runs the whole genome at 10x, 30x and 5x, the trio and tandem repeats, simulated
  STRs, the depth series and tomato (`~/run_queue_en2.sh`, logs `~/run_en2_*.log`); then to the owner
- **decision needed:** accept the interim class rule for this batch, with topic 3 as its replacement
  (recommended: yes)
- **open inside it:** whole genome 10x with defaults lost 1,736 indels on the earlier em-next; check
  on em-next2's genome run. `--defaults` at 1.0 not yet measured; the rick runs measure it.

### 3. Error-prone sites as a distribution (gamma) instead of a class

- **status:** open — after em-next2's checks
- **branch:** none yet
- **what it is:** each site's error rate is the read group's rate times a site factor drawn from a
  gamma distribution, approximated in calling by 4 to 6 fixed points (each works like today's class).
  Works on the psp's aggregate counts. Replaces topic 2's interim rule.
- **measured:** the remaining excess is a continuous spread, mostly at poor bases; a gamma fits better
  than two classes with one parameter fewer; the two-class fit is not identified on one sample
  (`em_next2_build_2026-12-07.md` §3)
- **next:** build behind a switch on em-next2, measure HG002 chr20 3x/10x/30x and tomato blocks, and
  the cost (expected about twice the class mixture's at 4 points). Owner expects a modest gain.

### 4. Inbreeding segments (windowed inbreeding)

- **status:** in progress
- **branch:** `windowed-f` (laptop worktree `pop_var_caller-windowed-f`); older measurements on
  `windowed-f-on-error-model`
- **what it is:** a hidden Markov model per sample along each chromosome; each region inbred (both
  copies identical) or not inbred (two independent copies); the genotype prior mixes the two by the
  state probabilities; it replaces the per-sample coefficient
- **measured:** simulation at 3x, 50 samples, true heterozygotes in blocks 21,544 → 37,311 (true
  values give 37,424); tomato1 at 3x +3,311 true heterozygotes for +224 false. Report:
  `windowed_inbreeding_2026-12-06.md`
- **next (owner decisions 2026-12-07, agent working):** first pass as the marginal likelihood from
  the psp observations at two-allele sites (no calling run); not-inbred state = two independent
  copies (remove the extra fitted value); each sample's fitted contamination in place of fixed rates;
  per sample, first ask whether there is any inbreeding (if not, all regions not inbred), then, if
  there is, whether the segments are trustworthy (if not, stop before calling, list every such sample,
  suggest `--inbreeding 0`); test the rule on more real samples (HG003, HG004, more tomato)
- **then:** re-measure on em-next2

### 5. Reads from another plant in tomato's homozygous blocks

- **status:** in progress — second batch
- **branch:** `stray-reads` (laptop worktree `pop_var_caller-stray-reads`)
- **what it is:** a likelihood term for reads that do not come from the sample's own DNA. Measured:
  most are contamination (visible only where the contaminating plant differs from the sample, which
  concentrates them inside wild-derived segments); about 1 in 6 fit a copy the reference has
  elsewhere; about 690 of 3,285 look like real heterozygotes
- **measured:** tomato full depth, heterozygous calls in homozygous blocks 18,025 → 13,460;
  simulation: contaminated samples' false heterozygotes 4,060 → 45 at 30x, clean samples unchanged.
  Reports: `stray_reads_2026-12-07.md`, `stray_reads_simulation_2026-12-07.md`,
  `duplicated_copy_test_2026-12-07.md`
- **next:** replace the site-level part with the existing contamination term (each plant's own
  frequencies); rename; check against em-next2; calling cost about 1.9x on tomato to revisit in the
  performance review

### 6. Contamination overestimated at 10x in simulation

- **status:** open
- **what it is:** planted 0.06 comes back 0.085-0.091 at 10x (correct at 30x); one sample planted at
  0.02 came back 0.115 at 10 samples. Not population structure; not mainly the contaminant being
  modelled as outbred. Reports: `stray_reads_simulation_2026-12-07.md`,
  `population_structure_2026-12-07.md`
- **next:** trace the cause

### 7. Error-prone class fitted on good-quality reads

- **status:** waiting for owner — likely superseded by topic 2's truncated fit and topic 3
- **branch:** `noisy-hq` (worktree removed; branch kept)
- **measured:** HG002 chr20 30x 518 missed (best then); tomato heterozygous calls in homozygous blocks
  rose. Report: `noisy_class_hq_fit_2026-12-07.md` (on the branch)
- **next:** drop once topic 3 is measured, unless topic 3 fails

### 8. Population structure in the allele-frequency prior

- **status:** parked — resume after topics 2 and 4
- **branch:** `pop-structure` (laptop worktree `pop_var_caller-pop-structure`)
- **what it is:** the cohort's pooled allele frequencies describe no group when the cohort has
  groups (Wahlund effect): outbred samples look inbred (0.07-0.26 at F_ST 0.25; 0.77-0.79 with a
  shared donor), costing 1 to 5 in 100 of their heterozygotes. A general prior problem, not an
  inbreeding one.
- **measured:** report `population_structure_2026-12-07.md`; design note
  `doc/devel/ng/spec/population_structure_prior.md` (on the branch)
- **options:** the owner's PCA on two-allele psp observations plus clustering into groups (admixed
  samples need soft membership); the continuous version the contamination fit already uses (each
  sample's frequency from its PCA position). Either way, calling, the inbreeding estimate,
  contamination and the segment model must change together. Needs a stricter test for how many
  PCA axes are real.

### 9. Per-quality recalibration

- **status:** parked — after the error model settles
- **what it is:** a correction per base-quality value instead of one multiplier. With qualities made
  exact from the truth it gained at most about 2 in 100 of missed SNPs at 10x. Owner: try about 4
  quality buckets. Report: `multiplier_verification_2026-12-06.md` §9 (branch `multiplier-check`)

### 10. Accuracy page (doc/user/accuracy.md)

- **status:** parked — until pvc is stable (owner, 2026-12-07): pvc is changing several times a day,
  so measurements now would be obsolete within hours, and rick is needed for the checks of each change
- **next:** when the accuracy work settles, rerun the accuracy-page benchmarks on the then-current main;
  figure scripts in `pop_var_caller-accuracy-doc/tmp/`

## Smaller items

- **`--inbreeding` option** (open): today accepts any value; the owner's design is "0 (module off) or
  evaluate". Change the option once topic 4 lands.
- **Overlapping mates that disagree** (open): the better mate is kept at 0.8 of its quality; the
  measurement suggests a better rule (`mate_overlap_2026-12-07.md`).
- **The STR path still counts overlapping mates twice** (open): about 1 read in 100 at 30x.
- **Simulation benchmark for sample-only duplications and introgressions** (open): branch
  `sim-dup-introg`, not merged; decide whether it joins the benchmark suite.

## Performance (after the accuracy work)

- **status:** parked — owner: accuracy first, then a performance review
- **items:** calling about 2.2x slower on em-next than candidate-main; the stray-read term about 1.9x on
  tomato; psp generation +9 to 17 in 100 with the clipped-base rescue; the tomato scaling check (20, 50,
  100 accessions) becomes a priority here; the windowed estimator's first pass at 5,000 samples.

## Closed

- **Clipped-base rescue at 30x, clip at the read's start only** — dropped 2026-12-07: on the whole
  genome at 30x the full rescue gains 640 SNPs at equal false calls; owner agreed to keep it at every
  depth.
- **Single-sample inbreeding estimation** — dropped 2026-12-07 (owner): earlier research found no
  confident estimate; pvc's main use is cohorts.
- **Per-quality recalibration now** — postponed (topic 9).
