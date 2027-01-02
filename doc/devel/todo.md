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

### 2. em-next2: first batch of the read-error model correction

- **status (2027-01-02):** not merged, and nobody is working on it. The base-quality recalibration was
  built in its place: on 2026-12-12 `principled` had taken it instead of `em-next2`
  (`handoff_2026-12-12_windowed_priors.md` §2), and `principled` is in `main` since 2027-01-02
  (93e245b7). No dated decision drops `em-next2`, so the topic is not in Closed.
- **how it ended:** the checks on rick finished on 2026-12-08, all but tomato's speed. That day the
  owner decided not to merge until the extra heterozygous calls in tomato were explained. Their cause
  was traced to the smaller error multiplier, which lets reads from elsewhere weigh as
  evidence, and the work turned to a proper recalibration. Results and decisions:
  [`em_next2_checks_2026-12-09.md`](reports/em_next2_checks_2026-12-09.md)
- **what `main` has of it, by another route:** an error measured for each stated base quality, for
  samples at 15 reads a position or more, with the multiplier at 1 for all; the misread after a run, as a class of that recalibration (a83f4491); overlapping
  mates counted once (24fb193f, 2026-12-20). **What it does not have:** calling reads no error-prone
  class of site, and the low-base-quality test is still on.
- The fields below are as they stood on 2026-12-07.
- **branch:** `em-next2` (2cbdf156, later 66b55eda), on top of `overdispersion` = `mate-overlap` + `lowdepth-gt` (with
  the convergence fix) + `em-next` + `candidate-main`; laptop and rick worktrees `pop_var_caller-em-next2`
- **what it is:** the arithmetic-mean multiplier; the misread after a run; indel errors charged the
  multiplier; the low-base-quality test off; the fit weighing each read by its quality (the 3x
  knife-edge fix) and its convergence fix; overlapping mates counted once; the multiplier from the
  owner's truncated fit; calling uses the fit's error-prone class only where it is a determined
  minority at least twice as noisy (interim rule, see topic 3); `--defaults` multiplier 2.0 → 1.0
- **measured:** HG002 chr20, SNPs missed at candidate-main's false counts 547 / 3,937 / 37,210 at
  30x / 10x / 3x (candidate-main 547 / 4,527 / 37,919); tomato heterozygous calls in homozygous
  blocks 18,340 (candidate-main 14,837). Reports: [`em_next2_build_2026-12-07.md`](reports/em_next2_build_2026-12-07.md),
  [`lowdepth_genotype_prior_2026-12-07.md`](reports/lowdepth_genotype_prior_2026-12-07.md), [`mate_overlap_2026-12-07.md`](reports/mate_overlap_2026-12-07.md),
  [`error_model_run_misread_2026-12-06.md`](reports/error_model_run_misread_2026-12-06.md), [`multiplier_verification_2026-12-06.md`](reports/multiplier_verification_2026-12-06.md)
- **next:** rick runs the whole genome at 10x, 30x and 5x, the trio and tandem repeats, simulated
  STRs, the depth series and tomato (`~/run_queue_en2.sh`, logs `~/run_en2_*.log`); then to the owner
- **bug found by those runs (2026-12-07):** at the trio's 300x the parameter fit refused to write its
  file: a misread-after-run cell where no wrong read showed the run's base got a standard error of
  exactly 0. Fixed on `em-next2` 66b55eda (half-read correction where the plain variance is zero;
  calling unchanged). The trio and tandem-repeat group re-runs on that commit in rick worktree
  `pop_var_caller-em-next2-fix` (log `~/run_en2fix_trtrio.log`, inputs hard-linked from
  `pop_var_caller-em-next2`); the other six groups keep running on 2cbdf156.
- **decision needed:** accept the interim class rule for this batch, with topic 3 as its replacement
  (recommended: yes)
- **whole genome, measured on rick (2026-12-07):** at 10x, SNPs missed beyond DeepVariant at its
  33,035 false calls: 5,610 with `--defaults`, 7,400 with the fit (em-next 9,250 / 11,004;
  candidate-main 17,098 / 20,114). At 5x pvc misses fewer SNPs than DeepVariant at DeepVariant's
  128,969 false calls: 843,429 with `--defaults`, 846,196 with the fit, against 864,084. The 1,736
  indels em-next lost at 10x with defaults are back: 59,089 missed, candidate-main 59,504.
  Numbers in the main checkout's `tmp/longrep_cmp/genome_run/main10x.txt`.
- **trio and tandem-repeat re-run on 66b55eda (2026-12-07):** where 2cbdf156 also has rows, identical
  (1,972 values). Trio at 300x now runs: same as main but one more false SNP in HG004 with
  `--defaults`; Mendelian errors 1 in both. GIAB tandem-repeat regions, SNPs missed at main's false
  count: about even with `--defaults`; with the fit, 136 more at 5x and 226 more at 10x, even at 30x and
  300x. Unthresholded, em-next2 makes about twice main's false SNP calls with the fit (30x: 1,014
  against 522) and misses 293 fewer. The rerun's exit 2 comes only from input-stamp checks (inputs
  hard-linked from another worktree); every pvc step ran.
- **still running:** whole genome 30x, simulated STRs, depth series, tomato.

### 3. Error-prone sites as a distribution (gamma) instead of a class

- **status:** open, not started. It was to replace topic 2's interim rule, which `main` does not have
- **branch:** none. `em-next2`, on which it was to be built, is now the tag `archive/em-next2`
- **what it is:** each site's error rate is the read group's rate times a site factor drawn from a
  gamma distribution, approximated in calling by 4 to 6 fixed points (each works like today's class).
  Works on the psp's aggregate counts. Replaces topic 2's interim rule.
- **measured:** the remaining excess is a continuous spread, mostly at poor bases; a gamma fits better
  than two classes with one parameter fewer; the two-class fit is not identified on one sample
  ([`em_next2_build_2026-12-07.md`](reports/em_next2_build_2026-12-07.md) §3)
- **next:** build behind a switch on em-next2, measure HG002 chr20 3x/10x/30x and tomato blocks, and
  the cost (expected about twice the class mixture's at 4 points). Owner expects a modest gain.

### 4. Inbreeding segments (windowed inbreeding)

- **status:** merged into principled (6a38fc0a), in `main` since 2027-01-02 (93e245b7); what is left are
  the questions for the owner below. **On by default** (owner
  2026-12-13: on, and decide again if it worsens the calls). **Since 2026-12-24 (owner; merged
  into principled, 30508df1 to 695823dd) `estimate-parameters` estimates the segments and
  `call-from-psps` only reads them**; `call-from-psps --no-inbreeding-segments` calls without
  them. The option `--inbreeding-segments estimate|use|estimate-and-call|off` of that morning
  (branch `cohort-recipe`) and the estimating lock are gone; `PVC_AUTOZYGOSITY` took only
  `off`, read by `estimate-parameters`, and is gone too since 2027-01-01 (topic 20). For the owner, from the move: the first pass now runs
  at the built-in calling options whatever a calling run is given (`local_autozygosity.md` §7);
  below five samples the step still runs in full; `scripts/code_quality_oracle.baseline` has to
  be recorded again (one more step, `tomato16-estimate-with-segments`); the scripts under
  `scripts/windowed_f/` are left as the record of how the measurements were run and no longer
  run against today's build (`scripts/windowed_f/README.md`)
- **review of 2026-12-25** (`doc/devel/reports/reviews/segments_in_estimate_parameters_2026-12-25.md`,
  merged into principled 2026-12-24, 7b1e66e7 to 8e622b78): the old and the new sequence give the same bytes, also
  on a cohort whose shallow samples' misplacement tables the pass fits. Five fixes that change
  no output. For the owner: whether an edited parameters file should be able to get segments
  (today it is called without them, by `--no-inbreeding-segments`); the parameters file's own
  comment on `[misplacement]` still names `call-from-psps`'s first pass, and correcting it moves
  the bytes of every such file and the digest of existing segments files; the time and memory of
  `estimate-parameters` at thousands of samples, not measured; three benchmark scripts the move
  stops (review §11)
- **branch:** `windowed-priors`, merged; built on `windowed-f` (laptop worktree
  `pop_var_caller-windowed-f`); older measurements on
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
- **re-measured on em-next2 (2026-12-07):** branch `windowed-f-en2` (177a2595 merge, d8ebf207
  report §14), laptop worktree `pop_var_caller-windowed-f-en2`, tests pass. Same per-sample decisions
  everywhere except tomato1 at full depth without contamination fitted, where SRS3394709 now gets
  39.5 expected switches a megabase (2.5 before) and is stopped too; with `--sequencing-batches` it is
  trusted again. Simulation 3x, 50 samples: true heterozygotes in blocks 26,999 → 39,634 (windowed-f
  alone 21,544 → 37,314). tomato1 3x: +3,450 true heterozygotes for +412 false. em-next2 itself adds
  heterozygous calls: 235 false at the simulation's autozygous sites without segments (48 on
  windowed-f), 2,449 more in tomato1's homozygous blocks, 38,125 more outside blocks in tomato2.
  Tables: worktree `tmp/m/tables.md`.
- **merged onto principled (2026-12-13):** branch `windowed-priors` (laptop worktree
  `pop_var_caller-windowed-priors`; bf9743d8 merge, 07824958, 1bb062d3 format 13, 369f69a6 group
  switch off). Tests pass; oracle byte-identical with the feature off. SRS3394709 at 3x: stopped
  without contamination (45.7 switches/Mb), trusted with it (2.77). Simulation 3x, 50 samples: true
  heterozygotes in blocks 25,441 → 39,285 (true segments 39,416); outbred samples lose none. tomato1
  3x: +2,902 true heterozygotes for +158 false (+3,002 for +300 with contamination). Group
  frequencies on tomato: no gain, one more sample stopped. Calling 2.6–4.0× slower on small regions.
  Report: `windowed_priors_2026-12-13.md`
- **rick (2026-12-13):** structured cohort without contamination fitted: at 3x about one true
  heterozygote gained per false one in inbred and outbred samples; contaminated samples' false
  heterozygotes nearly double (764 → 1,403 at F_ST 0); group frequencies change nothing (report §4).
  Accuracy suite: human chr20 and panel unchanged; trio small gains at 5x; **`inbreeding_sim` worse**:
  its F acts site by site with no runs, so the F 0.25–0.75 samples are judged not inbred and called
  at 0 instead of their fitted F (3x homozygotes called het 1,659 → 8,917). Fixed 49181a75 (owner):
  a not-inbred sample is called at its fitted F (report §4b); the rick runs predate the fix.
  After the fix (rick, 2026-12-14): `inbreeding_sim` matches principled 430dccfa exactly at every
  depth (report §4d); structured cohort with contamination fitted: contaminated false hets cut to a
  third–half, inbred 3x about two true per false gained, outbred unchanged (report §4c). The default
  stops the run when a sample is untrustworthy: `inbreeding_sim` 3x stopped on its 20 F 0.5/0.75
  samples. Owner (2026-12-14): untrustworthy samples are now called at fitted F and named in the
  log; the group-frequency switch is dropped.
- The step's lines are in the run's log (2026-12-14). The windowed spectrum is closed (2026-12-15, §11).

### 5. Reads from another plant in tomato's homozygous blocks

- **status (2027-01-02):** the term built on `stray-reads` is not merged, and the branch has not moved
  since 2026-12-07. `main` treats reads from another individual with the model of topic 13 (merged into
  `principled` 2026-12-20, in `main` since 2027-01-02): a sample at 15 reads a position or more gets a
  foreign share fitted from its own reads, without sequencing batches; a shallower one is corrected
  only when batches are given (`read_stray.md` §5.1).
- **open:** no report found gives the heterozygous calls in tomato's homozygous blocks under topic 13's
  model, so whether it does what this term did there is not known. Inside those blocks the
  earlier weight on misplaced reads (1a460694) took SNPs called heterozygous from 18,113 to 17,336 at
  about 3 reads a position; the figures below are at full depth, about 10
  (`implementations/read_weight_2026-12-11.md`).
- The fields below are as they stood on 2026-12-07.
- **branch:** `stray-reads` (laptop worktree `pop_var_caller-stray-reads`)
- **what it is:** a likelihood term for reads that do not come from the sample's own DNA. Measured:
  most are contamination (visible only where the contaminating plant differs from the sample, which
  concentrates them inside wild-derived segments); about 1 in 6 fit a copy the reference has
  elsewhere; about 690 of 3,285 look like real heterozygotes
- **measured:** tomato full depth, heterozygous calls in homozygous blocks 18,025 → 13,460;
  simulation: contaminated samples' false heterozygotes 4,060 → 45 at 30x, clean samples unchanged.
  Reports: [`stray_reads_2026-12-07.md`](reports/stray_reads_2026-12-07.md), [`stray_reads_simulation_2026-12-07.md`](reports/stray_reads_simulation_2026-12-07.md),
  [`duplicated_copy_test_2026-12-07.md`](reports/duplicated_copy_test_2026-12-07.md)
- **next:** replace the site-level part with the existing contamination term (each plant's own
  frequencies); rename; check against em-next2; calling cost about 1.9x on tomato to revisit in the
  performance review

### 6. Contamination overestimated at 10x in simulation

- **status:** open
- **what it is:** planted 0.06 comes back 0.085-0.091 at 10x (correct at 30x); one sample planted at
  0.02 came back 0.115 at 10 samples. Not population structure; not mainly the contaminant being
  modelled as outbred. Reports: [`stray_reads_simulation_2026-12-07.md`](reports/stray_reads_simulation_2026-12-07.md),
  [`population_structure_2026-12-07.md`](reports/population_structure_2026-12-07.md)
- **next:** trace the cause

### 7. Error-prone class fitted on good-quality reads

- **status:** waiting for owner — likely superseded by topic 2's truncated fit and topic 3
- **branch:** `noisy-hq`, now the tag `archive/noisy-hq`. Calling in `main` reads no error-prone class
  of site (topic 2), so there is nothing there for this fit to feed
- **measured:** HG002 chr20 30x 518 missed (best then); tomato heterozygous calls in homozygous blocks
  rose. Report: [`noisy_class_hq_fit_2026-12-07.md`](reports/noisy_class_hq_fit_2026-12-07.md)
- **next:** drop once topic 3 is measured, unless topic 3 fails

### 10. Accuracy page (doc/user/accuracy.md)

- **status:** parked — until pvc is stable (owner, 2026-12-07): pvc is changing several times a day,
  so measurements now would be obsolete within hours, and rick is needed for the checks of each change
- **next:** when the accuracy work settles, rerun the accuracy-page benchmarks on the then-current main;
  figure scripts in `pop_var_caller-accuracy-doc/tmp/`

### 11. The heterozygote prior per region, and a single sample

- **windowed spectrum: CLOSED 2026-12-15, measured and not built** (owner). Spec
  `doc/devel/ng/spec/windowed_spectrum.md`, plan `doc/devel/ng/impl_plan/windowed_spectrum.md`, results
  `doc/devel/reports/sfs_shape_2026-12-10_r.md`. No measurable gain in 28 simulated cohorts (R5); on
  tomato1 at 3 reads a region's own spectrum made 0.5 more errors per 1,000 than the genome-wide one,
  calibration unchanged (R8 addendum). Side results that stand: a 20-cell grid is not enough (R6);
  grouping samples by identical likelihoods is 2.4–3× faster (R7). Research code stays in
  `benchmarks/sfs_shape/`.

- **the spectrum's shape: CLOSED 2026-12-15 with the windowed spectrum above** (owner). The research
  (`doc/devel/reports/sfs_shape_2026-12-08.md`, on principled with its scripts; branch `sfs-research` gone) found
  that a spectrum per region fits the data better than the genome-wide one. The windowed spectrum was
  the build that would have used it, and it measured no gain in the calls. Nothing built. Its findings,
  kept for the record:
  - A spectrum per region, pulled toward the genome-wide one, gains far more than the choice of shape
    (tomato2 +420 to +800 nats per 1,000 positions with evidence; tomato1 +53 to +167). It still helps
    with 25 true variable sites per region in simulation (inbred bottleneck simulation; part of that gain may be local autozygosity), and costs at most 10 where regions do not differ.
  - The blend (theoretical shape plus the data's counts) is the best genome-wide version in simulation;
    pvc's four-number density lacks alleles at frequencies 0.5 to 0.99, which tomato2 has.
  - The gains mostly change confidence (QUAL, GQ), not calls, except with 1 to 5 samples at 3×.
  - One sample: a per-region spectrum from its own reads beats today's fitted genome-wide seed.
  - tomato2's excess of alleles near frequency 1 comes from the reference carrying alleles rare in the
    cohort (one 400 kb stretch on chromosome 5 shared with 9 of 59 samples), not from admixture.
  - Per labelled group adds to per region (tomato2 +1,399 together); groups must come from the data.

- **status of the rest, segments for a single sample:** open; discussed with the owner on 2026-12-07, not
  settled, nothing built for it
- **the framing agreed so far:**
  - The aim is not to estimate inbreeding for its own sake. It is the prior: how many heterozygotes to
    expect at each locus of each sample.
  - The genotype prior has three ingredients: the candidate alleles; the allele frequencies p (from the
    cohort, through calling's loop; with one sample, the seed alone, the same at every locus, so "most
    sites are not variable"); and F, the heterozygotes expected relative to Hardy–Weinberg.
  - Low diversity belongs in p, not F: where p is near 0 or 1, HW already expects few heterozygotes.
  - F is not uniform along a genome: a region is either inbred (F = 1, in practice 0.99) or not (F = 0).
    The sample's single F is the genome-wide average. The inbreeding-segment model (topic 4) is the
    per-region F.
  - Population structure should go into p (per-group frequencies, topic 8), not into F.
- **the open question: segments for a single sample.** Today a sample without a cohort is judged not
  inbred and gets no segments (topic 4's decision rule). The owner thinks one sample can be done: the
  question is only whether a region's heterozygotes are zero or not, which a region can show even where
  no single locus can.
  - Already known: the single-sample run of the segment model used no p. It looked at the sample's own
    variant sites and asked, per region, whether the share of heterozygotes among them drops to about
    zero (in HG002, 60 in 100 variant sites are heterozygous; a region below about 1 in 7 came out
    inbred). Forced on HG002 chromosome 20 alone, it marked 24 in 100 positions inbred; HG002, HG003 and
    HG004 share those stretches about five times as often as chance, so they are regions where the
    sample carries two copies of the same common haplotype, not inbreeding. For the prior that may not
    matter (owner: the cause does not matter, the expectation is low either way).
  - Measured against GIAB, segments forced on HG002 alone changed few genotypes: candidate-main 10x 127
    changed, right without / with segments 78 / 46 (true heterozygotes lost inside those stretches);
    30x 1 / 10; error-model branch 10x 24 / 144, 30x 3 / 13 (`windowed_inbreeding_2026-12-06.md` §6 on
    `windowed-f`). Out of about 71,000 true variant genotypes.
  - The owner's proposal: make both priors windowed — the density of variable sites (diversity) and the
    expected heterozygotes — estimated from each genome's own observations with forward and backward
    passes; with a cohort, use the cohort's p for the variable-site part.
  - Points raised, not resolved: the heterozygote-share signal already exists in the single-sample run,
    so the windowed diversity mainly gives calling a better seed (prior chance a site is variable) per
    region rather than better segments; about 100 variable sites per 100 kb in a human genome, many
    uncertain at 3x, so the diversity would need smoothing along the chromosome (e.g. a few diversity
    levels in a hidden Markov model) rather than per-window estimates; a region's prior built from the
    same reads that are then called with it (the cost seen at 10x on candidate-main).
- **For tomorrow (owner, 2026-12-07 evening): the Aa : aa ratio as the signal of F.** An inbred region
  with diversity would show non-reference homozygous sites (aa) but
  almost no heterozygous ones (Aa). So within a region, the share Aa / (Aa + aa) could carry F without
  any p: low diversity lowers both counts and leaves the ratio, inbreeding removes Aa and keeps aa.
  To check together: this ratio is what the single-sample run of the segment model already uses (its
  sites are the sample's own variant sites, heterozygous or homozygous alternative), and its false
  segments in HG002 are regions where the sample carries two copies of one haplotype that differs from
  the reference — many aa, few Aa, no inbreeding.
- **candidate measurements once the design is settled:** HG002 chromosome 20 alone at 3x/10x/30x against
  GIAB; tomato1 samples run one at a time, compared with the cohort's segments. The re-measurement of
  the segments on top of em-next2 (done 2026-12-07, topic 4) did not include an HG002-alone,
  segments-forced condition; it remains to do.

### 12. Calling's frequency loop against the exact posterior

- **status:** built, and in `main` since 2027-01-02 (93e245b7). The exact posterior calls every ordinary
  site, with two alleles (c3863a51), in cohorts split into genetic groups (3c5f959b) and with three or
  more alleles (430dccfa). **Open:** the loop still calls STR segments, and the sites of a run with fitted
  contamination. The rest of this entry is the history. **Built 2026-12-11:** two-allele sites
  without genetic groups. **Branch `one-group` (2026-12-11):** every
  run is called with groups, an unsplit cohort as one group; a cohort split into two or more groups
  is now refused while the exact posterior is on, instead of being called by the loop at two-allele
  sites (`RunError::SplitCohortUnderTheExactPosterior`; the way out is `groups = 1` in the
  parameters file). Since `estimate-parameters` fits groups by default, every structured cohort
  (tomato16, the tomato cohorts) is refused at calling until the exact posterior handles groups.
  **Branch `group-exact` (2026-12-11):** it does — the two-level model is built and wired in, the
  refusal is gone (only a split cohort that is not diploid is still refused), and a split cohort's
  parameters file must carry `fst_between_groups`
- **what it is:** given the same seed, calling's loop (a Dirichlet-multinomial whose concentration
  grows by the other samples' expected copies, iterated) and the exact leave-one-out posterior over
  frequencies give different calls.
- **measured:** 40 simulated cohorts, outbred and inbred (F = 0.9), 1 to 500 samples, 1 to 30 reads,
  false calls counted on every row, the Python loop checked against pvc's own (identical once pvc's
  no-read rule is added). The exact posterior never makes more errors; at 5 outbred samples and 3
  reads 305 against 543 per 1,000 true variant genotypes; false calls at positions with no variant 3
  to several hundred times fewer; its confidence is honest where the loop's is not (5 samples, 1
  read: 210 in 1,000 "99%" variant calls wrong). Identical at one sample and at 10+ reads. Cause: the
  loop's echo — a sample's own reads return to its prior through the other samples (removing it:
  87,445 → 6,460 false, exact 5,395). Cost comparable, linear in samples. Report:
  `doc/devel/reports/freq_loop_2026-12-10.md`
- **built:** frequencies placed per site (Gauss–Jacobi ends, a Newton-located peak, 12 scan cells),
  error ≤ 8e-5 from 5 to 1,000 samples (`gauss_quadrature_2026-12-11.md`, branch `gauss-quad`); spec
  `doc/devel/ng/spec/calling_exact_posterior.md`. Against the loop on the code-quality oracle: tomato63
  17 of 328,482 genotypes and 4 records of QUAL ≤ 2.5; tomato315 13 of 242,235; one-sample runs
  unchanged. tomato16 has two genetic groups, so the loop still calls it
- **genetic groups:** two-level (Balding–Nichols) model prototyped 2026-12-11 (branch `group-exact`,
  `benchmarks/group_exact/proto.py`): at F_ST 0.25 and 3x, 29,521 wrong genotypes at true variants
  against the loop's 29,349 and one group's 31,223, and 99 false calls at positions with no variant
  against the loop's 26,829. Spec `doc/devel/ng/spec/calling_exact_posterior_groups.md`; built on
  `group-exact`, within 1 in 10,000 of a dense grid in every test, not yet measured on real data
- **next, as it stood on 2026-12-11:** the accuracy run against truth on rick (running that day; trio: exact better or equal
  everywhere; inbreeding simulation: errors at true variants within 0.5%, false variant genotypes
  down by a third to nine tenths); the oracle and real split cohorts (tomato16) for `group-exact`;
  contamination, multi-allelic sites and STR segments

### 13. Reads placed here from elsewhere: a misplacement table per read group

- **status:** merged into `principled` 092cb7b2 (2026-12-20), in `main` since 2027-01-02 (93e245b7); on by
  default. The points under *open* are left.
- **branch:** `read-stray` merged; its worktree removed 2026-12-20. The DeepVariant-gap work that
  started here continues on `dv-gap` (handoff `doc/devel/handoff_2026-12-17_dv_gap.md`).
- **what it is:** each read's chance of having been placed here from another copy the reference
  holds, measured per read group by MAPQ class and mate placement, instead of the aligner's MAPQ
  taken as calibrated. The top class's rate (the floor) gives a deep sample's foreign share s = 3 ×
  floor, its contamination, without `--sequencing-batches`. For samples at 15x or more the table,
  floor and share are fitted in `estimate-parameters` from a site sample `generate-psps` writes into
  the census, so the first pass (and the inbreeding segments) already sees them; shallower cohort
  samples are fitted in the first pass from sites the other samples settle, with no share. The
  estimator is chosen per read group: s where fitted, else the contamination model's c with batches.
- **measured:** HG002 30x, at 50,589 sites with reads below MAPQ 60, confident wrong calls 6,807 →
  5,509 (`read_stray_phase1_2026-12-13.md`). Contamination (structured simulation, 30x, no batches):
  10 % in three samples now calls (it refused before: 31 switches a megabase), 54 false hets in the
  8 contaminated samples against 73 with the contamination model given batches; 2–5 %: 3 against 7;
  clean samples and an F2 cohort unchanged. HG002 30x whole genome: F 0.9946 unchanged, 7,208 false
  / 34,592 missed (6,822 / 35,138 before). No extra walk; estimate-parameters 7 min, census +2.8 MB.
  Plan with every measurement: `doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §5.10–§5.12;
  design note `doc/devel/ng/research/read_stray_floor_before_segments.md`; spec
  `doc/devel/ng/spec/read_stray.md`; overview `doc/devel/ng/research/read_stray_overview.md`
- **open:**
  - **noise in the table from the site sample:** on HG002 30x three site samples (census unfiltered,
    first pass, census filtered) give the same F but false/missed 6,370/36,426, 6,822/35,138,
    7,208/34,592. A larger census sample would steady it (bigger census, regenerate psps).
  - **a deep sample over many shallow read groups:** the census site filter scores each read group
    on its own reads, so such a sample could lose real heterozygous sites. No benchmark has one.
  - **genetic groups for the settled-sites route:** after the merge shallow samples' sites are
    settled against the pooled cohort; read-stray is to rebuild its own group frequencies (owner,
    2026-12-14).
  - **below 15x** no share is fitted; the contamination model with batches stays the only remedy.
- **rejected:** a per-site "stray copy" told apart by the reads' signs (reference bias makes true
  heterozygotes look the same); a catalog of the reference's duplications; the fingerprint key in the
  likelihood; the share-of-pairs rule (HG002 30x −691 false for −996 true); a second first-pass walk
  (`PVC_FLOOR_FIRST`, +50 % call time, replaced by the census fit)

### 14. Review of 2026-12-20: findings deferred

- **status:** open. Review and decisions:
  `doc/devel/reports/reviews/principled_2026-12-20_evaluation.md` (finding numbers below are its).
  The fixed findings, and all the review branches named below, are in `main` since 2027-01-02
  (93e245b7). `doc/devel/reports/reviews/open_findings_2027-01.md` ranks what is left.
- **needs a design decision:**
  - (4) **"Deep" is judged by the sample's depth, but each read group is fitted on its own reads**:
    a 30x sample on eight lanes is fitted at about 4 reads a site, where the fit fails
    (`read_stray.md` §3.8). Topic 13's "deep sample over many shallow read groups" is the same
    case. Measure with HG002 split by lane.
  - (10) **`E[1 − p]` at a position no other sample covers** counts it as 1/4. At one sample every
    position is such a position, so the fix needs a rule for one sample alone first.
  - (7) **Which mate stands for an overlapping pair across a wide record**: today the one that
    wins at the first contested position, which can drop a mate spanning a deletion record and lose
    a reference read there.
  - (14) ~~A psp records neither the mate rule nor `PVC_INDEL_READ_END=reads`~~: recorded since
    2026-12-24 (branch `psp-settings`, merged), as `read-preparation-mate-overlap` and
    `read-preparation-indel-read-end` in the psp header. Calling takes its half of the read-end
    rule from the files (owner, 2026-12-24), and a psp with no record is called as written under
    `one-base`, the default before 2026-12-22. **Psps written between 2026-12-22 and 2026-12-24
    carry reads the rule judged and do not say so: write them again.**
- **needs measuring:** (18) decoding memory at 16-lane samples. (15), the misplacement fit's
  stopping rule, **is changed (merged 2026-12-26)**: see the
  entry "the misplacement fit's stop rule" below. The measurement of 2026-12-23 that left it as
  it was ran "up to 300 rounds instead of 5" because it watched two numbers the reads do not
  fix one by one. The rest of (18) is settled: the parameters file's rows are now matched by lookup
  (d48409fa; 0.46 s → 0.007 s a call at 1,000 samples of five lanes), and the mixture's second
  generic row costs under 5 in 100 of calling (16 tomato samples, 100 kb: 1.37–1.43 s with it,
  1.37 s with the switch `PVC_READ_STRAY_SITE=off`, since removed), so it is left as it is; (19) the deep threshold of 15 reads, and the hybrid check spec §5.2 describes but
  nothing builds.
- **the parameters file's `[misplacement]` note** (23) still says the section is read only under
  `PVC_READ_STRAY=on` (
  `parameters_file/to_toml.rs`). The note is part of the file's bytes: correcting it moves three
  cross-platform checksums, so it waits for the next change that moves them anyway.
- **smaller, settled 2026-12-20:** (16) a command that runs no first pass reads every row the
  parameters file holds, including those an earlier first pass wrote: now stated in
  `read_stray.md` §3.3, no code change; (17) re-thinning now takes the read-stray mode from the
  psp's header (2a5d852d).
- **a repeat straddling the gap between two BED lines is written twice: by design.** Two runs
  whose regions meet inside one repeat region both call it, because each analysed region grows
  over any repeat region it touches (`grown_over_str_ground`, `src/run/segments.rs`, a rule from
  2026-12-05 so that a BED edge a few bases into a repeat does not lose the repeat, as GIAB
  HG002's regions do). Seen by the invariance oracle on 63 tomato accessions split at
  SL4.0ch01:3,431,887, inside the repeat bundle 3,431,883–3,431,902: one duplicate record. The
  impl plan `call_from_psps_regions.md` §5.2 still says split runs write each locus once; that
  holds only where no cut falls inside a repeat region. Splitting by whole chromosomes, the
  documented recipe, never does.
- **reviews of 2026-12-23/24, the rest of what `principled` adds** (merged 335469b9; every line
  of program code `principled` adds over `main` has now been read by a review, and
  `doc/devel/reports/reviews/coverage_and_remainder_2026-12-24.md` has the file-by-file map; 3,168
  lines of test-only files have not). Reviews: `read_level_indel_rule_2026-12-23.md`,
  `estimate_parameters_route_2026-12-23.md`, `dup_filter_and_local_inbreeding_2026-12-24.md`,
  `quality_and_likelihood_2026-12-24.md`. Fixed there, from the read-level rule's open list below:
  an end whose clip matches the reference is no longer rewritten; right ends slide through a repeat;
  the queue of judged reads is capped at 20,000; a rewritten read is weighed as it then stands;
  also the reference near a contig's end and two CIGAR shapes. The three that change calls moved
  at most 9 errors of about 21,000 on five chromosomes of HG002 and HG06807 at 30x, 10x and 3x.
  **Open, for the owner:**
  - *the misplaced-read table depends on the region it was fitted on* (HG06807, MAPQ 20–29: 0.013
    on five chromosomes, 0.029 on the genome); leaving out sites at twice the usual depth was
    measured and does not steady it (branch `review-params-depth-rule`, not for merge). A model
    question for topic 13: should the chance depend on the kind of region?
  - *the hidden-duplication filter's frequency grids were sized for tens of samples*: at 5,000
    samples a duplication carried by one sample scores −30.3 where a grid reaching 1 in 10,000
    gives about +2.9. Changes calls; needs a cohort.
  - *inbreeding along the genome, long gaps*: across a gap longer than both segment lengths the
    chain swaps state; the exact two-state form is the recommendation. Also: the emission file
    stays behind when the segment fit fails (`src/cli/call_from_psps.rs`); the mode needs a
    command-line option (three readiness points in the review).
  - ~~*both stored oracle baselines are stale*~~: done 2027-01-02, `code_quality_oracle.baseline`
    recorded again and `promote_ng_oracle` deleted (topic 21).
    `scripts/precommit-check.sh` is the only thing that compiles the `dhat-heap` and
    `bench-fixtures` code, and could not pass from at least 2026-12-01 until now: run it before
    each merge to `main`.
  - *the rule's specification* is not under `doc/devel/ng/spec/`; the rule copies about 1,350
    reference bases for reads it cannot change (speed only).
  - *for the record, penalties*: counting each read in the penalty tests with the weight the
    likelihood gives it is the candidate if the penalties are opened again. The strand and
    base-quality tests take 1.7 ms a site at 500,000 pooled variant reads.
  - small: a cohort in groups with no marker of two or more reads gets 0.495 for every sample;
    four debugging variables that take a path fail late; two vectors allocated per sample and
    iteration under contamination (`likelihood/generic.rs`); a quadratic scan over read groups in
    the misplacement fit; `PROJECT_STATUS.md` is from 2026-11-25.
- **review of 2026-12-25 by running the build across the range of inputs** (branch
  `review-behaviour`, in `main`, report commit 945899999; review
  `doc/devel/reports/reviews/behaviour_across_input_range_2026-12-25.md`). One sample to 63, 1
  to 300 reads a position, both routes, awkward files: no panic, no hang, no file a parser
  rejects, every invariance of the oracle held. Three defects, all in the step that rewrites a
  repeat record with a change beside its repeat (`src/vcf/str_split.rs`), which works from the
  record's text line with `GP` at three decimals. Fixed: a `GP` entry of 1.001; **`GQ` 99
  written for every genotype whose probability rounds to one** (96,751 of 2,742,453 genotypes on
  63 tomato accessions). **Built since, on the same branch (the review's section 7): the step
  reads calling's posteriors unrounded**, which the encoder puts in the line under an internal
  key the step removes (`src/vcf/unrounded_posteriors.rs`), on the lines that can need them
  only. A record whose alleles are the window's keeps the window's `GQ`, `GP` and QUAL; a
  record where two window alleles become one gets sums of the unrounded rows. Measured on 63
  accessions against 56438546: `GQ` changes in 100,615 genotypes, `GP` in 5,770, QUAL in 648
  of 43,531 records; no `GT`, `PL` or `AD` changes and no record the step did not cut changes;
  no row of `GP` sums to 0.99 and none is above one; calling takes the same time (112.0 to
  113.0 s against 112.4 to 112.7 s) and 307 MB on average against 300. **For the owner to confirm**: the
  posteriors travel in the line and not in memory (the line is what the hidden-duplication
  filter's file, refinement and phasing carry); a record kept one for one takes the window's
  QUAL, which raises QUAL in 43 records on 63 accessions (3 cross 30) and ends the one-sample
  repeat record whose QUAL was its reference genotype's `PL`. `main` has the same three
  defects (the step's file is identical there). Also for the owner: a file whose
  every read is filtered out gives an empty VCF with the reason at DEBUG level only (solved:
  bb4f8bb4 prints a warning). `scripts/vcf_wellformed_check.py` checks a VCF of pvc record by record. Not
  run: thousands of samples, a cohort at 300 reads a position beyond the trio
- **review of 2026-12-25, the recorded psp settings, the restored qualities and the membership
  rows** (merged into principled 2026-12-24, a5c8896f to 2dc786c4; review
  `doc/devel/reports/reviews/psp_settings_and_quality_restore_2026-12-25.md`). Fixed: a setting
  this build records and no file of the cohort does is listed as "not recorded"; a caller over
  psp files takes the read-end rule from the files itself, not from the environment; a
  membership row within 1e-12 of one is held as written, so reading and writing a file no longer
  changes it. A psp that records some of the settings is called by the read-end rule it records
  (it is not treated as recording none). For the owner, with the review's recommendation: let
  the caller of `scripts/dev.sh` hand in the build commit (it can be stale or `unknown`); write
  the full list of files to the log on a refusal (five a value are named today); round the
  shares in the group fit so each row sums to one (done: 9bb9590d, 2d791aca); refuse a cohort mixing `PVC_MIN_MAPQ`
  (reported, not refused, today). Design topic, not built: a read is judged by the read-level
  rule once for each stretch between two repeats it reaches (8.1 million reads judged 22.6
  million times on HG002 chr21, at most 50 s of 497 s; 337 of 29,697 changed ends changed two
  ways). **The harness scripts on rick that call with a fixed parameters file must copy the
  segments file too** (`~/dv-gap-day/merged3/lib.sh`, `fixed()`), or pass
  `--no-inbreeding-segments`
- **review of 2026-12-25, whether the tests of the newest code would catch a defect** (branch
  `review-tests`, in `main`, report commit fa3be0dd1; review
  `doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`). 285 deliberate wrong changes
  were made one at a time to the read-end rule, the recorded psp settings, the inbreeding
  segments, the shift check and the group membership; 181 failed a test before, 253 do now (54
  tests added, tests only, no program code changed, no defect found). **Second part, same day**
  (eleven more commits, in `main`): of the 12 wrong changes left, 10 now fail a
  test, 1 changes nothing in the command (the segments step sorts a cohort `estimate-parameters`
  has already sorted) and 1 is open; 263 of the 285 now fail a test; 17 tests added; the two
  tests that rewrite golden files need `REWRITE_GOLDEN_FILES=1`; a test fails, naming it, when a
  `PVC_*` switch is set while the suite runs. **Open, for the owner** (report §7.1, §7.2, §8):
  two cases in a repeat where a read's left end is not rewritten to a deletion and a right end
  in the mirror-image case is (the left end asks whether the deletion as slid, not as written,
  is inside the walk's ground; and it tests its fit with the bases laid at the slid place) —
  missed rewrites, no invented call. **Both measured the same day**
  (`doc/devel/reports/left_end_rewrites_2026-12-25.md`; HG002 and HG06807, five chromosomes, 30
  and 10 reads a position): the first is corrected with no switch (owner; 106 to 548 more left
  ends rewritten a sample and depth, one or two scored records changed; not measured on a
  cohort, at 3 reads or genome-wide — the next accuracy suite covers it); the second is not
  adopted (as built it loses the true 34-base deletion at HG06807 chr19:3,193,130; still to
  try: accept the substitution at either of its two places; code under the tag
  `archive/left-end-switch`);
  30 entries of spec statements no test holds (first to take: the warning for a sample whose
  segments cannot be trusted, and the order the parameters file and the segments file reach the
  disk); 8 spec sentences that say something the code does not do, each with a recommendation;
  `RunError::MixedReadStray` has no test; the golden parameters files hold no `[autozygosity]`
  and no `[misplacement]` section; the varying fixture cohort ties each allele to one read group
- **review of 2026-12-25, the same question for the older new code** (branch `review-tests2`,
  in `main`, report commit 5dce7d484; review `doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
  877 deliberate wrong changes, one at a time, to the exact posterior, the inbreeding-segment
  model, the base-quality recalibration, the misplaced-read tables, the genetic groups and the
  quality correction: 587 failed a test before (63 of them only a checksum of a whole run's
  output), 672 do now; 41 tests added, tests only, no program code changed; 24 changes cannot
  change a result and 181 are listed in the report, by file and line; 66 of them were tried again
  in January 2027 and 35 have a test now (`reports/reviews/deliberate_wrong_changes_2027-01.md`). **Open,
  for the owner** (report §4.1, §1.3, §1.2, §1.1): (1) **the misplacement fit stops at the first
  round whose log-likelihood falls**: fixed, entry below; (2) at three or more alleles the posterior differs from
  the integral over every allele's frequency by up to 0.37 on small shallow cohorts, the call
  unchanged, and the spec gives no figure for the probabilities; (3) the grouped posterior is
  up to 1 in 1,000 from the dense grid when groups have unequal F_ST and samples uneven shares
  (the tests assert 1 in 10,000 with equal ones); (4) the two-allele posterior is up to 4 in
  10,000 from the exact integral at 200 samples under seeds other than the default.
- **the misplacement fit's stop rule** (branch `misplacement-fit`, made from `principled` at
  5dce7d48, merged 2026-12-26; report `doc/devel/reports/misplacement_fit_stop_rule_2026-12-25.md`,
  spec `read_stray.md` §3.3, amendment of 2026-12-25). The fit ended at the first round whose
  log-likelihood fell, and its rounds are not an ascent: a class's rate is set from the
  alternative homozygotes only. It now stops when a round moves no rate by more than 1 part in
  10,000 of itself and no other number the reads determine by 1 in 10,000, warns at its cap of
  300 rounds, and reports the log-likelihood of the numbers it returns. **Measured:** on HG002
  at 30 reads a position (chromosomes 20 to 22) all 4 fits had stopped on a fall; the floor
  moved from 2.2628 to 2.2440 in 10,000 and the 14 other class rows by 0.17 in 100 or less; no
  genotype changed, one missed SNP fewer and one false indel more. On 16 tomato accessions at
  full depth 6 of 37 fits had stopped on a fall and 16 had run to the cap silently; class rows
  moved by 1.8 in 100 at most; no genotype changed. Samples under 15 reads a position do not
  run this fit. **Open, for the owner:** (a) real fits creep without end, because a
  heterozygote's two numbers (`h_k`, `v_RA`) are fixed by the reads only through one sum, so
  the tolerance is what ends them; fitting that sum as one number per class, or holding `v_RA`,
  would remove the creep; (b) the inbreeding-segment fit `fit_from` under a sample's own
  genotype frequencies (cohorts under 5 samples) also stops on a signed gain of a quantity its
  rounds need not raise; it keeps its best iterate, so it was not changed, and whether it stops
  on a fall on real data is not measured; (c) not measured: a whole genome, HG06807, a
  contaminated sample.
- **heterozygotes taken for misplaced reads** (branch `floor-hets`, on top of `misplacement-fit`,
  merged 2026-12-26 with the owner's agreement to the model change; report `doc/devel/reports/misplaced_reads_and_heterozygotes_2026-12-25.md`, spec
  `read_stray.md` §3.3, amendment of 2026-12-25). In a genome with many collapsed copies the fit's
  heterozygote slid to an alternative share of a tenth, and true heterozygotes were then read as
  homozygotes with half their reads misplaced. Now a heterozygote is stated half and half, the
  best-placed reads' share is measured only at sites whose reads all have the top mapping quality,
  and a share the reads do not support is refused by name (`floor_not_credible`). **Measured:** 63
  tomato accessions, 30 Mb: read groups with a share of 0.01 or more 28 of 72 → 0; confident
  heterozygous SNPs in the 18 accessions concerned 13,248 → 76,407 (`main` 67,435). HG002 and
  HG06807 (5 chromosomes, 30 reads): false SNPs 1,113 → 1,132 and 2,523 → 2,618, missed 3,377 →
  3,361 and 8,014 → 7,955; at equal false calls, missed SNPs change by −4,336 to +47. This closes
  (a) of the entry above. **Open, for the owner:** (1) 43 of the 63
  tomato samples now have inbreeding segments judged untrustworthy (33 before), which lowers the
  quality of their homozygotes (solved by finding the segments before the fit, topic 20: 63 of 63
  pass with all reads, 58 at 3 reads); (2) a read group of about 5 reads a position still gets a share
  of 0.04 to 0.1 in such a genome (Python copy, thinned reads), because the census keeps the fit's
  sites one read group at a time without positions; judging genotypes from the whole sample needs
  a census format change.
- **the small items the three reviews of 2026-12-25 left** (branch `review-small`, made from
  `review-tests`, in `main`, report commit 9ac39a517; report `doc/devel/reports/reviews/small_items_2026-12-25.md`). No
  call and no output file changes. Done: 8 spec sentences corrected after reading the code
  again for each (`local_autozygosity.md`, `parameters_file.md`), and `run_streaming.md` §6.1
  no longer describes two removed types as today's code; `call-from-alignments` and
  `generate-psps` **warn when the read filters dropped every read of a sample**, naming it and
  the reads each filter dropped, in one line whatever the cohort's size (`command_line.md`
  §7.2); the refusal of a parameters file fitted for other samples reads as one sentence;
  `scripts/ng_str_stutter_benchmark.sh`, `scripts/ng_str_accuracy/call_and_score.sh` and
  `benchmarks/cohort_groups/run_emissions.sh` run again (the first two call with
  `--no-inbreeding-segments`, the third runs `estimate-parameters`), each run for real on a
  simulated cohort of 5 samples on the laptop, none on the cohorts they were written for;
  `benchmarks/cohort_groups/emissions.py` reads the likelihood file today's pvc writes, which
  it refused; 11 tests for 10 of the 30 spec statements that had none and part of an eleventh,
  each failing against a wrong change. **Open, for the owner** (report §1.2, §4): whether
  `PVC_AUTOZYGOSITY_KEEP_EMISSIONS` should read its value (today `0` and the empty value keep
  the file; recommended: unset or empty off, `1` on, another word refused); whether the fitted
  run of the stutter benchmark should call with its own inbreeding segments (then `FIT_FROM`
  cannot copy a fit); the read counts of the new warning and of the run report count a read
  once for each kind of ground it lies over (4,526 for a file of 4,268 records). **Still
  without a test**: 19 of the 30 statements (all of `indel_read_end.md`'s and
  `parameters_file.md`'s). `to_toml.rs:676` waits for the next time the checksums are recorded.
- **review of 2026-12-23, the psp route** (merged e97230b0; review
  `doc/devel/reports/reviews/psp_route_2026-12-23.md`). Done: every `PVC_*` switch that is set is
  checked and written to the run log when a command starts (a value its switch does not take stops
  the run; `src/cli/environment_switches.rs`); thinning keeps each read pair's mask with its pair.
  Closed: two psp files of one build and input differ only in the header's creation time. The
  invariance oracle is clean at 9b47eaa5; `call-from-psps` holds about 1 MiB a sample (255 cloned
  tomato samples). **Built 2026-12-24: a psp records the
  twelve read-preparation settings, by the values in force, and the commit of the build that wrote
  it** (`doc/devel/ng/spec/run_streaming.md` §6.1, §6.2; no new format number). By the owner's
  decisions of the same day: `call-from-psps` and `estimate-parameters` **refuse a cohort whose
  files record different values of a setting**, naming the setting, the values and the files;
  **calling takes the read-end rule from the files**, not from `PVC_INDEL_READ_END`; a psp with
  no record (every psp written before that day) is not refused, is reported as "settings not
  recorded", and is called as written under `one-base`; such psps beside psps written under the
  read-level rule are refused. **Every stored psp has to be written again to be called with new
  ones, or to be called under the read-level rule**: harness runs with `FROM=psp` on stored psps
  are now runs under `one-base`. Files of several builds are a log line and no refusal. Left
  open: whether the VCF header names the settings too (it would move the recorded checksums).
  Open, for
  the owner: **the large-cohort recipe in
  `doc/user/recipes.md` step 4 is out of date** since the estimating lock (proposed text and a
  command-line option for the inbreeding-segments mode in the review, section 3; **rewritten
  2026-12-24: `estimate-parameters` estimates the segments, the calling jobs take no option**); ~~whether an
  unknown `PVC_*` name warns or refuses~~: it is refused since 2027-01-02 (owner; topic 21). Unmeasured on the psp route: thousands of real
  samples, 300 reads a position. Harness scripts must drop `PVC_FIXA`: the switch is gone
  and pvc refuses it.
- **review of 2026-12-23, shift check and the cohort abort** (merged bddb4976; review
  `doc/devel/reports/reviews/shift_check_and_group_posterior_abort_2026-12-23.md`). Fixed: the stop
  "posterior has no mass" in `call-from-psps` on a cohort in genetic groups (a sample with shares in
  several groups got a negative probability at a three-allele site, 2493955a; commit cfc4c59c was
  not this), and a second stop, `lgamma(0)` (63cb9865). **Still to do: rerun the 300-accession
  tomato cohort with the fix**, which was not checked on the real data. **Owner, 2026-12-24: a
  sample whose genotype probabilities come out impossible keeps stopping the run, and each such
  stop is a bug to fix (no `./.` in its place)**; membership rows are divided by their sum at
  load (built); the psp file records the settings its reads
  were prepared with (built); the read-level rule's specification
  (merged d65fb00b) and the large-cohort recipe: `estimate-parameters` estimates the inbreeding
  segments, so the recipe's calling jobs, one per chromosome, take no option
  (`doc/user/recipes.md`; the option `--inbreeding-segments` built that morning was removed the
  same day, topic 4). A psp
  written before 2026-12-23 carries the shift check's reach of 60 and does not say so. Also: the
  shift check's first test is twice as
  fast with the same output (f9dbca03), its 15% on read collection to be re-measured
  (with a profile: the switch that turned it off is gone); counting only
  bases of quality 10 or more towards the moved part was measured and rejected (branch
  `review-shift-scored-bases`); a base, mostly G, read where a read's qualities have collapsed is
  over-trusted (HG002 chr22:44594658), a matter for base-quality recalibration; two psp files from
  the same build and input differ in bytes.
- **the read-level indel rule is the default since 2026-12-22, "at least temporarily" (owner)**,
  on the genome measurement at 30x in HG002 and HG06807 (dv-gap's
  `doc/devel/reports/day_2026-12-22_readend_merged.md`); `PVC_INDEL_READ_END=one-base` gives the
  default before it. Not measured on a cohort. A psp written before it holds reads the rule never
  saw, and does not say so; one written from 2026-12-24 on records the rule (see 14). Since 2026-12-23 (240d60b8) the rule weighs each reading of a read end by how many
  of the sample's reads stand behind it; over the genome at 30x that removes 106 and 143 SNP errors
  and 66 and 140 indel errors more (dv-gap's `day_2026-12-23_readend4.md`). Left by that change:
  ends where the sample carries both an indel and a substitution. **Measured 2026-12-24
  (`doc/devel/reports/reviews/shift_check_qualities_on_rewritten_ends_2026-12-24.md`):**
  about one rewritten end in five kept base qualities the shift check lowered; giving them back
  (**the default since 2026-12-24, owner**; `PVC_SHIFT_RESTORE=off` for the earlier behaviour;
  recorded in the psp as `read-preparation-rewritten-ends-regain-quality`) finds 15 and 32 missed indel records at 30x and 14 and
  9 at 3x on five chromosomes of HG002 and HG06807, for 6 new false indel alleles in HG06807 at
  30x; SNPs unchanged but for 6 fewer errors in one run. Not measured on the genome or a cohort.
  Seen and not followed up: reads seem to pass through the read-level rule more than once while
  reads are collected (22.6 million judgements for 8.3 million reads, HG002 chr21). From **before adopting `PVC_INDEL_READ_END=reads`** (25; review
  `day_ports_indel_read_end_and_clips_2026-12-20.md`, tests A1–A3 there; fixed 2026-12-23, see
  `read_level_indel_rule_2026-12-23.md`): an end whose clip matches the reference is
  rewritten to an indel; right ends do not slide through a repeat; the queue of judged reads has no
  cap (about 27,000 reads at 10,000 reads a position); a rewritten read keeps its old misplacement
  weight. `PVC_CLIP_MISMATCH`, whose two defects were listed here, was removed on 2027-01-02.
- **review by running, second part, 2026-12-25** (branch `review-behaviour2`, in `main`, report commit 31e1bbfc9; review
  `doc/devel/reports/reviews/behaviour_groups_options_size_2026-12-25.md`): genetic groups, the
  optional paths, size and ploidy other than 2, on rick. Fixed: `resume-calling` removed the
  directory it was given when it held no resume point it could read, a results directory in the
  review (no call changes). No panic, hang or ill-formed file in 91 VCFs. **Open, for the owner:**
  (A) a genotype whose `PL` is 0 for every genotype is called from the prior or written `./.`
  according to the last bit of a sum, 22 genotypes in 10,000 of the 63 tomato accessions at 3
  reads a position; recommended, `./.` exactly when the written `PL` is all zeros — **decided so by
  the owner and built, 2027-01-02** (`vcf_output.md` §7.1); (B)
  `call-from-psps` at 504 samples takes 4.4 times the wall time of 252 for twice the CPU time,
  its workers waiting on one thread; cause not found, a profile of the main thread is the next
  step; (C) with groups, an inbreeding coefficient is written with the spread of its posterior
  over a grid of 0.01 as its standard error, 0.00002 for some samples — **solved, 4a530838**; (D) a cohort of 16 copies
  of one sample sends each of the fit's three starting points to the pass limit, 1 h 44 min for
  what the first shows; (E) `resume-calling` removed the scratch directory on a failure
  after the resume point loaded, unless `--keep-tmp-on-error` — **fixed 2027-01-02: a run that
  fails after calling keeps it, in all three commands** (`command_line.md` §7.5);
  (F) `DP` leaves out the reads over part of a repeat's window that the `PL` counts, so a record
  cut from the window can read `GQ` 37 at `DP` 0; say so in `vcf_output.md` or count them.
  Wording: a membership row is sometimes written with 16 decimals; `--ploidy 4 disagrees with …`
  advises a fit `estimate-parameters` refuses. Not covered: a real cohort of hundreds of samples
  (the size runs clone the 63 tomato psp files up to 1,008), a cohort over a whole chromosome.
  `estimate-parameters` at 1,008 cloned samples has since run to its end on rick (2026-12-26):
  5 h 48 min; the call with its parameters took 584 s and 818 MB.

### 15. Review of the exact posterior (2026-12-20): what is left

- **status:** open. Reviews: `doc/devel/reports/reviews/exact_posterior_core_2026-12-20.md` and
  `exact_posterior_groups_multiallelic_2026-12-20.md`. Fixed on `review-principled`: a mixed
  sample's sums underflowing to 0 / 0, which stopped a split-cohort run (cfc4c59c); sixteen or
  more groups stopping the run (46600698); a scan made quadratic by mixed samples (581e69f7);
  share moments outside a share's range at four or more alleles (69480c0a); guard tests at every
  ploidy, hundreds of reads, groups of one sample or none (da5ade40, cfc4c59c); the specs.
- **needs measuring before any change:** a mixed sample costs about 100 to 200 times a sample
  wholly in one group (about 7,500 exponentials at three groups, against the spec's "30 times"):
  the terms that do not depend on the sample could be computed once a point and group; the
  ancestral points take about 2,000 to 2,600 incomplete-Beta evaluations a site at three groups,
  against spec §7's 720; the core's per-sample loops read a table stored point by point.
- **nits:** at the floor seed (`--diversity 0`) the middle of the frequency range is dropped, a
  heterozygote probability of 1.3 × 10⁻¹⁵ against an exact 1.3 × 10⁻¹³, and the end rule's first
  moment is off by 4 in 100,000; Newton at its step cap reports the previous point's curvature;
  `END_WIDTH_MAX` never applies; the end rules allocate when the seed changes;
  the drift density is computed twice a point. (`WHOLLY_IN_ONE_GROUP` defined twice, and
  `prior.max(0.0)` hiding a NaN prior, fixed on `review-principled`.)
- **checked sound:** one group gives exactly what the two-allele core gives, at two alleles and at
  three or more; the single-group path stays finite beside 2,000 reference-only samples at the
  narrowest drift.

### 18. The same misread in several reads of one strand (2026-12-24)

Report: `doc/devel/reports/false_snps_10x_fitted_2026-12-24.md`. Seen in the accuracy suite of
`principled` (9b47eaa5) against `main` (165dbe91), HG002, GIAB reads, whole genome at 10 reads a
position, fitted parameters, SNPs by genotype match: false 34,092 -> 43,540, missed
185,928 -> 165,642.

- **Cause, measured:** `main` multiplied every base's error probability by a fitted factor of
  about 6 (`error_probability_multiplier`); since the base-quality recalibration `principled`
  writes 1, by design. `main`'s factor put back into `principled`'s file gives 33,215 / 186,503.
- **Not a loss of accuracy:** `principled`'s calls of QUAL 10.4 or more are 34,037 false and
  174,817 missed, 11,111 fewer missed than `main` at `main`'s false count. **But QUAL is too
  confident at the low end:** of its SNP calls with QUAL 10 to 15, 22 in 100 are at no truth
  variant (3 in 100 on `main`).
- **What the factor stood in for:** misreads are not independent between reads. At non-variant
  positions of chr20 at 60 reads, the same wrong base is in three or more reads at 224 positions,
  where independent misreads predict about one. Of the newly false sites, 84% have their three
  reads of the alternative allele on one strand (23% of the newly found true ones); the strand
  test charges nothing at three such reads or fewer, a limit set while the factor was in force.
- **Decided (owner, 2026-12-24): nothing changes in the model now.** A factor of 2 scores well
  and is not put back: nothing measures it, and choosing it for its GIAB score is tuning on the
  truth set.
- **Next design topic:** a term for the same wrong base recurring in several reads of one
  strand, measured from the data in the recalibration's first pass. One shallow sample cannot
  measure it alone (two reads sharing a base is what a heterozygote looks like at 8 reads); a
  deep sample or a pooled cohort can.
- **Before any design:** on the tomato cohort, check whether false singletons and
  low-frequency sites rose between `main` and `principled`. **Kimura's psp files are no longer
  mounted (owner, 2026-12-25: kimura is used for other tasks), so the check runs on the 63
  accessions on rick** (owner agreed): thin each accession to 3 and to 10 reads a position, call
  the cohort with `main` and with `principled`, call it at full depth, and count the variants
  seen in one sample at low depth that the full-depth calls of that sample do not confirm. The
  same run is the cohort check of the new defaults. The large cohort (thousands of samples) is
  not available: scale is measured on cloned samples only, for time and memory.
- **The tomato check is done** (2026-12-25, `doc/devel/reports/tomato_low_depth_singletons_2026-12-25.md`;
  63 accessions, 30 Mb of chromosome 1): SNPs called in one accession and not confirmed by its
  left-out reads go from 632 of 90,281 judged on `main` to 1,164 of 91,661 on `principled` at 3
  reads a position, and from 68 of 12,284 to 118 of 12,402 at 10. Of the ones only `principled`
  calls, with three or more reads, about two in three have them all on one strand.
- **Found by the same runs, and first in line:** at full depth the fit of misplaced reads takes
  heterozygotes for homozygotes with half their reads misplaced (fitted share 0.2 to 0.5 in 11 of
  72 read groups); SRS3394598 goes from 3,706 confident heterozygous SNPs on `main` to 0. Fixed
  2026-12-26 (entry "heterozygotes taken for misplaced reads").
- Not read, rick went down: the genome with a factor of 2, and the tandem-repeat regions at 10
  and 300 reads (`~/dv-gap-day/false-snps-10x/arms/` on rick).
- The suite compares the two callers at "all calls", which are different operating points: add
  a comparison at equal false counts or at a QUAL cut.

### 20. Duplicated and inbred segments found before the fits and the calling

- **status:** merged into `principled` on 2026-12-28 (e1eb44ba), in `main` since 2027-01-02 (93e245b7). What
  is left are the points marked *open*. The hidden-duplication
  filter stays at the end of the calling, with segments or without (owner).
- **why:** segments duplicated in some tomato accessions give false heterozygotes, and those make
  pvc reject the accessions' inbred segments: `estimate-parameters`' own check passes 20 of 63
  accessions. The hidden-duplication filter runs after the calling, too late to help, and removes
  the site for every sample.
- **what it is:** each psp keeps a summary of depth and heterozygosity along the genome, written by
  `generate-psps` in its one pass; a new command, between `generate-psps` and
  `estimate-parameters`, finds the cohort's duplicated and inbred segments. The carriers of a
  duplicated segment get `./.` there and the site stays for the others (owner agreed, 2026-12-26).
- **measured:** report `doc/devel/reports/segment_detection_2026-12-26.md` and plan
  `doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md`. Inbred segments
  pass in 63 of 63 accessions with all reads and 58 at 3 reads. Tomato, 30 Mb, all reads:
  heterozygous SNPs 172,474 today, 110,959 with the corrected duplication filter alone, 86,814 with
  the filter and the segments. Simulated cohort with varied duplications at 10 reads, missed
  variants: 5,309, 22,150 and 565.
- **the corrected filter is not to be adopted alone:** it misses more variants than today's in all
  six simulated runs.
- **filter and segments together (2026-12-27, report §10 and §11):** with segments the corrected
  filter is used, without them today's. After the detection was improved, tomato heterozygotes at
  full depth are 66,883 with the filter and 82,019 without it (299,192 without it before). In the
  simulated cohorts the filter removes no right genotype.
- **checks before the merge (2026-12-28, report §17):** outbred simulated cohorts failed at first
  (28,673 of about 230,000 windows wrongly called duplicated in a diverse cohort at 10 reads) and
  were corrected (477). A second tomato region and cohorts of 5 and 10 accessions work: with all
  reads and no filter, 60 Mb to the end of the chromosome goes from 239,206 heterozygotes to 57,686.
- **dropped (owner, 2026-12-28): segments for duplications the reference itself contains.** Where at
  least a quarter of the reads cannot be placed, the alternative base is in another copy at 68% of
  HG002's false heterozygotes and 77% of its true ones (HG06807: 46% and 64%), so it does not tell
  them apart. Report `manifest_duplications_2026-12-28.md`, on branch `dv-gap`.
- **differences between copies inside repeats: dropped (owner, 2026-12-28; report
  §18).** They would add 1 position for every 100 the detection already has inside
  duplicated segments, and could decide at most 3% of tomato's remaining heterozygotes with all reads
  and 1% at 3 reads, for a new psp version.
- **branch `refine-with-segments`, merged (2026-12-30, report §19 and §20):** genotype refinement
  works with the segments, `resume-calling` included. The benchmarks showed the merged detection
  calling 167 of 408 Mb of a simulated F2 at 1 read duplicated; now 0.75 Mb, and right SNP genotypes
  after refinement are 102,936, for 80,749 before and 102,861 without segments. In the tomato the
  calls are about as good as before. Worse than before: 220 carriers found for 240, of 324, in
  outbred cohorts at 3 reads, and 709 of the 27,376 heterozygotes of the outbred tomato accession
  that all reads confirm, lost at 3 reads.
- **built on branch `fit-with-segments`, merged 19e3b79e (2027-01-01): one step for the user** (owner).
  `estimate-parameters` looks for the segments before it fits, and writes them beside the parameters file;
  `call-from-psps` reads them from there. `detect-segments` is under `pvc dev`. Cohorts of fewer than five
  samples are fitted and called as before. Report
  [`one_step_segments_2027-01-01.md`](reports/one_step_segments_2027-01-01.md), which also has the changes
  the user guide needs.
- **built on branch `filter-stutter`, merged (a9de6e6a, 2026-12-31): the final filter allows for stutter**
  ([report](reports/filter_stutter_2026-12-31.md)). With segments it took stutter for an extra copy and
  dropped real one-base repeats: 43 records in a simulated cohort of 400 outbred samples, none
  without segments (report §20). It now expects of each sample the reads its repeat's fitted stutter
  moves between the listed alleles. The 11 records of chr1 it dropped score −6.6 to −2.2, for 7.8 to
  37.1 before (cut 5.95). Tomato, 4 Mb: 4 of 64 dropped repeats kept, none newly dropped. Open: the large
  benchmarks on rick (list in the report); loci that stutter more than their class.
- **open: a loss in the model of the duplications that stands for homozygous blocks that samples share**
  (review `segments_detection_2026-12-31.md`, M3). At each site where the copies differ, the chance
  that the sample's own copy has the same allele as the extra ones is left out, up to 1.1 log units
  against a duplication at each common variant. Of the 162 planted carriers of an outbred simulated
  cohort at 3 reads, 27 are missed because of it (121 found, 148 with that chance counted); about
  12 of those are in one 5 kb place whose count changes with almost any correction, the rest in
  five other places.
  Counting it calls 1.0 of the 5.9 Mb of homozygous introgressed blocks of an inbred cohort
  duplicated, for none today. The likely way out is a haplotype shared by several samples as a state of
  the place, like the duplication itself, in place of a loss at every site.
- **open, and to be done together with the one before: an error in favour of duplications that pays for
  part of that loss.** A window is judged at any density of differences, but the positions that only one
  sample shows and the cohort does not list keep the worth they have at the cohort's mean density
  (`any_density` in `src/segment_detection/fit.rs`). The exact form multiplies the likelihood at a density d by 1 + d x odds for each of
  them and averages over d; the product is a polynomial in d, so the average is exact. Tried on
  2026-12-31, tomato at 3 reads: 3,046 windows not confirmed by all the reads for 5,629, but 55,902
  confirmed for 61,557, and a 200 kb duplication of 29 accessions at 6.0 Mb falls from 4,491 windows
  to 1,341. With the chance that M3 leaves out counted too, it is back at 4,140.
- **open, traced 2027-01-01: a common duplication is lost as the rounds go on**, because of the loss
  described above (M3), which then feeds on itself. In a simulated outbred cohort of 150 samples at 3
  reads, one of 20 kb that 90 samples carry keeps 75, 32 and 8 carriers after 16, 30 and 60 rounds;
  with the left-out chance counted, all 90 at 40. Samples without it often have the other copy's bases, so the
  alleles are common and the loss is large. Counting it everywhere is no fix: 4.9 Mb wrongly called
  duplicated for 0.6, nearly all where some samples have an introgressed block. The limit of 16 rounds
  hides most of it (`reviews/perf_segment_detection_2027-01-01.md`, section 6).
- **closed 2027-01-01, not adopted: corrections for a haplotype that several samples share**, meant to
  recover that duplication. The corrected model keeps it, and an outbred cohort of 12 variants a
  kilobase ends with 2 kb wrongly called at 3 reads, for 36. But 150 outbred samples end with 2,067 kb
  for 653, and the tomato keeps 49,900 of the 62,473 windows that all the reads confirm. No
  combination tried beat today's model in every cohort
  (`reports/shared_haplotype_first_tests_2027-01-01.md`).
  Found on the way: in the 12-variant cohort at 3 reads today's model has 44 Mb wrong after 4 rounds and
  0.2 after 8, so the limit of rounds should not go much below 16.
- **open: the detection does not settle** (measured when the limit was 30 rounds) in the tomato block (63 accessions, 3
  reads) and in the outbred simulated cohort. In the cohort the edges of segments still move a few
  windows a round: it settles after 32 rounds and 44 more in the second pass, with 111 carriers for
  113. In the tomato about 45 of 504,000 sample windows still change per round after 80 rounds,
  between inbred genome and patches of another copy's reads, at the same few places; the totals barely
  move (61,359 windows confirmed for 61,396). It costs little today, but the second pass has nearly no rounds
  left when the first used them all. See the corrections in `segments_detection_2026-12-31.md`, Mi2.
- **open:** a place shared by 52 accessions at 0.92–0.94 Mb; time and memory at thousands of
  samples (estimated in `perf_segment_detection_2027-01-01.md`, not run); positions of the misplaced-read table's sites (needs a new census version);
  the SNP and indel fit is slow on outbred cohorts (over an hour
  for 4 Mb at 10 reads, 2 threads).

### 21. Cleanup, bug hunt and code quality (2027-01)

- **status:** in progress since 2027-01-02. The plan, its order and the state of every item are in
  `doc/devel/cleanup_plan_2027-01.md`
- **branch:** `cruft-removal`, from `main` 50d5d9f3; worktree `pop_var_caller-cruft-removal`

## Robustness table: every module against every kind of error

Each step of pvc has to stay right under every kind of error in the data, not only the module built
for it: the inbreeding-segment model, for example, can read contamination as heterozygosity. Rows are
kinds of error, columns the modules they can disturb. A cell is **handled, measured** only where a
report gives a number for that module under that error, and **fails** only where a report shows the
module's output wrong under it; **unknown** means no report says. Notes give the number and the
report (footnotes below). Filled 2026-12-07 from the reports; update a cell whenever a report moves it.

| kind of error | recalibration fit | allele-frequency and genotype prior | inbreeding: per-sample coefficient (today) | inbreeding segments (branch `windowed-f`) | contamination fit | calling's likelihood | hidden-duplication filter |
|---|---|---|---|---|---|---|---|
| **base qualities that misstate the error rate** | **handled, measured** — exact qualities give 0.9985 for 1; HG002 0.61–0.67 against 0.665 from the truth [1] | **handled, measured** — one-sample heterozygote : hom-alt ratio 4.1 → 2.6–2.8, truth 1.85 [4] | **unknown** — same fit as the prior; not measured on the coefficient | **unknown** — reads calling's likelihoods | **unknown** | **handled, measured** — HG002 30x misses 547 SNPs with the fitted multiplier, 542 with the truth's [1] | **n/a** — reads no base quality or read likelihood [14] |
| **misread of the base after a homopolymer run** | **unknown** — positions beside runs hold 450 of 3,440 repeated-error positions (HG002 30x); effect on the multiplier not isolated [1] | **unknown** | **unknown** | **unknown** | **unknown** | **handled, measured** — HG002 30x 598 → 551 SNPs missed at equal false [3] | **unknown** |
| **hidden duplication** (in the sample, not the reference) | **handled, measured** — 3 in 100 read pairs from a diverged copy: 1.012 for 1 (fit before the truncated one); truncated fit: unit test only [2][1] | **unknown** — one sample: hard ground lifts the ratio 2.4 → 2.8, copies not separated from true variants [4] | **unknown** | **handled, not measured** — the cluster state absorbs short heterozygous-looking stretches; cause not traced [6] | **handled, measured** — mismapping positions left out: tomato median 0.068 → 0.009 [13] | **fails** — filter off, 20,411 of 21,000 copy differences called (simulation) [10]; about 515 of tomato1's extra heterozygotes [9] | **handled, measured** — simulated cohort 20,411 → 86 false calls; one sample only 1,192 → 981; tomato's short copies not flagged [10][9] |
| **copies the reference has elsewhere** (paralogs) | **handled, not measured** — positions with many disagreeing reads are cut out of the fit [1] | **unknown** — as the row above [4] | **unknown** | **handled, not measured** — as the row above [6] | **handled, not measured** — same exclusion, causes not separated [13] | **handled, measured** — mapping-quality contrast removes 42 of 764 SNP errors, HG002 30x; 337 tomato calls whose minority reads fit elsewhere remain [12][9] | **handled, measured** — HG002 30x removes 83 false and 3 true on duplicated ground, 13 true and 1 false on clean ground [11] |
| **contamination** (reads from another plant) | **unknown** — tomato multipliers (median 1.08) sit above HG002's (0.61–0.67); cause not traced [1] | **unknown** | **fails** — contaminated inbred lines read 0.81–0.97 for 1.00, contamination fitted [5] | **handled, measured** — fitted contamination: two stopped tomato samples go from 36 and 24 switches a megabase to 2.6 and 0.3 [6] | **handled, measured** — recovered at 30x; about half too high at 10x; 0.005 never seen [8] | **handled, measured** (off by default) — tomato1 heterozygous calls in homozygous blocks 12,575 → 10,885 [6]; simulation 4,060 → 45 false at 30x [8] | **unknown** — flagged none of tomato1's 3,285 extra calls [7] |
| **population structure** (pooled frequencies fit no group) | **unknown** | **fails** — pooled frequencies: lowering the coefficient alone buys heterozygotes back at one false for every two or three true [5] | **fails** — outbred samples read 0.07–0.26 (three groups), 0.77–0.79 (shared donor), costing 1 to 5 in 100 of their heterozygotes [5] | **handled, measured** — simulated outbred samples judged not inbred, called as the true coefficient calls them [6]; shared-donor cohort measured only on an older build [5] | **handled, measured** — none invented at 38–48 samples, 0.007 at 10; a same-group contaminant read a third low [5] | **unknown** — only the contamination term reads cohort frequencies | **unknown** |
| **STR stutter** | **n/a** — the STR path does not use the multiplier [14] | **unknown** | **n/a** — fitted at non-repeat positions | **n/a** — the first pass skips repeat tracts [6] | **n/a** — non-repeat positions | **handled, measured** — simulated stuttering libraries, 93.6 in 100 STR segments right (50 samples, PCR, 15x) [15] | **unknown** |

Reports (in brackets, the branch the figures were measured on; paths under `doc/devel/reports/`
unless given; all are on `main` but 10, which is on branch `sim-dup-introg`):

1. [`em_next2_build_2026-12-07.md`](reports/em_next2_build_2026-12-07.md) (`em-next2`): §1 the truncated multiplier fit, §3 the repeated
   errors by context. HG002 chr20 at 3x/10x/30x; tomato1, 63 accessions.
2. [`multiplier_verification_2026-12-06.md`](reports/multiplier_verification_2026-12-06.md) §5 (`multiplier-check`): simulated 3 Mb library, 30x.
3. [`error_model_run_misread_2026-12-06.md`](reports/error_model_run_misread_2026-12-06.md) §1 (`em-next2`).
4. [`lowdepth_genotype_prior_2026-12-07.md`](reports/lowdepth_genotype_prior_2026-12-07.md) §3–§4 (`em-next2`): HG002 alone, 3x to 30x.
5. [`population_structure_2026-12-07.md`](reports/population_structure_2026-12-07.md) §1, §3 (`pop-structure`): simulated cohorts of 10 to 48 at
   3x and 10x; its segment figures are from `windowed-f` at 2e782290, before §12 of [6].
6. `windowed_inbreeding_2026-12-06.md` §11, §12.3–§12.8 (`windowed-f`): simulation of 1, 10 and 50
   samples at 3x/10x/30x; tomato1; tomato2 (59 samples, about 5x).
7. [`stray_reads_2026-12-07.md`](reports/stray_reads_2026-12-07.md) §1 (`stray-reads`).
8. [`stray_reads_simulation_2026-12-07.md`](reports/stray_reads_simulation_2026-12-07.md) §1, §3 (`stray-reads`): 38 samples over 6 Mb, 3x/10x/30x.
9. [`duplicated_copy_test_2026-12-07.md`](reports/duplicated_copy_test_2026-12-07.md) §1 (`stray-reads`): tomato1 at about 10x.
10. `sim_dup_introgression_2026-12-06.md` §1, §4 (`sim-dup-introg`): a simulated cohort of 30 and
    single samples, 3x/10x/30x. The filter also costs 171 of 281 true alleles inside the copies.
11. `ng_dup_filter_misses_2026-11-01.md` §1: HG002 chr20; at 5x it removed more true SNPs than
    false (94 against 26) before the later depth and pull fixes.
12. `fixA_badly_mapped_minority_2026-12-05.md` §1 (`candidate-main`).
13. `doc/devel/ng/reports/contamination_floor_and_duplicated_class_2026-08-13.md` §1–§2: 63 tomato
    accessions, August fit.
14. [`model_audit_2026-12-06.md`](reports/model_audit_2026-12-06.md) §1.2, rows 14 and 16 (`em-next2`).
15. `implementations/str_stutter_benchmark_first_pass_2026-10-10.md`: `main` of 2026-10-10, before
    the later STR fixes.

**Gaps worth closing first** (unknown or fails, where the error is common in tomato or HG002):

- **Contamination against the per-sample inbreeding coefficient** (fails): 10 of tomato1's 61 read
  groups and 18 of tomato2's 145 carry fitted contamination, and in simulation a contaminated inbred
  line reads as partly outbred even with contamination fitted.
- **Population structure against the prior and the per-sample coefficient** (fails): tomato cohorts
  carry wild introgressions shared by many plants, the shared-donor case; this is topic 8.
- **Hidden duplications against calling's likelihood** (fails): about 515 of the 3,285 extra
  heterozygous calls in tomato1's homozygous blocks are a duplicated copy, and the hidden-duplication
  filter flagged none of them (the copies are mostly under 1 kb).
- **Contamination against the recalibration fit** (unknown): the truncated fit keeps exactly the
  positions with a few disagreeing reads, where contamination shows; tomato is contaminated and its
  multipliers sit above HG002's.
- **Contamination against the prior** (unknown): contaminated samples' false heterozygotes feed the
  cohort's frequencies, and calling's contamination term is off by default.
- **Run misreads against the recalibration fit** (unknown): they are common in HG002 (450 of the
  3,440 positions with repeated errors at 30x sit beside runs of 4 or more) and enter the fit
  unmodelled.

## Smaller items

- **`--inbreeding` option** (open): today accepts any value; the owner's design is "0 (module off) or
  evaluate". Topic 4, which it waited for, is in `main`.
- **The STR path still counts overlapping mates twice** (open): about 1 read in 100 at 30x.
- **More false calls in HG002's tandem repeats than in `main` 165dbe91** (open; finding 11 of
  `reports/reviews/open_findings_2027-01.md`): 13,722 -> 15,328 false for 109,643 -> 108,032 missed,
  with fitted parameters (topic 19).
- **Simulation benchmark for sample-only duplications and introgressions** (open): branch
  `sim-dup-introg`, not merged; decide whether it joins the benchmark suite.

## Performance (after the accuracy work)

- **status:** branch `principled-perf` merged into `principled` 2027-01-02 (`38a798fb`; every output
  identical) and in `main` (93e245b7); the decision below is open. Report: `doc/devel/reports/reviews/performance_principled_2027-01-02.md`
- **measured 2027-01-02:** psp of human chromosome 20 at 30x 769 → 627 s; fit of 63 tomatoes 1,363 →
  1,012 s; calling them 24.3 → 18.3 s; calling 63 tomatoes from alignments 3.7 → 2.1 GB
- **owner to decide:** whether the bases beside repeats keep entering the base-quality totals. Leaving
  most of them out would save up to a quarter of psp generation on small human regions, and moves the
  parameters slightly, so it needs an accuracy run (section 5 of the report)
- **items:** calling about 2.2x slower on em-next than candidate-main; the stray-read term about 1.9x on
  tomato; psp generation +9 to 17 in 100 with the clipped-base rescue; the tomato scaling check (20, 50,
  100 accessions) becomes a priority here; the windowed estimator's first pass at 5,000 samples.

## Closed

- **Clipped-base rescue at 30x, clip at the read's start only** — dropped 2026-12-07: on the whole
  genome at 30x the full rescue gains 640 SNPs at equal false calls; owner agreed to keep it at every
  depth.
- **Single-sample inbreeding estimation** — dropped 2026-12-07 (owner): earlier research found no
  confident estimate; pvc's main use is cohorts.
- **Per-quality recalibration now** — postponed 2026-12-07, built since (topic 9, below).
- **Overlapping mates that disagree** — done 2026-12-20 (24fb193f; the 0.8 factor is gone from the code
  since 2027-01-02): the better mate was kept at 0.8 of its quality; the measurement suggested a better
  rule ([`mate_overlap_2026-12-07.md`](reports/mate_overlap_2026-12-07.md)).
- **Windowed spectrum and the spectrum-shape research** — closed 2026-12-15 (owner), measured and not
  built: a region's own spectrum did not improve the calls (topic 11, `sfs_shape_2026-12-10_r.md`).

The closed topics, whole, under the numbers the reports cite:

### 1. Merge candidate-main into main

- **status:** done. Merged into main as bd3d1c77 (2026-12-07). Output-check baseline re-recorded on it
  (95cf64b7).
- **depth series (last gate), against the same candidate without the rescue:** the simulated
  inbreeding cohort is identical in accuracy; on HG002 chromosome 20 and the HG002/HG003/HG004 panel
  no row loses more than 0.002 F1, and 28 rows gain more (all SNPs at 5x and 10x)
- **branch:** `candidate-main` (165dbe91); rick worktree `pop_var_caller-candidate-165d`
- **what it is:** fix A, the allele-balance step, the shared-difference rule (version 2, with the
  walked-regions fix), the 0.99 inbreeding cap, the decision log, the clipped-base rescue
- **measured:** whole genome 10x, gap to DeepVariant 54,800 → 20,114 SNPs at equal false calls; whole
  genome 30x, the rescue gains 640 SNPs at equal false calls; trio within 5 errors of main;
  tandem-repeat regions better than main at 5x-30x. Reports: `merge_candidate_2026-12-06.md`,
  `softclip_rescue_2026-12-06.md`, `combined_tr_shift_2026-12-06.md`,
  `improvement_branches_status_2026-12-07.md` §1

### 8. Population structure in the allele-frequency prior

- **status:** done. Built on branch `cohort-groups` as genetic groups, merged into `principled`
  (83af2177, 2026-12-10) and in `main` since 2027-01-02 (93e245b7). Its review is topic 17, closed too.
- **branch:** `pop-structure` (laptop worktree `pop_var_caller-pop-structure`) holds the first
  measurements and was not merged; `cohort-groups` holds what was built
- **what it is:** the cohort's pooled allele frequencies describe no group when the cohort has
  groups (Wahlund effect): outbred samples look inbred (0.07-0.26 at F_ST 0.25; 0.77-0.79 with a
  shared donor), costing 1 to 5 in 100 of their heterozygotes. A general prior problem, not an
  inbreeding one.
- **measured:** report [`population_structure_2026-12-07.md`](reports/population_structure_2026-12-07.md); design note
  [`population_structure_prior.md`](ng/spec/population_structure_prior.md) (not built)
- **options:** the owner's PCA on two-allele psp observations plus clustering into groups (admixed
  samples need soft membership); the continuous version the contamination fit already uses (each
  sample's frequency from its PCA position). Either way, calling, the inbreeding estimate,
  contamination and the segment model must change together. Needs a stricter test for how many
  PCA axes are real.
- **researched 2026-12-08 (branch `cohort-groups`, report `cohort_groups_2026-12-08.md`, nothing
  built):** from pvc's first-pass genotype likelihoods, no called genotypes. How many axes: the
  zero-diagonal Wigner rule never found structure in a single simulated group (10 to 200 samples, 1x to
  30x, inbred, noisy or error-prone batches) and found it at F_ST ≥ 0.05; it misses F_ST 0.01 and all
  structure at ≤ 10 samples. Tracy–Widom and a parametric bootstrap over-call. Soft membership
  (NGSadmix) and continuous coordinates (PCAngsd) give the prior the same (3x, 50 samples, F_ST 0.25:
  88,864 / 88,443 true heterozygotes found against 83,440 pooled and 89,661 true); hard groups are worse
  for admixed samples; small groups need their frequencies pulled towards the cohort's. By region: 50
  to 1,600 common sites a window depending on F_ST; no false regional axes on pvc's own 50-sample
  simulation psps; tomato has local structure in every window and no few shared histories. tomato1
  groups identical at 3x and full depth. No accession labels exist to compare with.
- **owner decided 2026-12-08:** build the genome-wide version, Wigner rule + soft membership; plan
  `doc/devel/ng/impl_plan/cohort_groups_prior.md`. One common marker per stretch of genome, 5,000
  stretches (report §9); the groups are called *genetic groups*, `group` in code.
- **step 1 done (bde8637e):** `[population_structure]` in the parameters file (format 11), read into
  the run's parameters; nothing uses it.
- **step 2 done (4fee84d4, review fixes 54f3c682):** `estimate-parameters` fits the groups by default
  (module `src/genetic_groups/`) and writes each sample's shares; calling ignores them. VCF records
  identical to main on the code-quality oracle; tomato1 → 3 groups, tomato2 → 2, matching the report.
- **merge test done (4e2211e4, owner 2026-12-09):** groups whose F_ST is below a break-even computed
  from their size and depth are merged (plan §9.6). Tomato's groups are at F_ST 0.55–0.80, far above;
  nothing merged.
- **step 3 done (88bc6028, owner 2026-12-09):** calling builds each sample's prior from the groups
  it shares, pulled 10 chromosomes towards the pooled frequency; inbreeding measured against the
  groups. One-group runs byte-identical (oracle); tomato16 (2 groups) changes.
- **step 4 done (plan §11):** simulations, a cohort-size sweep and 100 tomato accessions against
  main. At F_ST 0.25, 48 samples, 3x: +779 of 22,282 outbred true heterozygotes, +210 false.
- **step 5 done (owner 2026-12-10):** Wigner margin stays 1.5; minimum cohort 15 samples; pull 10.
- **merged:** see the status above.

### 9. Per-quality recalibration

- **status:** done. Built as the base-quality recalibration (0ccfb2df; the class of bases that extend a
  run, a83f4491 and a353f449), in `main` since 2027-01-02 (93e245b7). Samples under 15 reads a position
  keep their stated qualities. Spec `doc/devel/ng/spec/base_quality_recalibration.md`; its review is topic 16.
- **what it was, before it was built:** a correction per base-quality value instead of one multiplier. With qualities made
  exact from the truth it gained at most about 2 in 100 of missed SNPs at 10x. Owner: try about 4
  quality buckets. Report: [`multiplier_verification_2026-12-06.md`](reports/multiplier_verification_2026-12-06.md) §9

### 16. Review of the base-quality recalibration (2026-12-21)

- **status:** closed 2026-12-21. **Owner's decision: the thresholds read whichever quality is at hand
  where the rule is applied; the difference is expected to be small.** At all seven places that is
  the recalibrated quality, since the run-class correction rewrites the read's qualities in place,
  so the code stays as it is. Review: `doc/devel/reports/reviews/base_quality_recalibration_2026-12-21.md`;
  the counting, the tables and the two routes were found sound (3,000 random cohorts: every table
  monotone, quality 0 charged an error of exactly 1).
- **what was decided:** the run-class correction rewrites a base's quality in place
  (`read/quality_errors.rs`, called from `read/left_align.rs`), and seven places that compare a
  quality with 20 then read the rewritten value: the low-base-quality penalty's test
  (`locus_generation/mod.rs`, used in `open_record.rs`, `fast_column.rs`,
  `clipped_snp_evidence.rs`), the misplacement comparison (`read/misplacement.rs`) and the indel
  read-end rule (`indel_read_end.rs`). With HG002's correction for a base extending a run of 4 or
  5, stated qualities 20 to 24 become 13 to 17, so such a base now counts as low quality: its
  variant is charged once by the larger error in the likelihood and again by the low-base-quality
  QUAL penalty. Those thresholds were set on stated qualities; reading the stated ones would mean
  keeping a second copy of every read's qualities.

### 17. Review of the genetic groups (2026-12-21): two decisions

- **status:** closed: the owner took both decisions on 2026-12-21. Review:
  `doc/devel/reports/reviews/genetic_groups_2026-12-21.md`.
  Found sound: the same groups at any thread count and sample order, shares never negative and
  summing to one, no NaN at markers without reads, 1 to 14 samples one group, the parameters file
  read back reproducing the run. Fixed: a pair with a zero break-even never merged (ac0789a8);
  group numbering following sample order (89fb8642).
- **inbreeding against the groups at very low depth, done (owner, 2026-12-21):** each sample's
  coefficient against its groups is now its posterior mean under the cohort's own distribution of
  F, fitted from every sample's likelihood on a grid (`genetic_groups::inbreeding`; the plan's
  §10.2 has the figures). It replaced each sample's own maximum, which put outbred simulated
  samples at 0.2x at F up to 0.29 and one at 0.05x at 0.99, and the two-read floor built before it
  the same day; the joint fit was measured as a fallback and found inflated by the groups
  (2,000,000 drawn positions of outbred samples: without groups 0.003 on average at 3 reads a
  position, and 0, 0.03, 0.04 and 0.10 at 0.2 reads, each ± about 0.09; at F_ST 0.25, 0.18 on
  average at 3 reads and 0.12 to 0.25 at 0.2 reads). Tomato: three samples move from 0,
  0.23 and 0.57 to about 0.9, where the joint fit puts them; the median moves from 0.99 to 0.96.
- **uneven depth and the axes, left as is (owner, 2026-12-21), revisit if a real mixed-depth cohort
  shows a false split:** the rule that keeps axes above noise assumes
  every sample is equally noisy. In one unstructured simulated population with a few deep
  samples among many shallow ones (for example 10 at 30x among 390 at 3x), an axis appeared in
  19 of 26 runs, up to 2.7 times the noise edge; the merge step then removed every resulting
  split, the narrowest at F_ST 0.17 against a break-even of 0.19. Scaling each sample's dosages by
  its own noise would fix the cause but changes the axes of every cohort, so the simulations and
  tomato1/tomato2 would need rerunning.

### 19. Accuracy of `principled` after the misplaced-read fix (2026-12-26 and 27)

- **status:** closed: measured, nothing pending but the false calls in tandem repeats, which are under
  *Smaller items*. The accuracy suite on rick with `principled` 28032e73 (pvc
  59f86354), against `main` (165dbe91), `principled` of 24 December (9b47eaa5) and DeepVariant.
- **HG002, whole genome**, wrong calls plus missed variants, SNPs and indels, by genotype match:

  | reads a position | parameters | `main` | 24 December | now | DeepVariant |
  |---|---|---:|---:|---:|---:|
  | 30 | defaults | 49,402 | 48,210 | 48,210 | 38,672 |
  | 30 | fitted | 49,972 | 46,221 | 46,116 | 38,672 |
  | 10 | defaults | 298,822 | 288,988 | 288,982 | 287,490 |
  | 10 | fitted | 305,887 | 291,944 | 291,941 | 287,490 |

- **The fix itself moves little here:** at 30 reads with fitted parameters, 594 more false SNPs and
  711 fewer missed. At 10 reads almost nothing, as expected: the misplaced-read table is fitted only
  from 15 reads a position.
- **False SNPs above `main`:** 30 reads, defaults, 10,545 -> 11,921; 10 reads, fitted,
  34,092 -> 43,538 (topic 18 has the cause of the second).
- **The other benchmarks, false plus missed:** chromosome 20 with defaults 36,509 -> 35,502, fitted
  36,462 -> 35,567 (DeepVariant 35,836); the panel 1,307 -> 1,275 and 1,390 -> 1,311 (DeepVariant
  1,301); `inbreeding_sim` within 0.4 % of `main`.
- **Worse than `main`:** HG002's tandem-repeat regions with fitted parameters, false calls
  13,722 -> 15,328, for missed 109,643 -> 108,032 (DeepVariant 12,012 and 105,655).
