# STR edges: telling a real length change from stutter when the evidence is spread across reads

Research on branch `str-edge-pooled`, from `code-quality` at b27bef70. It answers the five
questions of `doc/devel/reports/reviews/str_edge_research_handoff_2026-11-30.md`, which follows
`issue1_str_neighbour_split_2026-11-28.md` and `str_edge_after_issue1_2026-11-30.md` (cited
below as *the issue 1 report* and *the after-issue-1 report*). When it was written no code had been
merged; §5.3's lone-remainder rule was built and merged afterwards (§9.1, merge fe6ad227). The
scratch builds used for §5 and §9.2 are described in §7 and §9.2, and their patches are kept out
of git.

## 1. The answers

**A SNP that completes a repeat unit.**

- **What separates a real allele from stutter** is the read's own flank. A read that carries the
  SNP came from a copy whose run is longer than the tract, and it should be scored with the
  stutter of that longer run. At HG002 chr7:100,179,264 that is the stutter of an 18-base run, not
  a 13-base one, about five times as likely to add a base. That single change makes 7 extra-unit
  reads in 58 look like stutter, and 5 in 5 look like an allele, with no count or threshold of its
  own (§2).
- **Where it would live:** in the STR emission (the likelihood of each read given each candidate
  length). The caller already looks stutter up by the candidate's repeat count, not the
  reference's. What it lacks is the bases beside the tract: a candidate and an observation are the
  tract's bases only (§2.2).
- **What it costs:** one new per-observation field in the psp (how many bases beside the tract
  continue the repeat in that read), so every psp is written again, plus one more key in a lookup
  the emission already makes (§2.3).

**The range.**

- The emission decides per read, so it behaves the same in a cohort of one or of thousands.
- At 3 reads a position a single sample has one or two SNP-carrying reads. The change then shifts
  the odds by the ratio of the two stutter rates, about 5-fold at chr7, and the call stays
  uncertain, with a low GQ, as it is today. It cannot turn a weak call into a confident wrong one
  (§3).

**Pooling across samples.**

- The cohort allele-frequency fit pools whatever the per-sample likelihoods say. Its only input
  is each sample's genotype likelihoods.
- So it pools the right evidence once the emission is right, and needs no new evidence of its
  own. Today it inherits the wrong stutter rate and cannot correct it (§4).

**Treating a misread last base as partial**, measured with a scratch build on HG002 and the
stuttering benchmark (§5):

- **As the brief stated it, it does more harm than good.** The read was made partial at every
  tract where rule 2 left a one-base or one-error remainder. That lost 2 to 6 HG002 tracts more
  than it fixed at each depth.
  - A remainder seen in many reads of a tract is usually real.
  - Making those reads partial removes every complete read of the allele, so the allele is never
    offered.
- **Restricted to a remainder seen in a single read of the tract**, it fixes chr6:10,870,621 and
  chr10:38,115,067 and loses nothing:
  - HG002: +1, +2 and +1 tracts at 5×, 30× and 50×;
  - the 50-sample stuttering cohort: net +3 genotypes in 150,000.
- **chr17:7,312,110 is not fixed by any variant.**
  - At 300× none of the 16 reads that span the run shows the truth's reference-length copy.
  - GIAB's small-variant set leaves the site outside its confident regions.
  - The truth there should be checked before chr17 is counted as a caller loss (§5.4).

**The simulator** (§6):

- Making it stutter the run a flank SNP creates is a contained change to one function.
- On its own it would measure nothing. The simulator's flank SNPs join a repeat at about 1
  segment in 900, and then add at most a base or three. A SNP that adds five bases, as at chr7,
  cannot occur.
- Measuring the joined-run stutter needs a new option that plants such SNPs. Its default would be
  off, so every existing figure stays byte-identical.

### The options, ranked

| # | option | what it fixes | what it risks | cost | across the range |
|---|---|---|---|---|---|
| 1 | **Make a lone misread remainder a lower bound** (§5.3) | chr6:10,870,621 and chr10:38,115,067 on HG002; net +3 genotypes in 150,000 on the stuttering cohort | 2 simulated genotypes turned wrong for 5 turned right; none on HG002 at three depths | Small: a test in rule 2's caller on the STR path. No format change; output changes | Per sample and per tract. One read at 3× is a third of the evidence, and 5× gained 1. At several hundred reads a misread recurs, so the rule stops acting and today's behaviour holds. Cohort size plays no part |
| 2 | **Score each read's stutter at the run its own flank makes** (§2) | chr7:100,179,264 at 30× (PL 3 against 0 today; the change moves it about 7 PL units, *estimated, not built*); the shape at every depth and cohort size | A real SNP-plus-unit allele seen in one or two reads becomes less likely, by the ratio of the two stutter rates. 88 HG002 tracts at 30× carry such an allele and must be measured | Medium: a psp field (psps are written again), the count in the STR path, a third key in the stutter lookup and the stutter fit | Per read: the same at 1 sample and at thousands; uncertain but honest at 3×; decisive at several hundred; the cohort fit pools it with no change |
| 3 | **Simulator: stutter the joined run, and an option to plant joining SNPs** (§6) | Nothing in the caller; it is what lets option 2 be measured on a cohort with truth | None with the option off; with it on, a run's every figure moves | Small: `build_haplotype` and one key | — |
| — | Not recommended: a candidate-selection test for the SNP shape (§2.4); a HipSTR-style haplotype model now (§2.4); making *every* suspicious remainder partial, or dropping the read (§5.2) | | | | |

**My recommendation:**

- Build option 1 if the owner wants chr6 and chr10. It is small and measured, but the gain is 1
  or 2 tracts in 21,416.
- Do not build option 2 yet. It is the right place for the SNP shape, but nothing has measured
  what it costs at the 88 HG002 tracts with a real SNP-plus-unit allele.
- The next step is a scratch build of option 2, measured on HG002 at 5×, 30× and 50×, followed by
  option 3 to see it on a cohort.

## 2. A SNP that completes a unit: what separates the two stories

### 2.1 The reads of one haplotype, not one read, carry the difference

The after-issue-1 report (§3.2) showed why one read cannot tell the stories apart:

- **Stutter:** a copy carrying only the SNP, whose run is longer and slipped once.
- **A real allele:** a copy carrying the SNP plus one more unit.

Both give the same bases. What differs is how often the SNP's reads carry the extra unit:

- nearly always, for a real allele;
- at the longer run's stutter rate, for stutter.

That rate is the right yardstick. The 13-base tract's rate is the wrong one:

| site | reads with the SNP that carry the extra unit | stutter expected for the tract's run | for the run the SNP makes |
|---|---|---|---|
| issue 1, case 1 (P1_02) | 5 of 5 | low (an `(AC)9`) | low (an `(AC)10`) |
| HG002 chr7:100,179,264, 300× | 7 of 58 (12%) | 2 in 83 (2.4%, measured on the other copy's `T13`) | about 12% (the 7 in 58 themselves) |

(The counts are from the after-issue-1 report, §3.1.)

The reporter's 5 of 5 is far above any stutter rate. The 7 of 58 at chr7 is far above the
`T13` rate but is what an 18-base run produces.

### 2.2 The statistic is the likelihood the caller already computes, with the right run length

A separate count is not needed. The STR emission (the probability of a read's observed tract
given a candidate length) already prices each length difference by a stutter rate. It already
looks that rate up per candidate, by the candidate's repeat count, not the reference's
(`src/calling/inference/repeat_tract_parameters.rs:359–364`), because "a read's chance of
slipping is a property of the tract it was copied from, and that is the candidate allele"
(`src/calling/likelihood/ssr_emission.rs:25–31`).

**What goes wrong is the length it looks up.** A candidate is the tract's bases only
(`ssr_emission.rs:60–61`), and its repeat count is the length of those bases divided by the
period (`src/calling/allele_candidates/ssr.rs:1262–1264`). A copy whose flank SNP joins four more
`T`s to a `T13` tract is therefore scored as a `T13`, at about a fifth of its real stutter.

**The fix:** score each read at the run *that read* shows.

- Its tract length is the candidate's.
- To that, add the bases beside the tract that continue the repeat in that read.
- A read without the SNP adds none and is scored exactly as today.
- A read with it adds the joined bases.
- Both candidates of a genotype are then scored for that read with the joined-run rate. That is
  right, because the read's flank says its copy carries the SNP, whichever length that copy has.

Then, per read, the length difference is priced:

- `bp_diff` at `ssr_emission.rs:742` stays the tract difference;
- `context.stutter.probability(bp_diff, period)` at `ssr_emission.rs:747` comes from the stratum
  of the joined count instead of the candidate's count.

**What it does at chr7, 30×.** The caller calls `T13/T14` at GQ 6, with PL `3,0,52`:

- `T13/T13` is only a factor of 2 less likely than the heterozygote.
- Two of the 8 complete reads show `T14`, and one of them carries the SNP (the after-issue-1
  report, §4.2).
- Scoring that read at the 18-base run's rate makes it about 5 times likelier under `T13/T13`.
  That is about 7 PL units, more than the 3 that separate the two genotypes today.

This is an estimate from the measured rates, not a build. At 300× the caller already writes
no STR record at chr7 (that is, `T13/T13`), so the 300× call needs no fix.

### 2.3 What it costs

- **The STR path** counts, per read, the read bases before the tract's first base (and after its
  last) that continue the unit, up to the 15-base flank the path already holds.
  - It reads only the read and the reference, as rule 1 does (`src/locus_generation/tract_edge.rs`).
  - It is a few comparisons per read.
- **The psp** needs the count per observation.
  - Observations with different counts can no longer be tallied together.
  - The format today stores no flank bases except a deleted-base count, `FlankDeletion`
    (`src/locus_generation/mod.rs:646–651`).
  - `FlankDeletion` was added as one sparse field at the end of each record, with the edge-deletion
    allele (commit 5f9b2677).
    The joined count would follow the same pattern.
  - The caller keeps no backward compatibility (`src/psp/header.rs:494–497`), so every psp is
    written again.
- **The emission** gains the joined count as a third key in its stutter lookup. The lookup is a
  small table by period and repeat count (`ssr_emission.rs:31–33`).
  - The extra contexts number one per joined count seen at a locus, which is rarely more than two.
- **The stutter fit** should read the same count, so that reads from a joined run train the
  stratum of the joined run, not the tract's.
  - Today they inflate the tract's stratum slightly. At 13 HG002 tracts in 1,000 that is a small
    effect, not measured here.

### 2.4 The two other places considered, and why not

**Candidate selection.** A test there would refuse a length whose supporting reads all carry the
SNP and number no more than the joined run's stutter predicts.

- STR candidate selection has no such test today. It promotes a length on its own read share and
  "nothing here reads a neighbour" (`allele_candidates/ssr.rs:581–588`).
- Such a test needs the same per-read field as the emission change.
- It decides yes or no where the emission weighs.
- At 3× it cannot decide, so it would have to fall back to today's behaviour.
- It would duplicate, worse, what the emission does.

**A haplotype model in HipSTR's style.**

- The candidates would be the flank SNP with each tract length, and every read would be aligned
  to each.
- It is the general answer: it also writes the SNP and the length change as one allele, which the
  issue 1 report (§4(b)) deferred.
- It needs a haplotype aligner on the STR path, and candidates multiply with the cohort's flank
  SNPs.
- It is too large for one tract in 21,416 at one depth.

## 3. The range

| | 1 sample | thousands of samples | about 3 reads a position | several hundred reads |
|---|---|---|---|---|
| **Joined-run stutter in the emission** | Works: decided per read | Works; cost grows with reads only; the frequency fit pools it (§4) | One or two SNP-carrying reads. The change moves the odds by the ratio of the two rates (about 5-fold at chr7, about 1.5-fold for one joined base of a homopolymer). The call stays low-GQ, as today | Decisive: 7 in 58 against 5 in 5 |
| **Candidate-selection test** | Works at 30× and above | Needs a cohort pass over SNP carriers | Cannot decide; must fall back | Works |
| **Lone-remainder lower bound** (§5.3) | Works | No cohort effect | Measured at 5×: +1 tract | Stops acting once a misread recurs; today's behaviour holds |

**The emission change is the one with an answer at every corner.** At 3× it gives a call no
more confident than today's: two readings of one or two reads that differ by a factor of 5 stay
within about 7 PL units of each other.

**It has a cost at the low end.** A real SNP-plus-unit allele seen in one read is about 5 times
less likely after the change than before. At one sample at 3× that can tip a correct `0/1` to
`0/0`, at low GQ. In a cohort, the frequency fit can recover it from other carriers. This is the
risk that must be measured at HG002's 88 tracts with a real SNP-plus-unit allele before adoption.

## 4. Pooling across samples

**The machinery exists, and it pools only what the likelihoods give it.**

- The STR allele frequencies are fitted by EM over the cohort (`run_frequency_loop`,
  `src/calling/inference/summarise_condition.rs:790–860`).
- Each sample is scored against the others' expected copies, leaving itself out
  (`summarise_condition.rs:834–838`).
- Its input is each sample's genotype-likelihood rows, computed once before the loop
  (`summarise_condition.rs:2212–2216`).
- No per-read evidence reaches it.
- A per-locus re-fit of the stutter rate existed and was deleted (owner, 2026-11-28;
  `summarise_condition.rs:2199–2209`).

**So pooling needs no new cohort evidence if the emission is right.** Take a thousand SNP
carriers at 3×:

- With the joined-run rate, each gives a weak likelihood for the right answer, and the fit adds
  them up.
- With today's rate, each gives a weak likelihood for a `+1` allele. The fit then raises that
  allele's frequency and makes it more likely in every carrier. It cannot tell "a real allele in
  every carrier" from "12% stutter in every carrier", because it never sees reads.

**The read counts the brief proposes ("reads with the SNP and the extra unit, per sample")
cannot be formed today.**

- STR observations name no reads: their chain ids are empty (`src/locus_generation/mod.rs:540–542`).
- The SNP's generic record and the STR record are not linked except through a widened
  edge-deletion record (`src/run/edge_deletion_gathering.rs`).
- The joined-run count of §2.3 makes these counts unnecessary: the read's own flank does the
  linking.

## 5. The misread last base: partial instead of refused

### 5.1 What was tested

Rule 2 of the issue 1 fix splits an insertion on the tract's last base after its leading whole
units. When the remainder is one misread base, the units count as a length change. The two tests
for a suspicious remainder are the after-issue-1 report's:

- **one base:** the remainder is one base;
- **one error:** the remainder is no longer than one unit and differs from the repeat's next
  bases at exactly one base. This also catches chr1:204,112,502's real `CT`.

Rule 2 itself was left as it is on both paths. Only the STR path's use of a flagged read
changed, in one of three ways:

- **lower bound:** the read becomes a partial observation held from the left flank, meaning "the
  allele is at least the units this read showed". This is how the caller already uses a read that
  runs out inside a tract;
- **dropped:** the read gives no observation;
- **lone, lower bound:** the lower bound, but only when the flagged read is the only one at that
  tract in that sample.

The tests flag several reads at most tracts they touch: 111 reads at 20 tracts (one base) and
221 at 51 (one error), on HG002 at 30×.

### 5.2 Every read flagged: more harm than good

The neighbourhood comparison covers the tract and 10 bases either side. It judges the DNA
written, wherever a record puts it. The table gives the change in tracts right on it, against
today, over HG002's 21,416 tracts:

| test, treatment | 5× | 30× | 50× |
|---|---|---|---|
| one base, lower bound | −2 | −3 (1 right, 4 wrong) | −4 (0 right, 4 wrong) |
| one error, lower bound | −4 | −5 (2 right, 7 wrong) | −4 (3 right, 7 wrong) |
| one base, dropped | −2 | −3 | −5 |
| one error, dropped | −5 | −6 | −6 |
| **one error, lone, lower bound** | **+1** | **+2 (2 right, 0 wrong)** | **+1 (1 right, 0 wrong)** |
| one base, lone, lower bound | 0 | +1 | 0 |

**Why the flagged reads lose.** At the tracts that turned wrong, the remainder is real and every
read of the allele carries it. Making them all partial leaves the allele with no complete read,
and only complete reads make a length a candidate. Examples at 30×:

- **chr11:96,149,417 `A16`.** Every read of the long allele ends in the same extra base. Today
  that is called right in the neighbourhood comparison. With the reads made partial, no STR
  record is written.
- **chr12:51,201,535 `A10`.** The allele `A12` had 13 reads. With 12 of them partial, the call
  becomes `A13` on the one read left.

The tract comparison (the tract's own bases only) rose by 3 to 6 tracts in every flagged arm.
Those are tracts where a real flank base, moved off the tract, now leaves the tract at the
truth's length while the DNA as a whole is wrong. That is why this report uses the neighbourhood
comparison.

**On the stuttering benchmark** (50 samples at 15×, 150,000 genotypes, 7,076 wrong today):

- one base, lower bound: 1 turned right, 0 wrong;
- one error, lower bound: 5 right, 2 wrong;
- one error, dropped: 2 right, 1 wrong.

That is better than refusing the split (1 right, 11 wrong, after-issue-1 report §7.1). But the
simulator plants no real base after a repeat, so it cannot show the loss HG002 shows. One sample
at 30× and at 3× (3,000 STR segments) changed nothing in any arm.

### 5.3 A lone remainder: a small, clean gain

Restricting the lower bound to a flagged read that is alone at its tract in its sample keeps
chr6 and chr10 and none of the losses:

- **HG002:** chr6:10,870,621 turned right at 30×, chr10:38,115,067 at 30× and 50×, and
  chr19:45,954,856 at 5×. Nothing turned wrong at any of the three depths.
- **The stuttering cohort:** 5 genotypes turned right and 2 turned wrong. The 2 are a `(GTTTT)15`
  and a `(TC)13`; I did not look into them.
- **One sample, 30× and 3×:** no change.

**This is pooled evidence in the small:** the other reads of the same tract and sample decide
whether a remainder is a misread. It needs nothing beyond what the STR path holds when it
measures a tract.

### 5.4 chr17:7,312,110 is not a remainder problem

No variant fixes it. The truth (GIAB tandem repeats v1.0.1) writes `C>CTTTTTTT`, `0|1`: one copy
`T20`, one `T27`. At 30× the caller's allele depth for `T20` is 0. At 300×:

- the 16 reads that span the run between unique flank sequence show 8 `T26`+`AAA`, 5 `T27`+`AA`
  and 3 others of the same total length;
- none shows `T20`;
- GIAB v4.2.1 has the site outside its confident regions for HG002, HG003 and HG004.

The build before the issue 1 fix was "right" there because it counted the `T26`+`A` reads at the
reference length. That needs checking against the truth before chr17 is counted as a loss. It
may be a truth-set error like chr9:114,630,279.

## 6. The simulator change

**What the simulator does today.**

- It stutters each copy by its allele's repeat count. `build_haplotype` records each stutter site
  with `repeats: allele.repeats` (`examples/ng_str_stutter_benchmark.rs:3367–3373`).
- A flank SNP keeps its donor allele's count (`:2236`).

**The contained change** is to that one line: give a `FlankSnp` copy the repeat count of its
joined run.

- Count it on the copy's bases outward from the tract, while each base equals the base one
  period away.
- The stutter site's span (`pure_span`) would widen the same way, so a slip can land in the
  joined run.
- **The truth files do not change:** the truth VCF and `segment_alleles.tsv` read
  `allele.repeats`, not the site's.
- **One unit test changes:** it expects each site to carry its allele's count (`:4641`).

**What it does to existing figures.**

- Reads use one random stream per sample (`sample_seed`).
- A copy that stutters at a new rate draws a different number of times, so every later read of
  that sample changes.
- Samples that carry a joining SNP get new reads genome-wide. Samples that do not stay
  byte-identical.
- At today's frequency that is a few samples per cohort, so the figures move by noise.

**Why it is not enough.**

- The simulator plants a flank SNP beside 1 segment in 10, at a distance of 1 to 30 bases, with
  a uniformly random new base (`:2225–2235`).
- Only a SNP on the base touching the tract can join the repeat, because the base between flank
  and tract is chosen to differ from the motif (`append_spacer`, `:2027–2031`).
- The flank behind it carries no more than two copies of any unit (`append_aperiodic`,
  `:2044–2047`).
- So a joining SNP occurs about once in 900 segments and adds one to three bases.
- The simulated stutter rate rises only about 1.5-fold per homopolymer base below 16 repeats, and
  not at all above (`stutter_rate`, `:545–555`; `PLATEAU_REPEATS`, `:180`).
- chr7's shape (four `T`s behind a `G`, and a SNP joining them to a `T13`) cannot be produced.

**What measuring option 2 needs.** A new key, for example `flank_join_share`, would plant a short
run of the motif behind the boundary base and a SNP on that base that joins them.

- It follows the `hard_bundle_share` pattern: no random draw is spent when the share is 0, so
  default runs stay byte-identical (`:3107–3111`).
- With it on, the cohort's whole random stream shifts, so such a run is its own benchmark, not a
  variant of the default.

## 7. How this was measured

**The scratch build** is `code-quality` at b27bef70 plus a patch kept at
`tmp/scratch_remainder_partial.patch` in this worktree (git ignores `tmp/`).

- The patch adds a test of rule 2's remainder, run on the STR path before the rewrite, and
  applies the chosen treatment after classification.
- Environment variables choose the arm: `PVC_SCRATCH_GUARD` (`onebase` or `oneerror`),
  `PVC_SCRATCH_REMAINDER` (`partial` or `drop`) and `PVC_SCRATCH_LONE`.
- With none set, the patched code flags no read, so the baseline arm is today's caller.
- Built with native cargo in the `profiling` profile (release code without link-time
  optimisation). Nothing in `src/` is committed.

**HG002.** GIAB's HG002 tandem-repeat truth (v1.0.1) over its Tier 1 regions, at 5×, 30× and
50×, called as the benchmark suite calls pvc:

```
call-from-alignments --defaults --call-satellites --refine-genotypes off --threads 4
```

- The reference, regions and tract list are the after-issue-1 report's.
- Scoring used the same scratch copy of `benchmarks/lib/tract_qual_experiment.py`, which writes
  both the tract and the neighbourhood verdicts, with `--truth-errors`.
- chr7 was also called at 30× and 300× with `--explain-loci`.
- The chr17 read counts are spanning reads of the 300× BAM matched between the flank sequences
  `TTAGTC` and `TTCAATC`.

**The stuttering benchmark.** The after-issue-1 report's `design=pcr` cohorts, already
simulated and mapped with minimap2 `-ax sr`:

- 50 samples at 15× (3,000 STR segments);
- one sample at 30× (3,000 segments);
- the same sample downsampled to 3× (`samtools view -s 7.1`).

The 30× and 3× cohorts here have 3,000 segments, not the 12,000 of that report's §7. Each arm
was called with `call-from-alignments --defaults --threads 4` and scored with
`benchmarks/suite/lib/stutter_score_callers.py`.

**Option 2 was not built.** Its effect at chr7 is estimated from the call's PL and the measured
rates (§2.2).

## 8. What this does not cover

- **Option 2's cost at real SNP-plus-unit alleles.** 88 HG002 tracts at 30× have one, and the
  change makes their extra-unit reads cheaper to explain as stutter. It needs a scratch build.
- **Hundreds of reads a position.** Only chr7 was called at 300×. The lone-remainder rule's
  behaviour there follows from its construction, not from a measurement.
- **Cohorts of hundreds or more.** The largest cohort here is 50 simulated samples. The pooling
  argument of §4 is from the code, not measured.
- **Bundles**, which neither rule touches (the after-issue-1 report, §6.3).

## 9. Measured after this report (2026-11-30)

### 9.1 The lone-remainder rule, built

Commit 3b0bfd97 (branch `str-edge-lone-misread`) builds §5.3's rule:

- rule 2 now reports whether the bases it leaves on the edge look like the next unit misread;
- the STR path turns that read into a lower bound only when it is the only such read of the
  sample at the tract.

It reproduces the scratch arm exactly:

- **HG002, `call-from-alignments --defaults`:** the same three tracts turn right (+1 at 5×, +2
  at 30×, +1 at 50×), none turns wrong, and no tract's verdict differs from the scratch arm's.
- **The 50-sample simulated cohort at 15×:** the VCF records are identical to the scratch arm's
  (6,108 records), so the result is the same, 5 genotypes turned right and 2 wrong in 150,000.

### 9.2 Joined-run stutter (option 2), scratch build

**It changes almost nothing, and it does not fix chr7.** The scratch build:

- counts, per read, the bases beside the tract that continue the unit, less those the reference
  continues, out to 15 bases a side;
- carries that count per observation through the psp and the cohort merge;
- scores the read at the stutter of the candidate's repeat count plus that many units.

The patch is kept outside the history, in the main checkout's `tmp/str_edge_pooled/scratch_joined_run.patch`; it is not for merging.

**How it was run.** Psp mode on HG002 (`generate-psps`, `estimate-parameters`, `call-from-psps`),
since `--defaults` gives every repeat count the same built-in stutter and the change could do
nothing there. The joined-run arm called with the baseline's own fitted parameters, so the fit
is identical and only the scoring differs. A control (the scratch build with the count off)
gave the baseline's VCF exactly.

**The one-sample fit's rates.** HG002's fit at 30× gives a `T13` a one-unit-longer slip in about
0.8 reads in 100 and a `T18` about 2.2 in 100: a ratio of about 2.7, not the 5 that §2.2 took
from the raw 300× read counts.

**Tract verdicts, joined-run arm against the baseline (both with the lone-remainder rule):**

| depth | turned right | turned wrong | net (tract) | net (tract ± 10 bases) |
|---|---|---|---|---|
| 5× | 2 | 2 | 0 | −1 |
| 30× | 1 | 3 | −2 | 0 |
| 50× | 2 | 0 | +2 | +2 |

Two of the three 30× losses are at tracts where the truth has no unit-completing SNP. At
chr13:47,712,572 (3 reads with a joined run) and chr6:10,870,621 (1, a tract the lone-remainder
rule had fixed), the joined reads are flank errors that the change scored at a longer run's
stutter. The third, chr6:145,683,269, is a real SNP-plus-unit allele (18 joined reads), the
risk §3 named.

Reads with a joined run are common: 2,684 tracts have at least one at 30×, against about 400
where the truth has a unit-completing SNP. Most come from sequencing errors in the flank.

**chr7:100,179,264 at 30× stays a false heterozygote.**

- All 5 reads that carry the SNP were counted as joining 5 units.
- `T13/T13` moved from 16 to 13 PL units behind `T13/T14`.
- One of the two `T14` reads does not carry the SNP. Two longer reads out of 16 are not stutter
  at the `T13` rate, so scoring the SNP's read differently cannot make the call `T13/T13`.

**Verdict: not worth building.** The gain is within ±2 tracts of noise at each depth. The one
case it was designed for is not fixed. It also needs a psp field and a key in the stutter fit.
