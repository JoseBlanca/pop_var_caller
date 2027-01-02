# Known, unsolved defects of pvc, ranked (2027-01-02)

Item 2.1 of the [cleanup plan](../../cleanup_plan_2027-01.md). A survey: no code was changed and
nothing was run. Code read at commit 4c96718e, branch `cruft-removal`. Switches are still being
removed there, so each citation names the function as well as the line.

## Summary

**The documents still hold 19 defects of pvc that are not solved, and a list of small ones.** The
worst are silent: pvc ends normally, and the result is worse than it should be.

- **A sample sequenced deep, but spread over several lanes, may lose heterozygotes.** pvc learns how
  many of a lane's reads belong elsewhere in the genome from that lane alone, and about 5 reads a
  position are too few in a genome like tomato's. The wrong estimate has been seen. Its effect on
  the calls has never been measured, and it should be measured first.
- **QUAL is too high for weak SNPs whose reads are all on one strand.** At 10 reads a position in
  HG002, 22 in 100 SNP calls with QUAL 10 to 15 are false. You postponed this on 2026-12-24.
- **In thousands of samples, the final filter cannot see a duplication that one sample carries.** The
  rarest duplication it considers is carried by 1 sample in 250. Tens or hundreds of samples are not affected.
- **In outbred cohorts at 3 reads a position, a quarter to a third of the carriers of a
  duplication are missed, in simulation.**
  Several corrections were tried and each made another cohort worse.
- **Two causes can throw a long run away.** Long deletions that overlap in a chain stop it, and
  `resume-calling` deletes the finished calling if its last step fails, for instance on a full disk.

**What agents can do now without changing any output:** defects 13, 17 and 19, and
the second part of 5. They can also prepare 16 (your approval of the text) and 18 (one comment in the
parameters file changes).

**What needs your decision**, with my recommendation:

1. Defect 1: measure it on HG002 and a tomato split by lane. Yes, before anything else here.
2. Defect 6: `resume-calling` never deletes its directory after a failure. Yes.
3. Defect 7: write `./.` when the reads say nothing about the genotype. Yes.
4. Defect 5: when deletions chain past 5,000 bases, leave out the read that passes the limit, count it
   and continue. Yes.
5. Defect 3: finer frequency grids in the filter. Test them first on a simulated cohort of thousands:
   they correct the score, but may not be enough to remove the site.

"Read" below means that I read today's code and the defect is still there. "Quoted" means that I
repeat a document and found no later commit or document that solves it. No defect was reproduced for
this survey.

## 1. Defects, by harm to the user's results

| | defect | who is affected | seen or measured | does the fix change calls? | basis |
|---|---|---|---|---|---|
| 1 | Misplaced reads estimated from one shallow lane | deep samples on several lanes | wrong estimate yes, calls no | yes | read |
| 2 | QUAL too high for misreads repeated on one strand | all; measured at 3 and 10 reads | yes | yes | numbers quoted, strand test read |
| 3 | Duplication in one of thousands of samples not filtered | cohorts of thousands | on the score only | yes | read |
| 4 | Duplication carriers missed | outbred cohorts at about 3 reads | yes, simulated | yes | read |
| 5 | Valid reads stop the run | mostly long reads | frequency unknown | no, for runs that finish today | read |
| 6 | `resume-calling` deletes finished calling | any large run with a late failure | behaviour read | no | read |
| 7 | Genotype written with no evidence | shallow cohorts | 22 genotypes in 10,000 | yes | read |
| 8 | Contamination overestimated by half | runs with `--sequencing-batches`, 10 reads | yes, simulated | yes | quoted |
| 9 | Both mates of a pair counted at STRs | short fragments | about 1 read in 100 | yes | read |
| 10 | Misplaced-read table depends on the region fitted | fits on part of a genome | yes | yes | quoted |
| 11 | More false calls in tandem repeats than in the old `main` | HG002, fitted parameters | yes | yes | quoted |
| 12 | Overlapping mates: reference read lost at a deletion | short fragments | indirectly | yes | read |
| 13 | `call-from-psps` mostly waits at 504 samples | hundreds of samples | yes | no | quoted |
| 14 | GQ too low at sites with 3 or more alleles | 2 to 6 shallow samples | yes | GQ only | quoted |
| 15 | A position no other sample covers counts as 1/4 reference | small or sparse cohorts | no | slightly | read |
| 16 | User guide silent on duplicated segments | every cohort of 5 or more | n/a | no | read |
| 17 | `--ploidy` message advises the impossible | ploidy other than 2 | n/a | no | read |
| 18 | Parameters file describes its table wrongly | readers of the file | n/a | no | read |
| 19 | Work that grows with the square of the lanes | samples with very many lanes | no | no | read |
| 20 | Small inaccuracies, listed together | rare | partly | mixed | mixed |

### 1. A deep sample on several shallow lanes: misplaced reads estimated from too few reads

- **Scenario.** A tomato accession has 20 reads a position, 5 from each of four lanes, and each lane is
  a read group. Where the reference has collapsed two copies into one, a heterozygote covered by 5
  reads of a lane often shows one reference read or none. The estimate takes it for a homozygote with a
  misplaced read. Calling then believes too many reads are misplaced, and gives true heterozygotes less
  support. Nothing in the output warns of it.
- **Evidence.** Random halves and quarters of the reads of real tomato read groups, in a Python copy
  of the estimate
  ([report](../misplaced_reads_and_heterozygotes_2026-12-25.md)): a group with 7 reads at its median
  site goes from a misplaced share of 0.003 to 0.038 with half of its reads and 0.114 with a quarter.
  HG002 stays at 0.0005 or less. Shares near 0.3 are refused by pvc; 0.04 to 0.1 are
  not. **The loss of calls at 0.04 to 0.1 has not been measured.** At 0.2 to 0.5, before the fix of
  2026-12-26, accession SRS3394598 went from 3,706 confident heterozygous SNPs to 0.
- **Code.** The 15 reads a position required are those of the whole sample
  (`SampleRoute::of`, `src/parameter_estimation/misplacement_table.rs:1060`, called in
  `misplacement_shapes`, `src/run/psp_caller.rs:329`), but each read group is then estimated alone.
- **Fix.** Judge each site's genotype from all the reads of the sample. This needs positions that the
  psp does not keep today, so psps would have to be written again. **Needs the owner.**
- **What would show it works.** HG002 and a deep tomato, each with its reads dealt into four read groups,
  give nearly the calls of the same reads in one group. The same runs on today's code measure the
  harm, and come first.

### 2. QUAL too high when the same misread recurs on one strand

- **Scenario.** At 10 reads a position, three reads carry the same wrong base, all on the forward
  strand. pvc counts them as three independent errors, which is very unlikely by chance, and writes a SNP.
- **Evidence.** [Topic 18 of `todo.md`](../../todo.md),
  [HG002 report](../false_snps_10x_fitted_2026-12-24.md) and
  [tomato report](../tomato_low_depth_singletons_2026-12-25.md). HG002, whole genome, 10 reads, fitted
  parameters: false SNPs rose from 34,092 in the old `main` to 43,540, while missed ones fell from 185,928
  to 165,642. Of the SNPs with QUAL 10 to 15, 22 in 100 are at no true variant, for 3 in 100 before. In 63
  tomatoes at 3 reads, SNPs seen in one accession and not confirmed by its other reads rose from 632 of
  90,281 to 1,164 of 91,661.
- **It is not a loss of accuracy.** At the same number of false SNPs, pvc now misses 11,111 fewer. The
  harm is to a user who trusts QUAL as written.
- **Code.** The strand test (`strand_and_read_position_penalty`,
  `src/calling/quality/artifact_correction.rs`) charges nothing at three reads of the alternative allele
  or fewer.
- **Fix.** A term for the same wrong base recurring on one strand, measured from the data. **Needs the
  owner**, who decided on 2026-12-24 to change nothing until it is designed. It would work if false calls
  per QUAL band match what QUAL says, in HG002 at 10 reads and in the tomatoes at 3.

### 3. A duplication in one of thousands of samples is not filtered

- **Scenario.** In 5,000 samples, one carries an extra copy of a gene. The copies differ at a base, so the
  sample looks heterozygous. The final filter should remove the site and keeps it.
- **Evidence.** At 30 reads a position and 5,000 samples, such a site scores −30.3; with a grid that
  reaches 1 in 10,000 it would score about +2.9
  ([review](dup_filter_and_local_inbreeding_2026-12-24.md)). Only the score was computed, not a cohort. The
  review found 300 samples unaffected.
- **Code.** `src/paralog/model_params.rs:32-45`: 200 even steps of allele frequency, and carrier
  frequencies from 0.004 to 0.6. They are used by `ParalogScorePrecompute::new` and
  `polymorphic_duplication_log_likelihood` (`src/paralog/locus_score.rs:336` and `:734`), with segments
  or without.
- **The search for duplicated segments has a similar limit** (my reading, not measured): the shares of
  carriers it tries start at 0.02 (`CARRIER_SHARES`, `src/segment_detection/cohort.rs:107`), 20 samples in
  1,000. A sample can still be found by its own evidence.
- **Fix.** Logarithmic grids that start near one chromosome in the cohort. This may not be enough alone:
  the filter removes a site above a cut that it sets for each cohort, and in one simulated cohort of 400
  samples the cut was 5.95, above +2.9. **Changes calls: owner.**
  It would work if a simulated cohort of thousands loses the planted site, and small cohorts do not get worse.
  Item 2.2 of the cleanup plan.

### 4. Carriers of a duplication missed in outbred cohorts at 3 reads

- **Scenario.** A 20 kb duplication is carried by 90 of 150 outbred samples at 3 reads a position. pvc
  recognises 75 of them or fewer; the others keep false heterozygotes there.
- **Evidence**, simulated ([topic 20](../../todo.md), [review](segments_detection_2026-12-31.md),
  [performance review](perf_segment_detection_2027-01-01.md)): 121 of 162 planted carriers are found in
  one cohort, and 27 of the 41 missed are lost to one simplification;
  in another comparison, 220 of 324 are found. In the 20 kb case, 75, 32 and 8 carriers are left
  after 16, 30 and 60 rounds of the search; pvc stops at 16.
- **Code.** The simplification is explained in `src/segment_detection/cohort.rs:727-738`; the limit of
  rounds is `most_rounds`, `src/segment_detection/mod.rs:155`. Where the copies differ, the chance that the
  sample's own copy has the same base as the extra one is left out. Counting it marks 1.0 of 5.9 Mb of
  introgressed blocks of an inbred cohort as duplicated, for none today.
- **Fix.** None known. The corrections tried until 2027-01-01 each made some cohort worse. I recommend
  leaving it, and stating the limit in the user guide. **Owner.**

### 5. Valid reads stop the whole run

- **Scenario A.** One read has a deletion of 4,000 bases, and another a deletion of 3,000 that starts inside
  the first. Together they pass the limit of 5,000 bases for one record, and the run stops, for every
  sample. A single read with a deletion of 5,000 or more is already dropped and counted.
- **Code.** `WalkerError::RecordTooWide`, raised in `widen` and `open_new`
  (`src/locus_generation/pileup/open_record.rs:2125` and `:2207`). The message tells the user to leave the
  region out. Listed in the [follow-ups of November](code_quality_2026-11-26/FOLLOWUPS.md). Never counted
  on real data; I expect it mostly with long reads.
- **Fix.** Leave out the read that passes the limit, count it and continue. Runs that finish today do not
  change. **The owner chooses** what is left out. A test with two such reads would show it.
- **Scenario B.** An allele with an insertion of more than 65,535 bases beside an STR, where pvc joins a
  deletion at its edge, aborts the program (`src/run/edge_deletion_gathering.rs:963-970`, three
  `expect`). Only possible with long reads; not reproduced. **Agents can fix it**: leave the two records
  unjoined.

### 6. `resume-calling` deletes hours of finished calling

- **Scenario.** A run with refinement stops after the calling, with its directory kept. The user runs `resume-calling`,
  the disk fills while the VCF is written, and pvc deletes the directory. The calling must be repeated.
- **Code.** `src/cli/resume_calling.rs:179-182` takes over the directory and removes it on failure, unless
  `--keep-tmp-on-error` was given; the removal is `RunScratch::drop`, `src/cli/calling_run.rs:1426`. The
  only failure that keeps it is a refinement over its memory budget.
- **Fix.** Never delete it after a failure. The VCF does not change, but the documented behaviour does, so
  it **needs a yes from the owner**; then agents can do it. A test that makes the last step fail and resumes
  again would show it.

### 7. A genotype is written although the reads say nothing

- **Scenario.** The reads of a sample support every genotype equally: `PL` is 0 for all. Some such genotypes
  are `./.` and others are called from the cohort's frequencies, depending on the last binary digit of a sum.
- **Evidence.** 63 tomatoes at about 3 reads, 2 Mb: 5,417 of 2,449,188 genotypes (22 in 10,000) are called
  this way, 1,473 of them with a non-reference allele; 9,469 that look the same are `./.`
  ([review](behaviour_groups_options_size_2026-12-25.md), §3.3). Their GQ is low.
- **Code.** `reads_said_nothing`, `src/calling/quality/mod.rs:717`, asks for exactly equal numbers.
- **Fix.** `./.` exactly when the written `PL` is all 0. **Changes calls: owner.** It works if no record has
  a called genotype beside an all-zero `PL`.

### 8. Contamination overestimated at 10 reads

Simulated samples with 0.06 of foreign reads are given 0.085 to 0.091 at 10 reads a position, and the right
value at 30. One sample with 0.02 among 10 was given 0.115 ([topic 6](../../todo.md)). Contamination is only
estimated when the user gives `--sequencing-batches`. Cause not known, so the first step is to trace it.
Too much assumed contamination should cost true heterozygotes (inferred, not measured). **Changes calls: owner.**

### 9. Both mates of a pair are counted at STRs

Where the two mates of a fragment cover the same repeat, they count as two independent reads. This is about
1 read in 100 in HG002 at 30 reads ([report](../mate_overlap_2026-12-07.md)); short fragments have more. The
genotype looks better supported than it is. The STR path has no code for mates
(`src/locus_generation/ssr.rs` and `ssr/`), and the user guide says that mates count once without naming
this exception (`doc/user/methods.md:117`, `doc/user/error_sources.md:85`). Fix: count the pair once, as
for SNPs. **Changes calls: owner.** Until then, agents can propose a sentence for the guide.

### 10. The misplaced-read table depends on the region it is fitted on

In HG06807, the chance that a read of mapping quality 20 to 29 is misplaced is 0.013 when fitted on five
chromosomes and 0.029 on the genome ([review](estimate_parameters_route_2026-12-23.md)). A user who fits
on one chromosome and calls the genome gets other qualities. Leaving out sites with twice the usual depth did
not help. **A question of model: owner.** Until then the advice is to fit on the whole genome.

### 11. More false calls in tandem repeats than in the old `main`

HG002 with fitted parameters, in the tandem-repeat regions: false calls 13,722 → 15,328 and missed
109,643 → 108,032; DeepVariant has 12,012 and 105,655 ([topic 19](../../todo.md)). The sum is almost equal.
Cause not studied.

### 12. Overlapping mates: a reference read can be lost at a deletion

pvc decides which mate represents the fragment at the first position that both cover, and keeps the
decision for the whole record. Suppose one mate crosses all the bases of a deletion and shows the reference, and
the other starts at the last base with a better quality. The second is kept, it does not span the
record, and the fragment no longer counts for the reference. How often this happens was not counted; at any position,
2.9 reads in 100 in HG06807 and 1.0 in HG002 are the second mate of a read already there
([review](day_ports_mate_overlap_and_calling_rules_2026-12-20.md)). Code: `mate_overlap_losers` in
`src/locus_generation/pileup/open_record.rs:663` and `resolve_mate_overlap_at_pos` in
`genome_walk.rs:2214`. **Changes calls: owner.**

### 13. `call-from-psps` mostly waits at 504 samples

Going from 252 to 504 samples takes 4.4 times the time for twice the processor time, with 4 threads and
cloned tomato psps; the workers wait for one thread ([review](behaviour_groups_options_size_2026-12-25.md)).
Cause not found. The performance work of January did not measure this size. Next step: a profile of the main
thread. **Agents can do it**, if the output stays identical; `rick` needs the owner's word.

### 14. GQ too low at sites with three or more alleles, in small shallow cohorts

With 2 to 6 shallow samples, the probability of a genotype can be 0.37 away from the exact one: a GQ of about
4 where the exact sum gives 10. The called genotype did not change in the cases measured
([review](tests_of_the_older_new_code_2026-12-25.md), §1.3). Code:
`src/calling/inference/exact_posterior/minor_alleles.rs`. **Owner**: accept and state it in the specification
(recommended), or compute it exactly for few samples.

### 15. A position that no other sample covers counts as 1/4 reference

To judge foreign reads, pvc asks how common the reference allele is in the other samples. Where no other sample
has reads it uses 1/4, instead of leaving the position out (`reference_in_foreign_over`,
`src/parameter_estimation/joint/reference_in_foreign.rs:74`; `frequency_without_sample`,
`src/parameter_estimation/leave_one_out.rs:11`). It matters only in small or sparse cohorts; one sample alone
uses a stated value. Effect not measured. **Changes parameters slightly: owner.**

### 16 to 19. Messages, documentation and speed

- **16. User guide.** `doc/user/` never mentions duplicated segments, the `./.` they cause, the
  `.segments.tsv` file or `--no-duplicated-segments`, all of them the default from 5 samples. A user will see
  missing genotypes with no explanation. The text is ready in
  [`one_step_segments_2027-01-01.md`](../one_step_segments_2027-01-01.md) §7; the guide is in the owner's
  voice, so agents only prepare it and the owner approves it.
- **17. Ploidy.** When `--ploidy` disagrees with the parameters file, the message says "or fit the cohort at
  {asked}" (`src/cli/calling_run.rs:198`), which `estimate-parameters` refuses. Correct the message.
- **18. Parameters file.** Its comment says that the misplacement table is read "under
  PVC_READ_STRAY=on" (`src/calling/parameters_file/to_toml.rs:677`); it is read by default. Calls do not
  change, but the file's text does, so the recorded checksums must be made again: do it together with the
  next change that moves them.
- **19. Lanes.** `rows_of` (`src/cli/estimate_parameters/misplacement.rs:287`) compares every read group with
  every other. Time not measured; replace it with a lookup.

### 20. Small ones

- `DP` 0 beside `GQ` 37 at records cut from a repeat's window: 13 genotypes in 3 records of 63 tomatoes.
  `DP` leaves out reads over part of the repeat that `PL` counts. Document it or count them: owner. Quoted.
- A base read where a read's qualities have collapsed, mostly G, is trusted too much (HG002
  chr22:44594658). Quoted.
- The filter allows for the stutter of a repeat's class and not of each repeat, so a repeat that stutters
  more than its class can still be dropped ([report](../filter_stutter_2026-12-31.md)). Quoted.
- The same sample given several times hides its own duplication; 16 copies of one sample make the fit last
  1 h 44 min. Quoted.
- The search for segments stops at its limit of rounds before it settles; about 45 of 504,000 tomato windows
  still change each round. Quoted.
- Inbreeding along the genome, older model: across a gap longer than both kinds of segment the state is
  swapped (`transitions`, `src/calling/local_inbreeding/model.rs:316`). It now decides segments only with
  `--no-duplicated-segments`. Read.
- A short left end of a read, with a substitution inside a repeat, is not rewritten as a deletion. The
  correction tried lost a true 34-base deletion. Quoted.
- Group shares are sometimes written with 16 decimals (`src/genetic_groups/mod.rs:483`). Read.

"posterior has no mass" still stops a run (`exact_posterior.rs:619`, `groups.rs:1296`,
`minor_alleles.rs:804`, under `src/calling/inference/`). The owner decided to keep it: each case is a bug to
fix. No unsolved case is known.

## 2. Questions of model or design

- Should the chance of a misplaced read depend on the kind of region? (defect 10)
- Should the penalties of site quality count a doubtful read as less than one, as the likelihood does?
- Should `--inbreeding` accept only "off" or "estimate", as the owner designed?
- Should the bases beside repeats keep entering the base-quality totals? Leaving most out saves up to a
  quarter of psp generation on small human regions.
- Should the VCF header name the read-preparation settings of the psps?
- Should the samples that contribute no evidence get the cohort's inbreeding (0.495 in the case seen)?
- What should one sample alone, or fewer than five, do about duplicated segments? Today nothing is looked for.
- Should an edited parameters file still find its segments file? Today it is called without segments.
- Should a haplotype shared by several samples be part of the duplication model? The tests until 2027-01-01
  were not adopted.
- Topics 2, 3, 5 and 7 of `todo.md`: drop them? Item 3.4 of the cleanup plan already asks.

## 3. Measurements never made

- **Calls of a deep sample split into lanes** (defect 1). First.
- **The 300-accession tomato cohort after the fix of "posterior has no mass"** (2493955a). The real cohort that
  failed was never run again.
- Real cohorts of hundreds or thousands of samples; large cohorts at 300 reads. The largest run is 1,008
  cloned files.
- The search for duplicated segments at thousands of samples: time and memory are only estimated.
- How often overlapping deletions stop a run with long reads (defect 5).
- The threshold of 15 reads for estimating misplaced reads from a sample's own reads.
- The read-end rule for indels, and the base qualities given back after it, on a cohort.
- The left-end correction on a cohort, at 3 reads and on a genome.
- The new stop rule of the misplaced-read fit on a genome, HG06807 and a contaminated sample.
- The filter that allows for stutter, on the large benchmarks (list in its report).
- Accuracy of contamination together with genetic groups or segments.
- Runs interrupted or out of disk at each step.
- 181 deliberate wrong changes that no test catches, and 19 statements of the specifications without a test.

## 4. Solved or overtaken

| finding | solved by |
|---|---|
| Heterozygotes taken for misplaced reads, and the endless creep of that fit | commits 2d443e99 to 28032e73 |
| Misplaced-read fit stopped at the first fall | bc35f945 |
| `call-from-alignments` ignored the misplaced-read tables | b99a3a38 |
| Overlapping mates that disagree, outside STRs (defect 12 is what is left) | 24fb193f |
| "posterior has no mass" with groups; `lgamma(0)`; 0/0 | 2493955a, 63cb9865, cfc4c59c |
| 16 or more genetic groups stopped the run | 46600698 |
| Group shares not summing to one | 9bb9590d, 2d791aca |
| Standard error of inbreeding of 0.00002 with groups | 4a530838 |
| STR records rewritten from rounded posteriors | 16e2ea1c |
| `resume-calling` deleted a directory that was not a resume point (defect 6 is what is left) | 4269118f |
| No warning when every read of a sample is filtered out | bb4f8bb4 |
| Untrustworthy inbred segments in 43 of 63 tomatoes | segments found before the fit: 63 of 63 pass with all reads, 58 at 3 reads (`segment_detection_2026-12-26.md`) |
| Recipe for large cohorts out of date | `estimate-parameters` finds the segments: 30508df1, 19e3b79e |
| Use of segments in calling, resuming and the direct route | 13e8a0d6, 66be48d0, 6dc9284e, 515e4c3f |
| Errors in the search for segments | bdfe0f06, d54f9301, 301f3bc9, f6aa2f3f, 1d430516, 6cde78da, 5541c798, 3ddb17b3, 2b650487, ea2d6e1d |
| The filter dropped repeats that stutter | a9de6e6a |
| Message of `RecordTooWide` blamed an earlier filter | 2e669c6f |
| psps did not record their settings; per-quality recalibration not built | built in December (topics 14 and 16) |
| Open questions about `PVC_CLIP_MISMATCH` and `PVC_AUTOZYGOSITY_*` | switches removed: f43ce220, 7c0a1a0a, 8a479cb4 |
| Stale checksums of the comparison scripts | recorded again on 2027-01-02; old baseline deleted in 3473f6bf |

`todo.md` still shows several of these as open. Item 3.4 of the cleanup plan covers that.
