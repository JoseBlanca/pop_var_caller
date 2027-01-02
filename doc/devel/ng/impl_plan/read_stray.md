# Reads placed here from elsewhere — implementation plan

**Status:** 2026-12-13, branch `read-stray`. The spec,
[`read_stray.md`](../spec/read_stray.md), was approved by the owner on 2026-12-13, with its open
questions settled in its §10. Milestones A to G are built; H (the output check) and I (the first
measurements) are under way. What was built differently from this plan, and what is not built, is
in §5.

**What this changes.** Today a read's MAPQ is taken as calibrated and enters its likelihood twice:
in its error, and in its chance of having been placed here from another copy, discounted for a read
without other differences. This plan replaces both with **a misplacement table per read group**:
for each MAPQ class and mate placement, the chance a read of that class was placed here from
another copy, measured on the read group's own reads. The share of foreign reads that is the same
at every MAPQ (the floor) is kept apart, and fills the contamination slot where no batches are
declared. The spec gives the design and the measurements behind it; this plan says where each
piece goes in the code and in what order.

**Vocabulary** is the spec's §2: *MAPQ class*, *mate placement*, *read class*, *the table* `t_k`,
*the floor* `φ`, *settled site*, *absent*. Two names from the code:

- **the walk**: the pileup over one sample's alignments that writes its psp;
- **the first pass**: `call-from-psps`'s walk over the psps before calling, which the windowed
  inbreeding already makes (`src/cli/call_from_psps/autozygosity.rs`,
  `src/calling/local_inbreeding/first_pass.rs`).

---

## 1. Where each piece goes

| piece | where | what is there today |
|---|---|---|
| a read's mate placement | `PreparedRead` (`src/read/prepared_read.rs:269-367`), filled where `AlignedRead` becomes a `PreparedRead` (`prepare_passthrough`, `:65-101`) | `mate_role` only (solo, first, second). The mate's contig, position and the template length are read from the BAM (`src/read/aligned_read.rs:158-168`) and dropped. |
| each read group's top MAPQ, `B`, whether paired | the recalibration's first pass (`src/base_quality_recalibration/first_pass.rs`), into the psp header | not measured |
| `a_r` and `d_r` apart | `MisplacementModel::ln_odds` (`src/read/misplacement.rs:183-191`) | one log odds, `ln(10^(−MAPQ/10) + π_d)` plus the matches' discount |
| the read's error without MAPQ | `minted_ln_read_error` (`src/locus_generation/pileup/open_record.rs:4030-4036`) and the floor in `MisplacementLookahead::release` (`misplacement.rs:497-500`) | `max(base error, MAPQ error)`, floored by the misplacement weight |
| an observation's reads by class | `AlleleSupportStats` (`open_record.rs:251-271`), `SequenceObservation` (`src/locus_generation/mod.rs:555+`), `MisplacementSums`/`MisplacementTally` (`src/types.rs:585-760`), the psp record (`src/psp/record.rs`) | one `mapq_sum`, `mapq_sum_sq` and `MisplacementSums` per observation |
| `m_r` from the class and the table | `assemble_genotype_log_likelihood_row` and `score_partials` (`src/calling/likelihood/generic.rs:903-1096`, `:1174+`) | groups from `MisplacementSums::groups` |
| the mapping-quality contrast off where a table is fitted | `fill_mismapped_shares` (`src/calling/likelihood/mapping_contrast.rs:134`) | on everywhere when this was written; since built, off where a table is fitted |
| the fit | the first pass gains a per-class tally of each sample's reads at every two-allele SNP site; the EM is a new module `src/parameter_estimation/misplacement_table.rs` | — |
| the table in the parameters file | a `[misplacement]` section written into `--parameters` as `with_autozygosity` writes `[autozygosity]` (`autozygosity.rs:249`, `:525`); parameters format 13 → 14 | — |
| the table at calling | `RunParameters` → `FrozenParameters` → `ReadGroupParameters` (`src/calling/likelihood/mod.rs:2242`), as contamination travels (`summarise_condition.rs:2359`, `:2421`) | — |
| the foreign share `s` without batches | the same path as contamination's `c`, from the floor | `c` only with `--sequencing-batches` (`src/parameter_estimation/joint/fit.rs:2178-2207`) |

## 2. Decisions in this plan

1. **The fit runs in the first pass, not in `estimate-parameters`.** The spec was amended while
   planning (its §3.3). `estimate-parameters` reads only the census, about 2 million positions
   chosen alike in every sample, holding a few thousand of a sample's variant sites. The first pass
   holds every two-allele SNP site and, in a split cohort, each genetic group's copies, which the
   shallow-sample rule needs.
2. **One switch restores today's behaviour: `PVC_READ_STRAY=off`.** Read by the walk (MAPQ stays in
   the error and in the misplacement weight) and by calling (no `a_r`, no table, no `s`). Its
   outputs must equal principled's to the bit, as `PVC_READ_WEIGHT=off` did for the read weight
   (commit a11c4c1a). The switch exists for the measurements and goes once the change is adopted.
3. **An absent table uses the stated value at the class's mean MAPQ.** Each class keeps its reads'
   MAPQ sum for this (spec §3.4). A class spans ten MAPQ values, so this differs slightly from
   averaging each read's own stated value.
4. **The fit's evidence per site, sample and read group:** for each class, the reads showing the
   reference, the alternative, and anything else, with the observation's mean base error. The row's
   own-error term keeps the observation's `q_sum`; the classes split only the counts, the MAPQ sum
   and `MisplacementSums`.
5. **The psp's `read_cap` scaling also scales `MisplacementSums` and the class counts.** Today
   `run/psp_source/read_cap.rs::scale` (`:125-141`) scales `mapq_sum` but not `misplacement`. It is
   a gap of its own, fixed here because the class split passes through the same function.
6. **What the change costs is measured, not budgeted in advance.** The psp grows by the split
   classes; calling scores one more group term per class. Milestones D and E report both, on HG002
   at 30x and a tomato sample at about 3x.

## 3. Milestones

Each milestone ends with its tests passing and a pause for the owner. Tests run without
`--release`, touched modules only, as `CLAUDE.md` says.

### Milestone A — spec amendments

- [`read_likelihoods.md`](../spec/read_likelihoods.md) §2.1–§2.3 and §3.6: the row of the spec's
  §3.1, MAPQ out of the error, `s` beside `c`.
- [`psp_file_format.md`](../spec/psp_file_format.md): format 1.6, the observation's class split, the
  header's per-read-group top MAPQ, `B`, and whether paired.
- [`parameters_file.md`](../spec/parameters_file.md): format 14, the `[misplacement]` section.
- [`local_autozygosity.md`](../spec/local_autozygosity.md) §2: the first pass also gathers the
  table's evidence, and runs wherever there is a parameters file.

### Milestone B — the read class

- `PreparedRead` gains the mate placement (in place, elsewhere, unpaired), from the flag, the
  mate's contig and the template length. Every struct literal changes; the type has no `Default`
  on purpose.
- Types: `MapqClass`, `MatePlacement`, `ReadClass`, and the classifier given a read group's top
  MAPQ and `B`.
- The recalibration's first pass measures each read group's top MAPQ, `B` (the 99.9th percentile
  of proper pairs' fragment lengths; 1,500 bases where it has none) and whether it is paired.
- Tests: hand-built reads for each placement, including a mate on another contig, a mate
  unmapped, a fragment just over `B`; MAPQ 59, 60 and the top value in a read group whose top is 60
  and in one whose top is 70.

### Milestone C — `a_r` and `d_r` apart, and the error without MAPQ

- `ln_odds` split into the stated MAPQ term and `d_r` (π_d with the other differences, and the
  reference at homozygous variants), combined as `1 − (1 − a)(1 − d)`.
- The walk: error from the base alone; `d_r` without the MAPQ term; the floor from `d_r` alone.
- `PVC_MISPLACE_REF_AT_HOM` on under the new mode (spec §4), its `off` kept for the measurements
  (the switch was removed on 2027-01-02).
- `PVC_READ_STRAY=off` keeps all of today's walk.
- *Built 2026-12-13:* **the new mode is off by default until milestone E.** Until calling forms
  `a_r` from the class, the new walk leaves MAPQ out of the likelihood altogether, so every
  commit between C and E keeps principled's outputs by default; `PVC_READ_STRAY=on` runs the new
  walk for development. Milestone E makes it the default. The type is `ReadStray`
  (`src/read/misplacement.rs`), read once a process; the look-ahead takes its mode at
  construction, so tests set either.
- Tests: `off` gives today's `ln_placed` and error for a sample of reads to the bit; under the
  default, the error of a read at MAPQ 20 with base quality 30 is the base error.

### Milestone D — psp 1.6: observations by class

- Each observation keeps, per class present: read count, MAPQ sum, `MisplacementSums`. Stored
  sparsely in the record; the header gains the three per-read-group values of milestone B.
- Every writer of these fields changes with it: the walk's fold (`open_record.rs:1297-1311`,
  `:2648-2668`), `fast_column.rs:497-579`, `clipped_snp_evidence.rs:493-495`, the merge
  (`run/cohort_merge/build.rs:1435-1518`, `cohort_observation.rs:492-504`), the partial-read fold
  (`calling/allele_candidates/deciding_partial_reads.rs:303-345`), and `read_cap::scale`
  (decision 5).
- Format 1.5 refused, its refusal text naming the reason, as at the last bump.
- Tests: write and read back; the field-count tests; the class split summed over classes equals
  today's unsplit `mapq_sum` and `MisplacementSums`.
- Measured and reported: psp size on HG002 at 30x over one chromosome, and on a tomato sample at
  about 3x, against principled.

### Milestone E — the row

- `m_r` per class from the table where fitted and the stated value where absent (decision 3);
  `m_A` zero where the read group's table is fitted.
- `s` in the row where no batches are declared and `s` is fitted; `c` unchanged where they are.
- `ReadStray::DEFAULT` becomes `On`; the cross-platform checksums are re-pinned, and the old
  ones must still hold under `PVC_READ_STRAY=off`.
- Spec §9 tests 1, 2, 3 and 5.
- Measured and reported: calling time on HG002 at 30x over one chromosome, against principled.

### Milestone F — the fit, as plain functions

- `src/parameter_estimation/misplacement_table.rs`: the EM of spec §3.3, ported from
  `tmp/rs/em_fit.py` with its genotype per site, `t_k`, `h_k`, and the base a misplaced read shows
  at a reference homozygote and at a heterozygote.
- The two site rules: every site with the run's site prior (15 reads or more), or settled sites
  only, with the group's leave-one-out frequency (below 15, in a split cohort); absent otherwise.
- The 20% rule, the floor subtracted, the pooling fallbacks, never below the stated value
  (spec §3.2).
- `s` from the floor (spec §5.2), with the check against hybrids, and absent below the depth where
  it cannot be told from heterozygosity.
- Spec §9 test 4: a table planted in simulated reads is recovered at 30x and at 3x with settled
  sites; at 3x without them the table is absent.
- **Check against the prototype:** on the HG002 sites of the phase-1 report (`tmp/rs/em.sites`,
  `em.reads.tsv`), the Rust fit gives the prototype's table within 0.2 Phred per class.

### Milestone G — the fit in the first pass, the table in the parameters file

- The first pass keeps each sample's per-class tally at its two-allele SNP sites, and the group
  copies where the cohort is split.
- The fit runs after the pass, per read group; the tables and the floor go into `[misplacement]`,
  parameters format 14, rows in sample-name order as `[autozygosity]` writes them.
- The tables travel to calling with the run's parameters.
- The run report gains each read group's table, its warrant and its read counts.
- Tests: an older parameters file carrying the section is refused; a run on the test fixtures
  writes the section and reads it back unchanged.

### Milestone H — the output check

- `scripts/code_quality_oracle.sh` under `PVC_READ_STRAY=off`: every output identical to the
  baseline recorded on principled. Unset: which outputs change, by how much, and why. The change
  is expected to alter calls, and the parameter fit's error rates, since `q_sum` no longer holds
  MAPQ.
- The cross-platform checksums re-pinned, each with its old value, as at earlier changes.

### Milestone I — measurements

On the laptop first:

- HG002 at 30x at the phase-1 report's sites and random windows: QUAL and GQ calibration by region
  (`tmp/rs/calib.py`), the 1,483 homozygous-alternative sites called heterozygous, true
  heterozygotes lost.
- HG002 downsampled to 3x as one sample: tables absent, and calibration against principled (spec
  §10 Q2's check).
- The mapping-quality contrast on and off at 30x (spec §10 Q1).

On rick, launched only with the owner's approval, the spec's §9 table: HG002 at 5x, 10x, 15x, 30x
and 300x; the structured simulation without batches at 3x, 10x and 30x; tomato within genetic
groups at about 3x; refine_sim's F2 at 1x and 2x.

## 4. Out of scope

- The STR path's third term (spec §1.5).
- The hidden-duplication filter, and telling a reference-biased heterozygote from misplaced reads
  at one sample (spec §1.5).
- Contamination fitted against a sample's genetic group in a shallow cohort (spec §10 Q4).
- Refitting the windowed inbreeding's segments with the table (spec §3.3).

## 5. As built

**Milestone E.** The row reads each observation's class split from the merge row it came from:
`GenericObservation` keeps the row's index (`source_row`, 96 bytes now) and the evidence borrows the
merge rows (`GenericSampleEvidence::with_class_rows`), because the observation is `Copy` with a
pinned size. Calling's tables live in `calling::read_stray::ReadStrayParameters`, carried by
`RunParameters` → `FrozenParameters` → `ReadGroupParameters`. **The mode at calling is the psps'**:
`call-from-psps` takes it from their headers and refuses a cohort that mixes the two;
`call-from-alignments` follows `PVC_READ_STRAY`, with every table absent because it has no first
pass. A partial read's aligner share comes from its classes; without classes it is taken as placed.

**Milestone G.** The collector is `calling::misplacement_collector` (it reads calling's site and
evidence types, and `parameter_estimation` may not import `calling`). `[misplacement]` rows name a
read group by its sample and its index among that sample's read groups, so the section does not
depend on the order the psps were named in; the autozygosity fingerprint leaves the section out.

**Not built:**

- the table where the autozygosity step is off (`PVC_AUTOZYGOSITY=off`): there is no first pass, so
  every table is absent;
- the genetic group's frequency for the settled-site prior unless the run already asks for it
  (`PVC_AUTOZYGOSITY_FREQUENCIES=groups`): the grouped loop changes the site's frequency, and with it
  the autozygosity step's input. Otherwise the prior uses the pooled leave-one-out frequency;
- the check against hybrids before `s` is taken (spec §5.2);
- the run report's lines: the table is printed on the terminal, one line a read group, and is in
  the parameters file.

