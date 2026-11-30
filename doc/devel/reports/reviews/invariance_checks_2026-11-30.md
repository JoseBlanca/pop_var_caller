# Invariance checks: runs that should give the same answer (2026-11-30)

Branch `cq-invariance`, cut from `code-quality` at `ab1ccee6`.

## What this is

Four ways of presenting the same evidence to `pvc` that the design says should not change the
calls, or should change them only in a stated way. For each: what the specs promise, how it was
tested, and what came back. Two kinds of test were run:

- **fixture tests**, added to the suite: the varying cohort of `src/cli/test_fixtures.rs`: one
  600-base contig, two to four samples, 20 or 50 reads a position. They live in
  `src/cli/mode_equivalence/tests/invariance.rs` and take under a second each;
- **one-off runs on real reads**, kept out of the suite because they take minutes: eight tomato
  accessions from `benchmarks/tomato1/crams` (2.4× to 30×; the gate's non-BAQ CRAMs) over the
  first benchmark region, `SL4.0ch01:3,406,887-3,506,886` (100 kb), and for one pair the gate's
  HG002 CRAM over its first 20 regions (about 280 reads a position). The script is
  `tmp/inv/real.sh` in the branch's worktree (not committed: `tmp/` is ignored).

**Result.** Three pairs hold. One fails: **read-backed phase depends on the order in which a file
holds reads that start at the same position**, at depths where the phase cap of 32 reads binds.
A fix is on its own commit; it changes the HG002 calls in the gate, so it waits for the owner.

Commits: `5421f502` adds the fixture tests (no output change); `d9e3d4eb` is the fix, with a
walker test that fails without it (changes output); this report is committed after both.

| Pair | Promised | Fixture test | Real reads |
|---|---|---|---|
| 1. Sample order | identical, sample for sample | passes | identical: 1,821 records direct, 1,803 fitted; fit byte-identical |
| 2. One sample over two files | identical when each read group stays whole; small score changes when one read group is split | passes (read groups kept whole) | read group split: no genotype changes; QUAL, PL and AF move (design consequence) |
| 3. Contig in two halves | identical away from the cut; filter fields differ | passes | identical with the filter off (1,851 records); filter fields differ with it on (design consequence) |
| 4. Read order at one position | identical | passes | tomato identical; **HG002: phase differs at 6 of 150 records** (bug) |

## Pair 1 — the order the samples are named in

**What should hold.** The same calls, sample for sample: the VCF's columns follow the order given,
and every field of every sample, every QUAL and every INFO field must be the same once the columns
are put back in one order. `run_streaming.md` §12, item 6 states it for psp mode ("the test that
the name-keyed join of §6.2 is real and that nothing joins by position"). Nothing states it for
direct mode or for the fit, but both key every per-sample number by the sample's name in the same
way, and a fit that summed over samples in argument order would round differently.

**How it was tested.**

- `the_order_the_alignments_are_named_in_does_not_change_the_calls`: direct mode, files in reverse,
  hidden-duplication filter on (it fits a depth model a sample). Whole lines compared after
  sorting the sample columns by name.
- `the_order_the_psps_are_named_in_does_not_change_the_fit`: four samples with sequencing errors,
  so the error multipliers, contamination and inbreeding are all fitted; `estimate-parameters` on
  the psps in both orders, the two parameters files compared byte for byte, then each called.
- The existing `the_order_the_psps_are_named_in_does_not_change_the_calls` already covers psp
  mode under the defaults.
- Real reads: the eight accessions in both orders: `call-from-alignments --defaults`; then
  `generate-psps`, `estimate-parameters` and `call-from-psps` in both orders.

**Result: holds.** On the tomato accessions the direct-mode VCFs are identical (1,821 records),
the two fits are byte-identical, and the fitted calls are identical (1,803 records) but for the
header line naming the parameters file (`##pvcParameters=p_fwd.toml` against `p_rev.toml`; same
checksum).

## Pair 2 — one sample's reads in one file or in two

**What should hold.** It depends on whether a read group is kept whole:

- **Each read group whole, in its own file**: the same calls and the same fit. A read group is
  identified by its file and its `@RG` line (`read_groups.md` §4, "Identity is per `(file, @RG)`"),
  and nothing the model computes reads which file a read came from. One thing differs by design:
  a read group without `LB` gets a library name built from the sample, the `@RG ID` and the file's
  name (`read_groups.md` §6, "The synthesized library name"), so the library's name changes with
  the file.
- **One read group's reads split over two files**: the run refuses two files declaring one `@RG ID`
  (`read_groups.md` §6), so the split needs two ids, and the sample then has two read groups
  instead of one. Two things then change by design. Reads are pooled into one observation per
  allele *and read group*, and the likelihood uses the pool's geometric-mean error for the
  `1 − ε` and contamination terms (`read_likelihoods.md` §1.4; `src/calling/likelihood/generic.rs`,
  "What pooling costs, with its size"), so two pools score slightly differently from one. And a fit
  gives each read group its own error multiplier and contamination.

**How it was tested.**

- `a_sample_split_over_two_files_by_read_group_is_called_as_one_file`: the fixture's first sample
  declares two read groups and carries no `LB`. Its reads are written as `one_a.bam` and
  `one_b.bam`, one read group each, both `SM:one`. Both shapes are walked, fitted and called.
  The parameters files must match once `one_a`/`one_b` are read as `one` in the library names;
  the VCFs, fitted and under the defaults, must match but for the header line naming the
  parameters file, whose checksum the library names change.
- Real reads: two accessions, SRR7279529 (2,008 reads in the region, about 3×) and SRR7279540
  (21,344 reads, about 30×), each split in two by a hash of the read name
  (`samtools view -s 7.5 -U`, which keeps both mates of a pair together), the read group renamed
  `<id>_A` and `<id>_B` with `SM` and `LB` unchanged. Each called alone under the defaults, one file
  against two; then SRR7279540 in a cohort with six others, fitted and called.

**Result: holds where promised; a split read group changes scores slightly, as designed.**

- Fixture (read groups kept whole): the fit and both VCFs match.
- SRR7279529 alone, defaults: 25 records, the same genotypes; only `AF` moves, in its fifth or
  sixth decimal (0.899995 against 0.899994).
- SRR7279540 alone, defaults: 1,227 records, the same genotypes. 158 records differ: QUAL at 103
  (at most 3.5, on a QUAL of 809), PL at 19 (at most 4), GQ at 7 (at most 2), AF at 80.
- In the fitted cohort: 1,794 records, no genotype changes; 1,451 records differ, mostly
  `PARALOG_LR` (1,247) and QUAL (1,061; at most 42.6 on 1,232). The fit gives the two halves of
  SRR7279540's read group error multipliers of 7.03 and 7.23 where the whole one had 7.13, and the
  other samples' numbers move in their fourth or later digit.

## Pair 3 — a contig called whole or in two halves

**What should hold.** Since 2026-11-30 `call-from-psps --regions` takes only whole psp regions
(`call_from_psps_regions.md`, the "Narrowed 2026-11-30" note at its head), so a cut inside a
contig is made by walking each half into its own psps and calling each with one parameters file.
`call_from_psps_regions.md` §5.2 lists where a cut can differ from one run over the whole: within
about one locus span of the cut (a repeat tract or deletion crossing it, a phase set split, an STR
record not merged with a neighbour across it), and the window depth in the 250 bases after it,
which only the hidden-duplication filter reads. §5.3 adds that the filter is fitted a run at a
time, so its fields differ in every run that covers less ground. Away from the cut, with the filter
off, the joined records must equal the whole run's: `cohort_merge.md` §9, item 2 ("Where the work
was cut changes no locus").

**How it was tested.**

- `a_contig_called_in_two_halves_joins_into_the_whole_contigs_records`: the fixture contig (600
  bases) cut at base 300, 80 bases past the repeat tract and 155 before the nearest variant;
  each half walked into its own psps and called, under the defaults and under one fit made over
  the whole contig, filter off; joined and compared with the whole contig's records. The same in
  direct mode with `--regions`.
- Real reads: the eight accessions over the 100 kb region, cut at its middle
  (`SL4.0ch01:3,456,886`); each half walked into its own psps, all called under the one fit of
  pair 1, with the filter off and on. Direct mode under the defaults, filter off, likewise.

**Result: holds.**

- Filter off: the joined halves equal the whole run, 1,851 records in psp mode and 1,861 in direct
  mode — including the records at 3,456,869 and 3,456,908, 17 bases before and 22 after the cut.
  No §5.2 difference occurred in this region.
- Filter on: every shared record's `PARALOG_LR` differs (1,801 of 1,801), `PARALOG_POST` at 261,
  and the filter removes a different set: two records the whole run keeps are removed in the halves
  and one the whole run removes is kept. One sample's phase at one record follows from that: its
  phase partner is the record one run removed. This is §5.3's consequence.

## Pair 4 — reads that start at one position, in another order

**What should hold.** Identical calls. Among reads that start at one position a coordinate-sorted
file may hold them in any order, and two tools sorting the same alignments disagree about it. The
walk's own read cap keeps reads by a hash of the read's name, which does not depend on the order
(`locus_generation_pileup.md`, "reads are kept by a hash of the read name, not in admission order
(2026-08-05)"). The read-phase cap of 32 read alleles a sample a record keeps reads by "the read's
rank within its walked region, hashed" (`neighbour_evidence_read_phase.md` §2.4); that spec makes
the key independent of what was walked before, and says nothing about the order within a position.

**How it was tested.**

- `reads_that_start_together_give_the_same_calls_in_either_order`: both fixture samples' reads
  written as one sample, so every start holds two reads with different alleles, in both orders;
  at 20 reads a position and at 50, where the phase cap binds.
- Real reads: each tomato accession's reads in the region, rewritten with each run of reads that
  share a start reversed (an `awk` pass over `samtools view` output); called under the defaults and
  under the fit, all eight samples together. Then HG002 over the first 20 gate regions: 152,262
  reads, 130,302 of which share their start with another; mean depth 282.

**Result: fails at high depth.**

- Fixture: passes at both depths, without the fix too. Every read there agrees with its haplotype,
  so whichever 32 the cap keeps give the same phase; the walker test below is what catches the
  cause.
- Tomato, about 10×: identical, under the defaults and fitted (1,821 and 1,803 records).
- **HG002: 6 of 150 records differ, all in phase alone.** Genotypes, QUAL, PL and every INFO field
  are the same; the `GT` separator and `PS` change (for example `0/1` with no phase set against
  `1|0` in set 4,928,202 at chr1:4,928,820). Of the 150 records 49 are phased.

**Minimal case.** Two solo reads starting at one position, one showing the alternative, fed to the
walker in either order: the alternative read gets chain id 0 one way and 1 the other
(`locus_generation::pileup::tests::reads_that_start_together_get_the_same_chain_ids_in_either_order`,
failing before the fix with `[(0, true), (1, false)]` against `[(0, false), (1, true)]`).

**Cause.** The walker numbers reads (their chain ids) in the order it admits them, which is the
file's order (`src/locus_generation/pileup/genome_walk.rs`, the read-admission loop). The phase cap
keeps the 32 read alleles with the smallest `splitmix64(id − first id of the walked region)`
(`src/read_phase/capture.rs`, `cap_key` and `settle`), so reversing the reads at one start gives
them other ranks and the cap keeps other reads. Confirmed by lifting the cap: a build with
`READ_ALLELES_KEPT` at 1,000,000 gives identical VCFs for the two HG002 files (64 records phased
in both).

**Classification: a bug.** No spec promises this invariance, but none decides against it, and the
dependence is on something the user cannot see or control: the order a sorting tool happened to
leave tied reads in. It reaches output only where a sample has more than 32 reads at a record —
about 280× here; none at the tomato accessions' depth.

**Proposed fix** (commit on this branch, not merged): admit the reads pulled at one walker
position sorted by start, then name, mate, strand, end, read group, bases and qualities, so the
numbering is the reads' own. A batch that arrives out of coordinate order is left as it came, so
the walker still refuses a malformed file rather than the sort repairing it. The sort costs a
`Vec` reused across positions and a sort of the reads starting at each position.

**Gate effect.** See the next section.

## Gate effect of the fix

`scripts/code_quality_oracle.sh --identity`, on the base commit and then with the fix:

- **Base commit (`ab1ccee6`)**: all 66 checksums match the baseline.
- **With the fix**: 22 outputs differ.
  - **20 psps** — all 16 of `tomato16`, `hg002`'s, both of `tomato3x`'s (CRAM and BAM copy), and
    `tomato315`'s directory. Their chain ids are renumbered wherever two reads start together.
  - **Both HG002 VCFs** (`from_psps.vcf`, `from_alignments.vcf`). Against the base binary under the
    same parameters file: 16 of 452 records change phase (`PS`, and at 11 of them the `GT`
    separator); 144 records are phased against 145. No genotype, QUAL, PL or INFO field changes.
  - **No tomato VCF changes**: at about 10 reads a position the phase cap does not bind.
- The HG002 pair of pair 4, rerun with the fix: the two files give identical VCFs (46 of 150
  records phased in both).

**Timing**: the fix adds a sort of the reads that start at each walker position. The gate's step
times were not compared (identity mode); `generate-psps` and `call-from-alignments` on deep input
should be timed before it is adopted.

**Recommendation**: adopt. The change moves phase only where the cap binds, by about one record
in thirty on HG002, and replaces an answer that depends on a sorting tool's tie order with one that
depends on the reads alone — the rule the walk's own read cap already follows
(`src/locus_generation/pileup/read_sampling.rs`, module note: "It depends on something that is not
the data", one of the two faults the owner ruled out in first-come selection). Adopting it needs the gate
baseline re-recorded.

## What was not tested

- **Sample order at thousands of samples**: the fit's code path for more than 20 samples computes
  standard errors a sample's block at a time (`fit::information::FULL_MATRIX_SAMPLES`); the
  fixture test has four samples. The real-data run had eight.
- **Pair 2 with paired reads split across files** (one mate in each): not a shape the design
  supports — mates are joined within one sample's reads by name — and not tested.
- **Pair 3 with a cut through a repeat tract or a phase set**: the real region's cut fell between
  loci; §5.2's documented differences were not exercised.

## A stale line found on the way

`locus_generation_pileup.md`, "Determinism" (line 979) still says "the depth cap truncates in
admission order". Since 2026-08-05 the cap keeps reads by a key hashed from the read's name and
mate (`src/locus_generation/pileup/read_sampling.rs`), as the same spec says at line 418. The line
is not changed here: the spec is not this package's.
