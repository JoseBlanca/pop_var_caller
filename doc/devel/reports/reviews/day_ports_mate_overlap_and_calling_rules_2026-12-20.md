# Code review: overlapping mates as one read, and two calling-time rules, 2026-12-20

*Scope: two of the changes in `git diff 99630060 ad0be32c` on branch `review-principled`.*

- *A. Two overlapping mates of one read pair count as one read, by default (psp format 1.8):
  `src/locus_generation/pileup/{mod.rs, generator.rs, genome_walk.rs, open_record.rs, tests.rs}`,
  `src/psp/header.rs`, `src/cli/inspect_psp.rs`, and the two spec sections.*
- *B. Two rules in `src/run/records.rs`: the re-read of a spelling one base apart from an indel allele
  (`OneBaseReread`), and the low-base-quality penalty left off loci with an indel allele
  (`low_base_quality_spares_this_locus`), with their tests and spec paragraphs.*

*Line numbers are at ad0be32c. Nothing was built or run: another build was using the machine. Every
finding below is reasoned from the code. Where a unit test would show it, the test is written out in
full, with the module it goes in; "expected to fail" means the test states the behaviour I argue is
right, and I expect the code at ad0be32c to fail it.*

## Summary

**The mate rule is deterministic and its arithmetic matches its spec. The one-base re-read has a
defect that changes genotypes in a cohort: a sample's lone read of a real SNP is re-read as a
deletion cut short whenever other samples carry the deletion, even when this sample has no read of
it.** The rule was measured on two deep samples, each called alone. In that setting the "fewer than
half the deletion's reads" condition protects a real SNP. In a cohort that condition is summed over
all samples. The side-of-the-locus test then decides alone, and at one to four reads it has almost no
power to tell the two cases apart.

The other findings are smaller:

- in a record several bases wide, the mate that stands for a pair is chosen at the first position
  where the two mates compete. A mate covering the whole record can be dropped in favour of one
  covering a single base of it;
- turning the one-base rule on can stop a re-read that the two-base rule used to make;
- the low-base-quality penalty is skipped when any *candidate* allele is an indel, but the spec says
  any *written* allele;
- a psp does not record which mate rule wrote it;
- two of the three environment switches run the default without warning when given a value they do
  not recognise.

| severity | finding | where | shown by |
|---|---|---|---|
| Major | In a cohort, a lone read of a real SNP is re-read as the deletion cut short. This happens whichever side the read lies on, even in a sample with no deletion read | `records.rs:410–414`, `:479–503` | test, expected to fail |
| Minor | In a wide record, the mate standing for the pair is the winner at the first contested position, not the mate that covers the record | `open_record.rs:3843–3873`, `genome_walk.rs:2311–2316` | test, expected to fail |
| Minor | A one-base match ends the search for a longer allele, so a spelling the two-base rule re-read unconditionally is now subject to the side test | `records.rs:450–466` | test, expected to fail |
| Minor | The penalty is spared by any candidate indel allele; the spec says any *written* allele | `records.rs:322–336`, `:951–953` | reasoned |
| Minor | A psp does not record its mate rule, so a run under `PVC_MATE_OVERLAP=sum` stamps a 1.8 file that a cohort run accepts | `mod.rs:370–373`, `header.rs:555` | reasoned |
| Minor | `PVC_INDEL_READ_END` and `PVC_LBQ_SNPS_ONLY` silently run the default on an unrecognised value | `records.rs:276–281`, `:318–321` | reasoned |
| Minor | Each overlapping pair's loser now goes on the record's barred list, so the per-position bookkeeping grows with the square of the number of overlapping pairs | `open_record.rs:3844`, `:3852–3862`, `:3908` | reasoned, not measured |
| Nit | Two disagreeing Phred-0 mates are charged an error of ½, which is less than their own error of 1 | `genome_walk.rs:2438–2440` | test, expected to fail |
| Nit | Stale doc comments and spec paragraphs | see §Nits | — |
| Nit | The new rule's tie-break has no test that is independent of read order | `tests.rs:985` | test, expected to pass |

## Findings

### Major

#### `src/run/records.rs:410–414`, `:479–503`: a lone read of a real SNP is re-read as a deletion cut short

**Problem.** A spelling one base apart from an indel allele is re-read only if two conditions hold:

1. **The cohort-wide count.** Its complete reads, summed over every sample, are fewer than half the
   other allele's complete reads, also summed over every sample (`:413`, using the totals from
   `:362–367`).
2. **The per-sample side test.** In the sample, at least three in four of its complete reads lie on
   the side a read cut short would lie on (`:498–503`).

In a cohort, condition 1 is met by any common indel. The SNP carrier need not have a single read of
the indel. Condition 2 then decides alone. Its power is weak at low depth: a real SNP's reads fall on
either side of the locus with chance ½ each, and the test cannot tell them apart.

**When the spelling fits only one border**, the chance that a sample carrying a real SNP is re-read
is:

| SNP reads in the sample | 1 | 2 | 3 | 4 | 5 | 8 |
|---|---|---|---|---|---|---|
| chance the sample is re-read | 1 in 2 | 1 in 4 | 1 in 8 | 5 in 16 | 3 in 16 | 37 in 256 |

The chance rises again at four reads, because the threshold of three in four lets one read lie on
the wrong side.

**When the spelling fits both borders**, every chance in the table doubles. A sample with one SNP
read is always re-read: the read lies left or right, and either side satisfies one border (`:500`
or `:502`). The test's own site is a case that fits both borders: the deletion of the `G` in `TTGT`,
and the spelling `TT` (`ONE_BASE_CONTIG`, `tests.rs:1766`). The spec (`read_likelihoods.md`, "A
spelling one base apart") states the one- and two-read chances for a single border. It does not
mention the case of both borders. It also says that the count condition "limits only where the other
allele has reads". In the code those reads can belong to any sample.

**What the re-read does to the genotype.** The row becomes a partial observation marked to run on
past the border. It then counts for every allele whose carrier would have shown the same bases
(`records.rs:231–234`). The deletion allele does; the reference does not. So the SNP carrier's read
becomes evidence for the deletion. If no deeper sample keeps the SNP as a complete read, the SNP
allele is left with no complete reads, and candidate selection declines it (`records.rs:245–246`).
The carrier can then be called heterozygous for the deletion. The result is a wrong genotype, not a
no-call.

**The reverse also happens.** One deep sample carrying the real SNP can lift the cohort total above
half the deletion's reads. The cut-short reads in every other sample are then left as complete reads
of the SNP. Example: ten samples at 3× carry the deletion, about 30 reads, of which a few are cut
short; one sample at 60× carries the SNP with 30 reads; 30 × 2 ≥ 30, so nothing is re-read.

**Input that shows it.** Sample 0 carries the deletion: 30 reads. Sample 1 carries a G>T SNP at about
3×: two reference reads and one read spelling `TT`.

**Test.** Append to `src/run/records/tests.rs`. It uses the module's own `one_base_locus`,
`one_base_sample` and `ONE_BASE_ON` (`tests.rs:1766–1797`):

```rust
/// **Review, 2026-12-20.** A sample's one read of a real `G>T` is not the deletion cut short just
/// because another sample carries the deletion: this sample has no read of the deletion at all.
#[test]
fn review_a_lone_snp_read_is_not_reread_for_a_deletion_its_sample_does_not_carry() {
    for left in [0, 1] {
        let observation = one_base_locus(
            vec![
                one_base_sample(0, &[(1, 30, 15)]),
                one_base_sample(1, &[(0, 2, 1), (2, 1, left)]),
            ],
            ONE_BASE_ON,
        );
        let carrier = &observation.per_sample[1];
        assert!(
            carrier.partials.is_empty(),
            "the SNP read lying {} of the locus was re-read: {:?}",
            if left == 1 { "left" } else { "right" },
            carrier.partials
        );
    }
}
```

I expect it to fail for both values of `left`. With `left = 1` the read is re-read at the right
border; with `left = 0` it is re-read at the left border.

**Fix, cost and risk.** The smallest fix makes the count condition per sample. The sample's spelling
reads must be fewer than half of *its own* reads of the other allele, checked beside the side test in
the loop at `:480–503`. The rest of the function stays as it is. For one sample alone nothing
changes. In a cohort, a sample with no read of the indel keeps its reads.

That fix also gives up some re-reads at 3×. A carrier of a homozygous deletion with two deletion
reads and one read cut short fails 1 × 2 < 2, so its cut-short read stays complete. A further step
would raise the evidence needed at low read counts: require a minimum number of reads, or replace
the three-in-four threshold with a ratio of how likely the observed sides are under "cut short" (all
on one side) and under "real" (each side with chance ½). Either step needs the 10× and 30×
measurements repeated. It also needs a cohort run, which none of the measurements had.

### Minor

#### `src/locus_generation/pileup/open_record.rs:3843–3873` (with `genome_walk.rs:2311–2316`): the stand-in mate is chosen at the first contested position

**Problem.** Inside a record several bases wide, the mate barred first stays barred, and its mate
stands for the pair (`open_record.rs:1941–1943`). The mate barred first is the one with the larger
charged error at the first position where both mates are present (`genome_walk.rs:2311–2316`).
Which mate covers more of the record plays no part.

**Example.** A deletion's record covers positions 4–7. The first mate covers all four positions. The
second mate starts at 7, at Phred 40 against the first mate's 30. At position 7 the first mate loses:
it is barred, and its fold is withdrawn (`:3866–3871`). The second mate then witnesses one position
of four, so the fragment leaves no complete observation in the record.

The authors' test of this layout asserts only that the pair counts "at most once" (`tests.rs:2664`),
so it accepts zero.

**Which allele loses.** Only fragments that read the reference across the deletion lose this way. A
mate of a deletion carrier cannot start on the deleted bases, so its overlap with the other mate
never falls inside the record. At deletion loci the loss is therefore against the reference.

**How common.** Small at the libraries measured: 2.9 in 100 reads at a position are a second mate
already there on HG06807, 1.0 in 100 on HG002 (`day_2026-12-19_mateoverlap.md` §3). It grows with
the deletion's length and in libraries of short fragments.

**Partly older.** The summed-quality rule kept the first-of-pair mate whenever the two agreed. When
the mate spanning the record was the second of the pair, its qualities were zeroed in the window. So
the old rule had the same loss in about half of these layouts, decided by mate order rather than by
quality.

**A second effect of the same choice.** Suppose the stand-in loses at a later position where the two
mates disagree. It is removed from that position's contributors, so its base there keeps the value
and quality from its earlier fold. The disagreement charge (`genome_walk.rs:2317–2339`) is applied
only to the mate that wins at that position. So the fragment shows the worse mate's base, at that
mate's own stated quality.

**Test.** Append to `src/locus_generation/pileup/tests.rs`. It uses the module's `snp_read`,
`paired_snp_reads`, `drive_walker_with_config`, `one_read_per_fragment` and `MockFasta`. It also uses
`ReadWitness`, which the module already imports (`tests.rs:33`).

```rust
/// **Review, 2026-12-20.** A pair whose first mate reads the reference across the whole deletion
/// record still leaves one complete reference read there, whichever mate wins at the one position
/// both cover.
#[test]
fn review_a_mate_spanning_the_whole_record_is_not_traded_for_one_covering_its_last_base() {
    let reads = || {
        let mut deletion = snp_read("del", 1, b"AAAAGG", &[30; 6]);
        deletion.alignment_end = 9;
        deletion.cigar = vec![CigarOp::Match(4), CigarOp::Deletion(3), CigarOp::Match(2)];
        let (first, _) = paired_snp_reads("pair", 1, 1, b"AAAATTT", &[30; 7]);
        let (_, second) = paired_snp_reads("pair", 7, 7, b"TGG", &[40; 3]);
        vec![deletion, first, second]
    };
    let complete_reference_reads = |rule| {
        let (records, _) = drive_walker_with_config(
            reads(),
            MockFasta::new("AAAATTTGG"),
            &one_read_per_fragment(rule),
        );
        let anchor = records
            .iter()
            .find(|r| r.anchor() == 4)
            .expect("the deletion's record");
        anchor
            .observations
            .iter()
            .filter(|o| {
                matches!(o.read_witness, ReadWitness::Complete)
                    && o.matches_reference(&anchor.reference_bases)
            })
            .map(|o| o.num_obs)
            .sum::<u32>()
    };
    assert_eq!(
        complete_reference_reads(super::MateOverlapRule::SummedPair),
        1,
        "the summed rule keeps the first mate"
    );
    assert_eq!(
        complete_reference_reads(super::MateOverlapRule::FragmentPosterior),
        1,
        "the fragment reads the reference over the whole record"
    );
}
```

I expect the first assertion to pass and the second to fail with 0.

**Fix, cost and risk.** When a pair is first contested inside a record, keep the mate whose window
covers more of the record. Fall back to quality only when the two cover the same positions. The
record knows its footprint, and both mates' cursors are in the active set, so the check fits in the
loop at `:3843`. The cost is one window-extent comparison per newly barred read. The risk is small,
but the change moves which reads stand for pairs in every wide record, so the digests move.

#### `src/run/records.rs:450–466`: a one-base match blocks the two-base re-read

**Problem.** Longer alleles are tried best-supported first (`:376–381`), and the first allele that
fits either border ends the search (`:452`, `:465`). Before this change, a one-base allele was always
skipped (`continue`). The search therefore went on to an allele two or more bases longer, which
re-reads in every sample without a side test.

Now the one-base allele is taken first when it has more reads. The spelling is then marked as one
base apart, and its rows are re-read only where the side test passes. So turning the rule on can
re-read *fewer* rows: the two-base re-read that used to happen is blocked.

**Input.** The reference is `ACG`. There is a one-base insertion `AGTG` with 20 reads, a two-base
insertion `AGTGC` with 10, and the spelling `AGT` with 4, of which 2 lie left of the locus. `AGT` is
the start of both insertions.

**Test.** Append to `src/run/records/tests.rs`. It uses `observed`, `covering`, `row`, `region`,
`reference_of`, `CUT_SHORT_CONTIG` (`tests.rs:1109`) and `ONE_BASE_ON`.

```rust
/// **Review, 2026-12-20.** Turning the one-base re-read on does not stop a spelling from being
/// re-read as a two-base insertion cut short, which happened before regardless of where its reads
/// lie.
#[test]
fn review_a_one_base_match_does_not_block_a_two_base_reread() {
    let partials = |one_base| {
        let mut observation = observed(
            &[b"ACG", b"AGTG", b"AGTGC", b"AGT"],
            vec![covering(0, {
                let mut rows = vec![
                    row(0, 6, 360),
                    row(1, 20, 1200),
                    row(2, 10, 600),
                    row(3, 4, 240),
                ];
                rows[3].support.placed_left = 2.0;
                rows
            })],
        );
        observation.region = region(6, 8);
        reread_spellings_cut_short_with(
            &reference_of(CUT_SHORT_CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            one_base,
        )
        .expect("the fixture reference serves every flank");
        observation.per_sample[0].partials.len()
    };
    assert_eq!(partials(OneBaseReread::Never), 1, "re-read as AGTGC cut short");
    assert_eq!(partials(ONE_BASE_ON), 1, "turning the one-base rule on keeps that re-read");
}
```

I expect the first assertion to pass and the second to fail with 0.

**Fix, cost and risk.** When the match is one base apart, remember it and keep searching. If a
longer allele two or more bases apart also matches, use that one. Otherwise fall back to the one-base
match and its side test. This is about ten lines, and only loci that have both a one-base allele and
a longer one are affected.

#### `src/run/records.rs:322–336`, `:951–953`: the penalty is spared by a candidate allele, not a written one

**Problem.** `low_base_quality_spares_this_locus` is passed `locus.alleles()`, which is the candidate
table (`calling/candidate_alleles.rs:39`). Nothing ever removes an allele from that table. The VCF
writer, however, drops alternative alleles that no genotype names (`vcf/assemble/tests.rs:367`). So
a locus can be spared the penalty because of an indel candidate that no sample is called with, and be
written as a SNP-only record.

The function's doc (`records.rs:322`, "these written alleles") and the spec (`calling_quality.md`
§6.6, "any written allele") both say *written*.

The penalty was built for false SNPs beside G and C runs. One-base slippage indels are common in
those same runs, and two such reads can be enough to admit a candidate.

**Fix, cost and risk.** Pass only the alleles that some called genotype names; that set is known at
`evidence_for_output`. The change is small, but it alters output at the loci concerned. The 23 and 95
recovered indels (`day_2026-12-19_indels.md` §7) should be re-measured with it. Otherwise, change the
spec and the doc comment to say *candidate*, and state the trade-off.

#### `src/locus_generation/pileup/mod.rs:370–373`, `src/psp/header.rs:555`: a psp does not record its mate rule

**Problem.** The format moved to 1.8 so that the two ways of counting reads are not mixed in one
cohort. But a psp written under `PVC_MATE_OVERLAP=sum` is also stamped 1.8, and a cohort run accepts
it beside psps written under the default rule. The header already records the read-stray model for
the same reason (`header.rs:75–79`, "a run mixing files of the two kinds can say so").

The same gap applies to `PVC_INDEL_READ_END=reads`. That value switches the read-level rule on while
the psps are generated, and switches the one-base re-read off at calling (`records.rs:279`). Psps
generated with it and called without it run both rules, and the two have only been measured apart.

**Fix, cost and risk.** Add a `mate-overlap` key to the header and refuse a cohort whose files
disagree, as for `read-stray`. The cost is one key. The alternative is to remove the switch once the
3× run the mate-overlap report asks for (§11, item 2) is done.

#### `src/run/records.rs:276–281`, `:318–321`: a mistyped restoring value runs the default

**Problem.** `PVC_INDEL_READ_END` restores the old rule only on exactly `off` or `reads`.
`PVC_LBQ_SNPS_ONLY` restores it only on exactly `off`. Any other value, such as `Off`, `0`, `false`
or `of`, silently runs the new default. A comparison run with a typo then shows no difference, which
reads as a measurement.

`PVC_MATE_OVERLAP` panics on an unknown value (`mod.rs:384–386`), and its doc gives the reason: "a
mistyped switch must not run as the default". The value `on`, which turned the one-base rule on
before commit 417b4ab9, is now accepted silently. That is harmless, since `on` is now the default.

**Fix.** Parse both switches like `MateOverlapRule::from_env`: accept `on`, `off` (and `reads`), and
panic on anything else. This is about ten lines.

#### `open_record.rs:3844`, `:3852–3862`, `:3908`: the cost of the barred list grows with the square of the overlapping pairs

**Problem.** Every overlapping pair at a column now adds its loser to every record that column
affects. A one-base record is therefore barred against about *P* reads, where *P* is the number of
overlapping pairs at the column. Three checks scan that list:

- each new loser is checked against the barred list (`:3844`): about *P*²/2 comparisons;
- each new loser's chain is compared with every barred read's chain, through a binary search of the
  active set for each (`:3852–3862`): about *P*²/2 searches;
- each contributor is checked against the barred list (`:3908`): about *D* × *P* comparisons, where
  *D* is the depth.

Before this change only indel contests left losers, so these lists were almost always empty. For a
one-base record the chain check never succeeds: losers at one position come from different pairs.

**Size.** At the libraries measured, *P* is about 3 in 100 reads, so the cost is negligible. For a
library of short fragments at 300×, *P* can approach half the reads. That gives about 11,000 binary
searches and 22,000 comparisons per column, which I estimate at tens of microseconds. Not measured.

**Fix.** Store the chain id beside each barred read, set when it is barred, so that the chain check
compares two `u64`s without searching. Skip the chain check for a record opened at this position.
Each is a few lines, with no change to output.

### Nits

- **`genome_walk.rs:2438–2440`: two disagreeing Phred-0 mates.** Both errors are 1 (`ln` 0;
  `prepared_read.rs:178–184` leaves Phred 0 at 0). Then `kept_wrong + dropped_wrong` is 0, and the
  early return gives `ln ½`, without the `.max(ln_error_kept)` at `:2442`. The kept base is charged
  ½, less than its own error of 1, which contradicts the doc at `:2432` ("Never better than the kept
  mate's own error"). The comment at `:2439` covers only the opposite case, two mates with no error.
  Append to `mod tests` in `genome_walk.rs` (which has `use super::*`, `:2656`):

  ```rust
  #[test]
  fn review_two_disagreeing_phred_0_mates_are_charged_no_less_than_their_own_error() {
      let ln_error_phred_0 = crate::read::prepared_read::phred_to_ln_perr(0);
      assert_eq!(ln_error_phred_0, 0.0);
      assert!(
          ln_kept_base_wrong_given_disagreement(ln_error_phred_0, ln_error_phred_0)
              >= ln_error_phred_0
      );
  }
  ```

  I expect it to fail. (`phred_to_ln_perr` is `pub(crate)` at `prepared_read.rs:178`; check that the
  `prepared_read` module path is reachable from the tests, or write `0.0` directly.) To fix it, return
  `ln(0.5).max(ln_error_kept)`.
- **Stale documentation.**
  - `open_record.rs:1937` names only `PVC_MATE_OVERLAP=fragment`; the field is set for
    `fragment-posterior`, the default, too.
  - `cohort_observation.rs:516–522` (`num_fragments`) still says the walk "gives the second a base
    quality of zero".
  - `locus_generation_pileup.md:665` still describes "a zeroed mate".
  - The new spec section, "Overlapping mates count as one read", does not state the rule for records
    several bases wide: one mate per pair is barred, and the other stands for it.
- **Test coverage of the tie-break.** The test that an equal-quality tie goes to the first mate
  whatever the stream order (`tests.rs:985`) now runs only under the summed rule. Nothing tests the
  default rule's tie at `genome_walk.rs:2314`. Append to `src/locus_generation/pileup/tests.rs`; I
  expect it to pass:

  ```rust
  /// **Review, 2026-12-20.** Two equal mates that disagree keep the first mate's base, whichever
  /// arrives first.
  #[test]
  fn review_equal_disagreeing_mates_keep_the_first_mates_base_in_either_stream_order() {
      for reversed in [false, true] {
          let mut reads = mates_at_one_base((b'A', b'C'), (30, 30));
          if reversed {
              reads.reverse();
          }
          let (records, _) = drive_walker_with_config(
              reads,
              MockFasta::new("A"),
              &one_read_per_fragment(super::MateOverlapRule::FragmentPosterior),
          );
          let locus = &records[0];
          assert_eq!(locus.observations.len(), 1, "reversed {reversed}: {:?}", locus.observations);
          assert_eq!(&*locus.observations[0].bases, b"A", "reversed {reversed}");
      }
  }
  ```

## Checked and found sound

**Determinism.**

- The mate rule runs inside one sample's walk, which is independent of `--threads`.
- "First mate" is SAM flag 0x40 (`MateRole::is_first_of_pair`, `prepared_read.rs:240`), so it is a
  property of the read, not of the stream.
- Two mates share a chain id only when both are flagged as paired and carry the same read group and
  name (`chain_id_allocator.rs:347–350`). Supplementary and secondary alignments are dropped before
  the walk (`filtering.rs:283`). An unpaired read never pairs. A mate that is filtered out, or lies
  outside the lookup window, leaves its partner as a read of its own; such a mate cannot overlap its
  partner anyway.
- With equal errors and equal start, the tie goes to the lower read id, which is the earlier read in
  the file. That is deterministic for a given input file.
- Errors are compared with `total_cmp`, and the arithmetic goes through `crate::float`.
- The one-base rule's longer alleles are sorted by reads, then by bases (`records.rs:376–381`). Its
  per-sample sums run over rows in their stored order.

**Mate rule mechanics.**

- The compacting `retain` (`genome_walk.rs:2411–2423`) keeps ascending read-id order, which the fold
  relies on.
- The posterior formula matches the spec and its three worked values (the tests at
  `tests.rs:2580–2598`).
- The depth cap and read sampling act after the collapse, so they count fragments.
- The fast-column path falls back wherever two contributors could share a chain id.
- Clipped-SNP evidence already skips a read whose mate is in the locus (`clipped_snp_evidence.rs:46`).
- The base-quality recalibration pass already drops second mates (mate-overlap report, §2 table).
- `to_walker_config` (`generator.rs:254`) is the only production path that builds the walker's
  configuration.
- The psp reader refuses 1.7 and accepts later 1.x minors, and the test for that refusal names the
  reason.

**Low-base-quality rule.** `low_base_quality_spares_this_locus` treats a same-length multi-base
allele as a substitution and an empty table as "not spared", and it reads the environment once per
process.

**Scaling.** Both calling-time rules are linear in samples × rows, per locus. The mate rule adds two
table lookups and one `ln`/`exp` per overlapping pair per column (a disagreement only).

**Depth range.**

- At 2–3 reads a site, the mate rule's loss of true calls at 3× is known and accepted.
- The one-base rule's behaviour at 1–4 reads is the Major finding above.

## Out of scope

`src/read/indel_read_end.rs` and the `pop_read_end` path in `generator.rs:827–839` came with these
commits but are behind `PVC_INDEL_READ_END=reads`, off by default. They were not reviewed.

## Overall view

**The mate rule is ready as a default.** Its one real weakness, the choice of the stand-in mate
inside a wide record, is small at the libraries measured and partly older than this change. It should
record itself in the psp header before anyone runs a cohort with the switch.

**The one-base re-read is not ready for a cohort.** It was argued and measured for one deep sample.
In a cohort it reads another sample's deletion as a reason to re-read a SNP carrier's only read. With
one read, or two reads when the spelling fits both borders, it does so whichever side the read lies
on. The per-sample count fix is small and leaves the single-sample results unchanged. It should go in
before the rule is used on a cohort like tomato, at about three reads a position.
