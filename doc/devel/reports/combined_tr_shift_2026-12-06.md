# Why the combined build misses more variants in the tandem-repeat benchmark (2026-12-06)

*Builds compared: `fixA-main` (main plus fix A, results `pvc/c9fe52bd`) and `combined-next` (fix A
plus the allele-balance step version 2 plus the shared-difference rule version 2, results
`pvc/6534673d`). Benchmark: `hg002_tr`, GIAB HG002's tandem-repeat benchmark, one sample, 50,000
regions totalling 6.1 Mb, scored by pvc_eval. Reruns on rick with the combined binary, one change
switched off at a time. Scratch: `rick:~/pop_var_caller-combined-next/tmp/tr_shift/`, copies in
`tmp/tr_shift/`.*

## 1. Answer

**Almost all of the extra missed variants come from the shared-difference rule, and at 5x to 10x
nearly all of those are an artefact of how this benchmark calls: in 50,000 regions that average 122
bases.** The rule removes a heterozygous call when two of its variant read pairs share a difference
from the reference at a position where pvc writes no record. A read pair spans about 200 to 800
bases, so the reads over a call in a 122-base region routinely reach differences outside the region.
pvc never calls outside the regions it is given, so every such difference counts as "uncalled", and
the rule removes real heterozygotes whose neighbouring real heterozygote, 50 bases away and just
past the region's edge, was never looked at.

**The test that shows it.** At 5x with the built-in parameters, calling the same regions widened by
800 bases on each side (and scoring only the original regions), the rule removes 4 false calls and
**no** true ones, against 7 false and 78 true in the plain run. With the rule's gate wide open (it
then judges every heterozygous call, whatever its duplication probability), the widened run keeps
all 64 true calls the plain run's rule removed that match a truth locus by position (§4).

**At 300x the rule's losses have a second cause**: repeat expansions, long insertions and highly
divergent haplotypes whose reads, as the aligner places them, carry many substitutions that pvc
does not write as records. In 13 of the 25 true calls the rule removes at 300x with parameters
estimated, and 22 of 39 with the built-in ones, an uncalled true variant on the same chromosome copy
lies inside the region (§5). At 300x the rule also removes more false calls: 38 with the built-in
parameters, against 53 true loci.

**The allele-balance step is the cause of the 10x false-call increase** and of the 10x gains in
found variants (15x and 20x, where the summary shows the same pattern, were not rerun): at 10x it adds 30 false heterozygous calls with the built-in parameters and
16 with parameters estimated, on 2 or 3 variant reads at quality 3 to 15, and 35 and 57 true ones
(§6). It moves nothing at 300x.

**Recommendation: keep both, and make one targeted change to the rule: a listed position outside
the regions the run walks counts as unknown, not as uncalled.** It changes nothing in a whole-genome
run, where every position is walked, so the rule's measured gains on whole chromosomes (205 false
against 8 true heterozygous SNP calls removed at 30x on chromosomes 19 to 22) stay. On this
benchmark it should give back nearly all of the 5x to 10x losses, at the cost of most of the few
false calls the rule removes here (§7). What would remain at 300x, the repeat cases, about 20 to 30
true loci lost at a depth where pvc gets 15,100 loci right (the rule removes 10 to 38 false calls
there), I would leave as is.

## 2. What changed, step by step

Counts are pvc_eval loci over every stratum (SNP, indel, STR, complex), so they differ slightly from
the per-stratum rows of `results.tsv`. "False" is a variant called where the truth is reference
(`wrong_gt_truth_ref`); "missed" is a truth variant not called or given another genotype
(`wrong_gt_truth_var`). "Step only" is the combined binary with `PVC_FOREIGN_GATE=off`, which
switches the rule off; the step has no switch, but it only lowers a penalty and cannot remove a call
on its own, so fix A to "step only" is the step and "step only" to combined is the rule.

| depth, parameters | fix A: false / missed | step: false / missed | rule: false / missed | combined minus fix A |
|---|---|---|---|---|
| 5x, defaults | 228 / 7,708 | +7 / −4 | −7 / +78 | 0 / +74 |
| 5x, estimated | 139 / 7,863 | +3 / −5 | −7 / +77 | −4 / +72 |
| 10x, defaults | 298 / 4,018 | +28 / −33 | −12 / +33 | +16 / 0 |
| 10x, estimated | 156 / 4,210 | +16 / −55 | −10 / +29 | +6 / −26 |
| 300x, defaults | 201 / 1,632 | 0 / 0 | −38 / +53 | −38 / +53 |
| 300x, estimated | 89 / 1,660 | 0 / −1 | −10 / +35 | −10 / +34 |

The true calls the rule removes, by the kind of truth locus pvc_eval matched them to:

| depth, parameters | SNP | STR locus | indel | complex | all |
|---|---|---|---|---|---|
| 5x, defaults | 51 | 18 | 7 | 2 | 78 |
| 5x, estimated | 51 | 17 | 7 | 2 | 77 |
| 10x, defaults | 25 | 8 | 3 | 0 | 36 |
| 10x, estimated | 22 | 6 | 2 | 0 | 30 |
| 300x, defaults | 36 | 13 | 3 | 1 | 53 |
| 300x, estimated | 22 | 9 | 3 | 1 | 35 |

Every one was a heterozygous call with the right genotype in fix A and is absent in the combined
build. The "STR locus" ones are mostly a substitution inside a short repeat, for example
chr1:104,568,821 `GGGGG`→`AGGGG` and chr8:61,952,613 `TATC` repeat with a `C`→`G` in its last unit;
pvc writes them as heterozygous SNP records or short repeat records, which the rule judges like any
other heterozygous call.

The rule's own count: with `--hidden-dup-tag`, which writes the records it would remove with
`FILTER` `foreignDiff` instead of dropping them, it tags 115 records at 5x with the built-in
parameters, 113 at 5x estimated, 68 and 54 at 10x, and 186 and 103 at 300x. The rest of each
count falls outside the scored regions or on loci pvc_eval does not score.

## 3. Why the gate lets so many calls through at 5x

The rule only acts where the record's `PARALOG_POST`, the hidden-duplication filter's probability
that the record comes from a duplicated stretch, is at least 1 in 1,000. In this benchmark at 5x,
1,791 of 6,780 heterozygous calls (about 1 in 4) pass that gate; at 10x, 311 of 11,139 (1 in 36);
at 300x, 435 of 13,623 (1 in 31). At 5x a site with 10 or 11 reads is twice the sample's typical
depth, and the filter gives it a probability above 1 in 1,000 readily. The median `PARALOG_POST` of
the calls the rule removes at 5x is 0.005, five times the gate.

## 4. The main cause: neighbours outside the called regions

**An example.** chr3:24,421,738 A>G and chr3:24,421,775 A>G are true heterozygotes on the same
chromosome copy, called 0/1 at 5x by fix A (5 reference and 5 variant reads at the first, 8 and 3 at
the second; `PARALOG_POST` 0.25 and 0.56). Both are gone in the combined build. Their region is
chr3:24,421,718–24,421,779. The truth has a third heterozygote on the same copy at 24,421,818, 39
bases past the region's end. At 5x, 3 of the 9 reads there show it (pileup on the 5x BAM), and pvc,
calling only inside the region, writes no record for it. The variant reads of both calls share that
difference, so the rule removes both.

**How often this is the story.** For every call the rule removed I listed the truth variants within
800 bases that no record of the run covers and that sit on the same chromosome copy as the call
(the truth is phased):

| depth, parameters | true calls removed | with such a neighbour | neighbour inside the regions | nearest such neighbour, median |
|---|---|---|---|---|
| 5x, defaults | 64 | 62 | 8 | 50 bases |
| 5x, estimated | 63 | 61 | 7 | 50 bases |
| 10x, defaults | 30 | 30 | 1 | 55 bases |
| 10x, estimated | 25 | 25 | 2 | 61 bases |
| 300x, defaults | 39 | 28 | 22 | 111 bases |
| 300x, estimated | 25 | 18 | 13 | 111 bases |

(The table counts tagged records matched to a true locus by position; the §2 counts are loci, and
include repeat loci whose start differs from the record's position.) The truth file used for
scoring is cut to the regions plus 100 bases, so a neighbour further out is invisible here: the
"with such a neighbour" column is a lower bound. The same count cannot be made for false calls,
which have no truth haplotype to compare with.

**The direct test.** I widened every region by 800 bases (merged where they touch: 48,302 regions,
84.8 Mb) and called 5x with the built-in parameters, rule on and rule off, scoring only the
original regions:

| run, 5x defaults | false calls the rule removes | true calls the rule removes |
|---|---|---|
| plain regions | 7 | 78 |
| widened regions | 4 | 0 |

Widening also changes `PARALOG_POST`, because the hidden-duplication filter fits its rate over 14
times more sequence: inside the original regions only 780 heterozygous calls pass the gate instead
of 1,791. So I repeated the comparison with `PVC_FOREIGN_GATE=0`, which makes the rule judge every
heterozygous call. Inside the original regions it then removes 263 heterozygous records with plain
regions and 22 with widened ones. All 64 true calls the default rule removed in the plain run stay
`PASS` in the widened run with the gate open; of the 7 false calls it removed, 3 are still removed
(chr6:34,044,630, chr8:1,955,632, chr15:23,498,266).

**This is not only a benchmark matter.** Any run with `--regions` over short targets (a gene panel,
an exome's capture intervals, a list of tandem repeats) puts calls within a read pair's reach of a
region's edge, and the rule reads every difference past that edge as uncalled. The rule's code
(`RecordPlaces::is_called` in `src/run/paralog_filter/shared_differences.rs`) only asks whether a
written record covers the position; it does not know which positions were walked.

## 5. The second cause at 300x: differences inside repeats that pvc writes no record for

At 300x pvc calls nearly every plain SNP, so a true neighbour without a record is mostly one pvc
represents differently or not at all. Three examples, all true heterozygotes removed by the rule at
300x with parameters estimated:

- **chr14:103,144,985 T>C** (188 reference, 132 variant reads). The truth writes the next 120 bases
  of the same copy as 20 SNPs and an insertion, an expanded `TA`/`AT` repeat at 103,145,066–
  103,145,117. pvc writes one repeat record there, `AATATATATAT`→`AATATATATAATATATAT` at
  103,145,056, whose reference span ends at 103,145,066. Reads of the expanded copy, as aligned,
  carry substitutions past that span, and the rule counts them as uncalled.
- **chr9:133,792,254 C>T** (127 and 68). The truth has 16 substitutions in 23 bases at
  133,792,337–133,792,359 on the same copy; pvc writes a deletion at 133,792,318 and an insertion at
  133,792,360, and nothing between.
- **chr5:252,045 C>T and 252,085 A>G**. The region chr5:251,743–253,012 carries 113 truth variants,
  all on one chromosome copy: a highly divergent haplotype. pvc writes 5 records there. The rule
  removes 2 of the 5, both true.

The other kind at 300x is a long insertion pvc does not call: chr18:78,134,611 G>A is removed
beside a 75-base insertion at 78,134,425 that the truth has and pvc does not.

The 10 false calls the rule removes at 300x include the shape it is for: heterozygous SNPs on about
a third of the reads where the truth is reference, such as chr8:1,831,308 and chr8:1,831,520 (117
reference and 54 variant reads, and 153 and 71; `PARALOG_POST` 0.32 and 0.86).

## 6. The allele-balance step's share

The step stops charging the allele-balance penalty where 2 or 3 variant fragments support a call
and no carrier is homozygous. At 10x it gains 35 true loci and adds 30 false ones with the built-in
parameters, and gains 57 against 16 with parameters estimated. The false ones are what the step's
own report measured on chromosome 20: heterozygous calls on 2 or 3 variant reads beside 5 to 15
reference reads, at quality 3 to 15. Examples: chr10:8,269,926 (10 reference, 2 variant, QUAL 14.6),
chr13:69,060,915 (11 and 2, 7.3), chr22:50,043,394 (10 and 2, 10.9). At 5x it moves 4 to 8 calls
each way, and at 300x it changes nothing, as expected: there no call has as few as 3 variant reads.

At 10x with the built-in parameters the two changes cancel in found variants (the step finds 33
more, the rule loses 33) and add up in false calls (+28 from the step, −12 from the rule), which is
the +16 / 0 in the benchmark summary.

## 7. Recommendation and expected effect

**Targeted change: in the rule, a listed position outside the regions the run walked counts as
unknown, not as uncalled.** The walk already knows its regions; pass three needs them beside
`RecordPlaces`, and `is_called` (or the caller of it) skips a position that no region covers. A
position skipped this way neither condemns nor clears the record, so a record whose only shared
differences lie outside is kept.

Expected effect, from §4:

- **Whole-genome runs and the trio, chromosome 20 and genome benchmarks: no change.** Every position
  is walked.
- **This benchmark at 5x**: the 78 true loci the rule removes come back (the widened run, which
  calls the neighbours instead of ignoring them, keeps every one). Of the 7 false calls it removes,
  at most 3 stay removed, since only those are still removed when their neighbours can be called.
  So about 74 fewer missed and 4 to 7 more false calls than the combined build: back to fix A plus
  the step.
- **At 10x**: most of the 30 to 36 true losses come back (29 of 30 tagged true calls with
  defaults have their uncalled neighbours only outside the regions), and most of the 10 to 12 false
  removals go with them.
- **At 300x**: somewhat under half the 35 to 53 true losses come back, those whose neighbours lie
  outside (12 of 25 tagged true calls with parameters estimated, 17 of 39 with the built-in ones);
  the repeat cases of §5 stay. The 38 false calls removed with the built-in parameters include
  clusters of false SNPs (chr14:104,225,470–104,225,940, chr22:43,491,638–43,491,985) that look
  like a misplaced copy; how many of them rest on positions outside the regions I did not measure.

I did not build or measure the change; the numbers above are from the widened-region runs and the
neighbour counts, not from the change itself.

**What I would not do.** Turning the rule off inside or next to STR segments would not touch the
main cause: at 5x 60 of the 78 true loci the rule removes are SNP, indel or complex loci outside
pvc_eval's STR regions (28 of 36 at 10x), and the uncalled neighbours behind them are plain SNPs
about 50 bases away, outside the region. For the 300x residue, a rule that ignores listed
positions inside a catalog repeat or within a few bases of a written length-changing record is the
natural fix, but it also gives up false calls the rule now removes in repeats (several of the 300x
tagged records sit in `AT`-rich expansions), and its effect has to be measured on whole chromosomes,
where the rule's gains were measured, not here. At about 20 to 30 true loci in 15,100 right ones,
I would leave it.

## 8. Method and files

- Per-locus comparison of pvc_eval's `loci.tsv` between runs, keyed by locus coordinates:
  `tmp/tr_shift/diff_loci.py`. Changed loci per run: `tmp/tr_shift/changed_<depth>_<arm>.tsv`
  (fix A against combined), `rule_*.tsv` (step only against combined), `step_*.tsv` (fix A against
  step only).
- Uncalled-neighbour counts: `tmp/tr_shift/neighbours.py`, `neighbour_kinds.py`, `inside.py`;
  outputs `nb_<depth>_<arm>.tsv`.
- Reruns on rick (`tmp/tr_shift/run.sh` there): the combined binary on each run's own inputs —
  `call-from-alignments --defaults --call-satellites` from the BAM, or `call-from-psps` from the
  run's psp and fitted parameters — with `PVC_FOREIGN_GATE=off`, with `--hidden-dup-tag`, with
  `PVC_FOREIGN_GATE=0`, and over `regions_pad800.bed` (each region widened by 800 bases and merged).
  Four threads each. Scoring (`score.sh`) repeats the suite's pvc_eval `compare` against the same
  truth, regions and STR regions.
