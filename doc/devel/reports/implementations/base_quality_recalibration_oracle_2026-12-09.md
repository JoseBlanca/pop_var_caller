# Base-quality recalibration: what it changes in the code-quality oracle's outputs (2026-12-09)

Milestone E of `doc/devel/ng/impl_plan/base_quality_recalibration.md`. The branch `bq-recal`, with
Milestones B to D built, was run through `scripts/code_quality_oracle.sh` and
`scripts/run_invariance_oracle.sh`. This report says what moved, by how much, and why. Whether the
moved calls are better is a separate question, which Milestone G answers.

The oracle is the fixed set of small runs whose outputs are checksummed after every change: tomato
and human cases from one sample to 315, at 3 to about 300 reads a position (the script's header
lists them). Its baseline was recorded on bd3d1c77. Main (e16a6177) differs from that commit in
documents only, and its build reproduced all 66 recorded checksums before the comparison below.

## 1. A defect the oracle found, fixed

**The two calling routes disagreed on tomato16.** `call-from-psps` and `call-from-alignments`,
given the same parameters file, must write the same VCF. On the 16-sample case they wrote the same
records with different likelihoods. The cause was in the first pass, the count over part of each
sample's reads that the tables are built from.

The first pass reads at most 30 reads at a position, chosen by the lowest hash of each read's name
and other fixed facts about it, so the choice does not depend on the order the reads arrive in. One
of those facts was the read group's number. The run numbers read groups across all its files,
so a sample's read group is number 0 when `generate-psps` reads the sample alone and another number
when `call-from-alignments` reads it among 16. The two runs kept different reads at deep positions
and wrote different tables for the same sample. SRS3394606, for instance, dropped 302 positions as
its own variants in one route and 295 in the other.

The hash now uses the read group's name (its `@RG ID`), which a run never renumbers: pvc refuses a
run in which two read groups share an ID. After the fix the routes agree on all four cases where the
oracle compares them, and a unit test pins it
(`the_cap_keeps_the_same_reads_whatever_id_the_read_group_has` in
`src/base_quality_recalibration/position.rs`).

## 2. What changed

Every psp, parameters file and VCF of the oracle changed, and with the VCFs the files listing the
coverage window each called record read: 46 of its 66 checksums. The other 20 are the inputs, the
two repeat catalogs, and the per-sample coverage histograms, which do not depend on base qualities. Three changes are in every file of their kind, by design:

- **psps** are format 1.4 and carry the tables in their header.
- **Parameters files** are format 11, and every multiplier is 1, warranted `recalibrated`.
- **VCFs** record the parameters file's MD5 in the header, so the header moves with the file.

The records changed as follows. "Tables" says how many samples' tables were measured. The rest keep
their stated qualities because they average fewer than 15 reads a position.

| Case | Samples, depth | Tables measured | Multiplier on main | Records | Het genotypes | Median QUAL |
|---|---|---|---|---|---|---|
| HG002 | 1, ~300× | 1 | 13.9 fitted | 453 → 454 | 278 → 279 | 3,731 → 5,771 |
| tomato16 | 16, 2.5–24× | 3 | 4.3–6.9 fitted | 1,769 → 1,785 | 100 → 164 | 312 → 399 |
| tomato63 | 63, 2.4–30× | 11 | 2.0 built-in | 5,192 → 5,219 | 6,750 → 7,019 | 970 → 1,065 |
| tomato1 | 1, 9.8× | 0 | 2.0 built-in | 17,679 → 18,055 | 1,697 → 2,062 | 231 → 249 |
| tomato3x | 1, 3× | 0 | 3.4 fitted | 242 → 247 | 26 → 31 | 67 → 72 |
| tomato315 | 315, ~3× | 0 | 2.0 built-in | 767 → 769 | 13,974 → 14,260 | 1,785 → 1,949 |

"Het genotypes" counts heterozygous genotypes over all samples and records. The figures are from
one oracle pass on each build; the outputs are deterministic, so one pass is enough.

### 2.1 Why: the multiplier

**Main charged every base its stated error times a multiplier, the *error-rate scale*.** It was
fitted from the data (3.4 to 13.9 here) or, under `--defaults`, the built-in 2.0. The branch
charges each base the error its read group's table gives at that quality, times 1. Tomato tables
mostly lower the error slightly: SRR7279482's quality 32 is charged as 34.6, while SRR7279485's
quality 14 is charged as 13.7. A sample
that keeps its stated qualities is now charged exactly its stated error, where main charged it 2 to
3.4 times that.

So in every case the bases are charged less error than on main: 2 to 3.4 times less on the
shallow cases, 4 to 7 times less on tomato16's deep read groups, and 14 times less or more on
HG002. The specification predicts this
(`doc/devel/ng/spec/base_quality_recalibration.md` §1). It finds that most of the disagreement the
old fit attributed to misreads comes from reads that do not belong where they map, not from the
sequencer.

**Less error per base has two effects in the table above.**

- **QUAL rises.** Each read is stronger evidence, so the confidence in a variant grows. The largest
  rise is HG002's, whose multiplier fell furthest: its median QUAL rises by half, and none of its
  genotypes changes.
- **More heterozygous calls.** A read showing the other base is now harder to dismiss as a
  misread. On tomato1, 322 of the 381 new records are heterozygous SNPs. Each rests on 2 or 3 reads
  showing the other base at a median depth of 8, with a median QUAL of 5.7: calls that were just
  below the emission threshold when every error counted double. On tomato16, 41 genotypes moved
  from homozygous alternative to heterozygous: a single reference read in a homozygous sample can
  no longer be explained away as a misread.

The specification expects more tomato heterozygous calls (§2), and what becomes of those from reads
that do not belong where they map is left to other modules (plan §5). Tomato accessions are mostly
inbred, so some of the new heterozygous calls will be wrong. How many is Milestone G's question.

### 2.2 Cost

The first pass reads each sample's reads once more before the walk. It reads 100 blocks of 100 kb
scattered over the analysed regions. Every case here analyses less than 10 Mb, so it reads those
regions whole, and every step that reads alignments reads them twice. Measured in instructions
retired, which machine load hardly moves (wall time was not usable: the load average was 4 to 7
during the passes):

| Step | Instructions, main → branch |
|---|---|
| tomato1 call-from-alignments (8 Mb) | +41% |
| hg002 call-from-alignments | +24% |
| tomato63 call-from-alignments | +21% |
| hg002 generate-psps | +16% |
| tomato16 call-from-alignments | +14% |
| tomato315 call-from-alignments | +12% |
| tomato315, tomato16 generate-psps | +9% |
| tomato3x walks | +1.4% to +3.1% |
| calling from psps, parameter fits, catalogs | within ±0.5% |

On a whole genome the first pass reads 10 Mb of it, so its share falls to roughly 10 Mb over the
genome's length: about 1% on tomato's 800 Mb. Peak memory moved by less than one pass's noise.

## 3. The cross-platform checksums

`src/cli/cross_platform_digests.rs` pins the checksums of the parameters files and VCFs from a
small synthetic cohort. Six of them were re-recorded in Milestone D in the Linux container only,
marked provisional until the change was measured on real data. That measurement is §2. The same
tests on macOS (arm64), built natively, write the same bytes, so the notes no longer say
provisional.

## 4. Thread-count and input-order invariance

`scripts/run_invariance_oracle.sh` ran on 8 tomato accessions (SRR7279481, 482, 485, 486, 487,
493, 494, 496; three of them deep enough for measured tables) over the first two benchmark regions,
with the build that keeps debug assertions on. These outputs were the same:

- the parameter fit at 1, 2, 3 and 6 threads, and with the psps reversed;
- `call-from-psps` at those thread counts, with the psps reversed, and with narrow locus-building
  regions;
- `call-from-alignments` at those thread counts and with the alignments reversed;
- `call-from-alignments` against `call-from-psps`, with one fitted parameters file.

**One check differs, by design: a run per BED line, joined, against one run over the whole BED.**
The records and genotypes are identical (469 records, 3,752 genotypes); only QUAL moves, by 1.3 or
less at nine records in ten and by 5.9 at most. Each run builds its tables from the regions it analyses. A run over one
100 kb line counts only that line, and its tables differ from the whole-BED run's by up to 0.5
Phred units at qualities 27 to 32, which is about the counting noise of 100 kb. Over the whole BED,
SRR7279482's quality 27 is charged as 30.8; over the first line alone, 30.3; over the second, 31.2.

This affects anyone who splits a `call-from-alignments` run by region. The psp route does not:
a psp carries the table of its whole `generate-psps` run, and `call-from-psps --regions` uses that
table unchanged.

## 5. Not done here

- **The oracle's baseline is not re-recorded.** Recording it accepts the output changes of §2 as
  the new reference for every later code-quality change. That waits for the owner, and needs five
  passes on a quiet machine.
- **Existing psps and parameters files** have to be regenerated before they can be used with this
  build (Milestone D's report).
