# Implementation plan: the other copy's fingerprint as a read-class key

*Plan, 2026-12-15, branch `read-stray`. Builds [`../spec/read_stray.md`](../spec/read_stray.md) §3.5,
approved by the owner on 2026-12-15. Measurements behind it: §3.5 there.*

**Part A was built, measured and rejected; part B was never built.** The prototype and its switches
(`PVC_FINGERPRINT_OWN`, `PVC_FINGERPRINT_FLOOR`, `PVC_FINGERPRINT_SET_ASIDE`) were removed from pvc on
2027-01-02. The code is in commit 50d5d9f3.

## 1. Shape of the build: a prototype first

§3.5 needs two things that cost most of the work: deciding which positions are the sample's own
variants from `call-from-psps`'s first pass, and carrying a per-read mask in the psp (format 1.7) so
that the decision can wait until calling. Neither tells us whether the key pays. So the build comes
in two parts:

- **Part A, the prototype (steps 1 to 4).** The read class gets the key end to end: codes, the
  psp's class byte, the fit, the table, the parameters file, the likelihood. The walk decides the
  fingerprint itself, from a list of the sample's own variant positions given in a file
  (`PVC_FINGERPRINT_OWN=<path>`, research only), and writes the read into a fingerprinted class.
  The psp format does not change: a fingerprinted class is a class code the 1.6 reader already
  accepts once the codes are widened. The file is made from an earlier run's calls, which is what
  `probe3.py` measured with (506 sites cleaned, 19 heterozygotes harmed).
- **Part B, the design of §3.5 (step 6), only if part A pays.** The first pass decides "own", the
  psp carries masks, the file goes.

Without the switch no read is fingerprinted, so part A must leave every output byte-identical. That
is the check at every step.

## 2. Steps

### Step 1 — the codes

`src/read/read_class.rs`. `ReadClass` gains `fingerprint: bool`. `ReadClassCode` keeps
`3 · part + placement` for unfingerprinted classes (0 to 80, as stored in every psp today) and adds
81 for a fingerprinted one (81 to 161). `ReadClassCode::COUNT` becomes 162; `class()` decodes both
halves. Helpers: `mapq_part()`, `placement()`, `is_fingerprinted()`, `with_fingerprint()`.

Every place that takes a code apart by `/ 3` or `% 3`, or sizes a table by the count, uses the
helpers. Found today: `misplacement_table.rs` (`class_index`, `site_improbable_under_aa`,
`SiteSample::offer`, `table_of`), `misplacement_collector.rs` (`class_reads_of`), `read_stray.rs`
(`from_section`), `cli/call_from_psps/misplacement.rs` (`section_of`), `likelihood/generic.rs`
(tests).

The psp's class byte needs no change: `decode_read_classes` accepts any code `class()` accepts.

**Test:** every code 0 to 161 round-trips through `class()`; codes 0 to 80 are what they were.

### Step 2 — the fit, the table, the parameters file

`src/parameter_estimation/misplacement_table.rs`, `src/calling/read_stray.rs`,
`src/calling/parameters_file/`.

- `CLASSES` becomes 162; `class_index(part, placement)` keeps its meaning and
  `fingerprinted_index(part, placement)` adds 81.
- **Pooling (§3.2, §3.5):** an unfingerprinted class pools as now. A fingerprinted class with fewer
  than 100 reads borrows, in order, its MAPQ band over mate placements (fingerprinted), every
  fingerprinted class of the read group, the sample's read groups; otherwise absent, so its reads
  take the stated value.
- **The floor is read over the top class with the mate in place, fingerprinted and not together**
  (§3.5): reads and expected misplaced reads summed, then the rate. The fingerprinted top class gets
  its own `t_k` like any other class (it is not the floor's class).
- `site_improbable_under_aa` and `SiteSample::offer` read the part through the helper.
- **Parameters file:** `MisplacementClassRow` gains `fingerprint: bool`, written only when true and
  read as false when missing, so a file without fingerprinted rows is byte-identical and old files
  still read. `from_section` forms the code from it. The report line names fingerprinted classes
  `2x/f`, `2x/e/f`.

**Tests:** a table with fingerprinted classes thin and thick pools as stated; the floor with reads
in both top classes is the pooled rate; a parameters file round-trips with and without the field.

### Step 3 — the walk (the prototype's decision)

`src/locus_generation/pileup/open_record.rs`, `shared_differences.rs`, `genome_walk.rs`.

1. **Per-chain contributions, only under the switch.** When `PVC_FINGERPRINT_OWN` is set, an
   observation leaving the record keeps, beside its rounded split, each chain's class, read count,
   MAPQ sum and unrounded misplacement tally (`SequenceObservation`, a field not written to the psp,
   empty otherwise so nothing is allocated).
2. **The own-variant positions** are read once per process from the file: lines
   `contig index<TAB>position`, the contig as its 0-based index in the reference's `.fai` order
   (the walk knows contigs only by that index) and the position 1-based. A script making the file
   from a VCF maps names to indices with the `.fai`. The prototype assumes one sample per walk, which
   is how `generate-psps` runs on the data it will be tried on.
3. **`SharedDifferenceStore::fingerprint`**, called beside `annotate` when the switch is on: for
   every sequence at the locus **including the reference**, the positions within 800 bases, outside
   the locus, where two or more of its pairs show the same substitution and that are not in the
   own set. A chain carrying one is fingerprinted: the observation's split is rebuilt from its
   chains' contributions with those chains' codes moved to the fingerprinted half. Reads, MAPQ sum
   and the observation's totals do not change; the misplacement sums are re-rounded per class from
   the chains' floats.
4. `annotate` and the `foreignDiff` lists are unchanged.

**Tests:** the §3.5 example (two pairs sharing a difference at an uncalled position) moves both
pairs' reads to fingerprinted classes; a difference at an own position, or shown by one pair, moves
nothing; with the switch off the observation is unchanged; the totals equal before and after.

### Step 4 — oracle and laptop checks

- The test suite, and the oracle (`doc/devel/...` oracle baseline): with the switch off, outputs
  byte-identical.
- A tiny fixture run with the switch on: fingerprinted classes appear in the psp and the
  parameters file, and calling reads them.

**Done (2026-12-15).**

- The test suite passes (5,722 library tests and the integration tests).
- **Switch off, outputs unchanged:** the code-quality oracle's 69 checksums (catalogs, psps,
  parameters files, VCFs, window files) match the build of the commit before this work. Both
  builds ran with `PVC_AUTOZYGOSITY=off`, because on this branch the windowed inbreeding refuses to
  call tomato16 (one sample switches 12.2 times a megabase); that refusal is the branch's, not this
  change's.
- **Switch on, the oracle's HG002 region** (317 kb at about 290 reads a position; own positions:
  the 454 records of the switch-off call). Fingerprinted classes reach the parameters file — top
  class in place 844 reads, top class elsewhere 869, MAPQ 30–39 elsewhere 870, each counted at the
  fit's AA sites — and calling reads them. All three came out at the stated value: their rate
  less the floor is below what the aligner states. The floor moves from 5.23e-4 to 5.27e-4, which
  moves QUAL slightly at 371 of the 454 records (for example 6,610.3 to 6,612.1); no genotype
  changes. The region is too small to say anything about accuracy.
- Not covered by the prototype: reads a held locus gains after it closes (the clipped-read rules)
  keep their unfingerprinted class.

**PAUSE: report to the owner.** The measurement needs psps regenerated with the switch, and the
reads live on rick.

### Step 5 — the measurement on rick (with the owner's go-ahead)

HG002 30x, whole genome, model on, fit-based set-aside rule, `PVC_FINGERPRINT_OWN` from the
`genome2` run's calls (positions where HG002's genotype is not reference). Same route and scoring
as `rick_genome2.sh`. Compared with `genome/off` and `genome2/on`:

- vcfeval SNP and indel false, missed, wrong genotype at true sites;
- the fitted rates of the unfingerprinted classes, against `genome2`'s, and the fingerprinted ones;
- the share of reads fingerprinted.

The HG003 mixes (contamination) are a second run if the first pays: the floor over both top
classes must still follow the contamination.

**Done (2026-12-15, rick `~/read-stray-work/rs2/genome3`, binary 17a36818).** Own positions: 8.86
million (every base of the REF allele of each record `genome2` gives HG002 a non-reference
genotype). vcfeval with no QUAL threshold; false = allele-mode false positive, missed =
allele-mode false negative, wrong genotype = genotype-mode false positive at a site allele mode
counts true (`tmp/rs/score3.sh`; these definitions give 9,099 false SNPs for `genome/off`, not the
8,959 quoted earlier):

| | off | genome2 (fit-based rule) | fingerprint |
|---|---|---|---|
| false SNPs | 9,099 | 5,478 | 5,426 |
| missed SNPs | 23,108 | 26,718 | 26,831 |
| wrong genotype at true SNPs | 3,133 | 2,498 | 2,483 |
| false indels | 1,309 | 1,143 | 1,123 |
| missed indels | 8,187 | 8,421 | 8,448 |

Against `genome2`: 109 false SNPs removed and 57 new ones (net −52); 57 missed SNPs recovered and
170 newly missed (net +113), 169 of the 170 heterozygous in the truth. **The key does not pay as
built.**

Why it is weak: only 124,208 of the 39.2 million reads at the fit's homozygous-alternative sites
were fingerprinted (3 in 1,000), and the fingerprinted classes fitted a misplacement chance of
about 1 in 100 to 1 in 20 (top class in place: Phred 20.8, 1 in 120), against the floor of 4 in
10,000. The read-level check of §3.5 implied roughly one fingerprinted read in two at those sites
was misplaced. The walk's definition differs from that check's in reach (800 bases against 100),
so the fingerprint is likely diluted by own reads sharing differences the calls do not list
(missed variants, misalignment around indels); not yet measured.

**Why, measured (rick `~/read-stray-work/rs2/probe/result4.txt`, `tmp/rs/probe/probe4.py`).** On
the read-level check's genome-wide sample of sites, the walk's definition marks 5,003 of 14,491
reference reads at truth-AA sites with extra reference reads, against 618 of 38,308 alternative
reads: 89% of the marked reads there are misplaced. Reach (800 or 100 bases), pairs or single reads,
and sharing within one sequence or across all make little difference. At clean truth-AA sites 280 of
76,712 own reads are marked (about half by truth variants pvc missed). **The fit-based set-aside
rule removed the sites where the marked misplaced reads are**, so the fingerprinted classes were
fitted on clean sites.

**Set-aside fix (93e9062d), re-call of the same psps (rick `genome4/fp2`):** the rule judges a site
on its unfingerprinted reads, and a site set aside keeps its fingerprinted reads and alternative
reads. Fingerprinted top in-place class: Phred 14.1 (1 in 26). Floor 3.98e-4 → 5.45e-4, foreign
share 1.19e-3 → 1.64e-3. Against `genome2`: false SNPs 5,478 → 5,292 (279 removed, 93 new); missed
SNPs 26,718 → 27,456 (780 newly missed, 775 heterozygous, 42 recovered); wrong genotype 2,498 →
2,470; false indels 1,143 → 1,100; missed indels 8,421 → 8,522. The 780 lost were weak calls in
`genome2` (median QUAL 4.2; on average 4.6 alternative reads of 22) and get no record now. Likely
cause, not yet tested: the floor pooled over both top classes rises with the fingerprinted class's
rate, and the foreign share with it.

**Night of 2026-12-15 (rick `~/read-stray-work/rs2/night`, `probe5`).**

*The floor, tested (re-calls of the same psps, binary 61eacac5, research switches
`PVC_FINGERPRINT_FLOOR`, `PVC_FINGERPRINT_SET_ASIDE`):*

| | genome2 | fix, pooled floor (fp2) | fix, floor from the plain class (fp3) | old set-aside, plain floor (fp4) |
|---|---|---|---|---|
| floor | 3.66e-4 | 5.45e-4 | 4.52e-4 | 3.85e-4 |
| false SNPs | 5,478 | 5,292 | 5,359 | 5,434 |
| missed SNPs | 26,718 | 27,456 | 27,085 | 26,784 |
| wrong genotype at true SNPs | 2,498 | 2,470 | 2,468 | 2,486 |
| false indels | 1,143 | 1,100 | 1,102 | 1,123 |
| missed indels | 8,421 | 8,522 | 8,482 | 8,441 |

The pooled floor was part of the loss, not all of it: every variant removes false SNPs at a cost
of two to five times as many missed ones.

*Per site (`tmp/rs/probe/probe5.py`, the walk's definition; sites: genome2's 5,336 single-base
false SNPs, 5,000 random true heterozygous SNPs it calls, the 780 heterozygotes fp2 lost):*

| own variants = | false: sites with ≥2 fingerprinted variant reads | true hets: same | lost hets: same |
|---|---|---|---|
| genome2's written calls | 1,812 (34%) | 16 (0.3%) | 211 (27%) |
| written calls and the truth | 1,782 | 11 | 8 |
| written calls and every difference ≥1 in 5 covering reads show | 1,271 | 8 | 151 |
| every record pvc made, the filter's dropped ones too (`--hidden-dup-tag`) | 1,653 | 15 | 209 |

- **The heterozygotes lost are lost to pvc's own misses**: with the truth's variants counted as
  own, their fingerprints all but vanish (211 → 8) while the false SNPs' stay (1,812 → 1,782).
  The fingerprint's cost is in the own-variant list, not in the signal.
- **The true variants behind the lost heterozygotes' fingerprints have no record in pvc at all**:
  counting the hidden-duplication filter's dropped records as own changes almost nothing (211 →
  209), and pvc writes no homozygous-reference records. These heterozygotes have a low variant
  share (median 0.22, 22 reads); their haplotype carries other variants pvc misses, and its read
  pairs share them as another copy's would.
- Depth does not separate the two: sites with ≥2 fingerprinted variant reads have a median depth
  of 28 among false SNPs and 22 among the lost heterozygotes, though the false ones reach higher
  (90th percentile 49 against 28). In both the variant reads' MAPQ is lower (medians 58 and 61,
  against 70 at ordinary heterozygotes).
- A local read share cannot stand in for the truth: at a duplication the other copy's reads are a
  large share too, so it removes a third of the false SNPs' fingerprints and few of the lost
  heterozygotes'.
- **The site-level signal is the hidden-duplication filter's shared-difference rule**
  (`hidden_paralog_filter.md` §12), which dropped 10,641 records in genome2. The 1,812 false SNPs
  survived it because 1,607 of them have `PARALOG_POST` below its 1 in 1,000 gate (the gate exists
  because the rule alone removes more true calls than false).

*A site condition that pays (40,000 more true heterozygotes, same sampling; rick
`probe5/big`).* Of 40,000 true heterozygous SNP calls, 145 have ≥2 fingerprinted variant read pairs
(36 in 10,000) and 10 have **at least half of their variant read pairs fingerprinted, and two or
more** (2.5 in 10,000). Scaled to genome2's 2,036,623 true heterozygous SNP calls and set against
its 5,336 single-base false SNPs:

| condition on a heterozygous call | false SNPs it holds at | true heterozygotes it holds at (scaled) |
|---|---|---|
| ≥2 variant pairs fingerprinted (the shared-difference rule without its gate) | 1,812 | about 7,400 |
| ≥ half of the variant pairs, and ≥2 | 1,148 | about 500 (10 sites; roughly 250–950) |

The second is a candidate replacement for the shared-difference rule's `PARALOG_POST` gate
(`hidden_paralog_filter.md` §12): the share of the variant pairs that carry the other copy's trace,
rather than the depth model's word that the sequence is duplicated. It needs, per observation, how
many of its read pairs carry a shared difference, which the psp does not hold today (it lists the
positions only). Not built; for the owner.

**PAUSE: report to the owner.**

### The share rule (owner, 2026-12-16: build it, with both actions, and measure on rick)

> **Removed from the code on 2027-01-02**, with its switch `PVC_FOREIGN_SHARE`: it was never on by
> default and its result below was no gain. The code is at 50d5d9f3. Every psp still stores the masks
> it read.

The owner's reading: the fingerprint's signal is there but diluted when it is mixed into the
read-class table and its floor; use it directly at calling, on the allele. Agreed in form: a rule
on the allele (not on reads, which would turn a true heterozygote with a missed neighbour into a
confident `0/0` by removing only its variant reads), judged per sample so that one sample's
duplicated copy does not remove the site from the others.

**The rule.** In one sample, at a heterozygous call holding the reference and one alternative: if
at least 2 of the alternative's read pairs, and at least half of them, carry a shared difference at
a position inside the walked regions that no record covers, the rule holds at that sample. The
"uncalled" test is the shared-difference rule's own (`hidden_paralog_filter.md` §12: every parked
record counts as a call, flagged or not). No `PARALOG_POST` gate. Records the hidden-duplication
filter or the gated shared-difference rule already remove are not judged.

**Two actions** (`PVC_FOREIGN_SHARE`, research switch, off by default):

- `nocall`: the sample's genotype is written `./.`;
- `ref`: the allele is taken from the sample, which leaves `0/0`.

Both are applied to the written line in the filter's pass three (`rewrite_genotypes`); the record
gains `FOREIGN_SHARE=<samples>` (an undeclared research key). `ref` is the owner's "remove the
allele during calling" taken after genotyping: the genotype left without the allele, with the
quality fields unchanged and no frequency refitted. In one sample's vcfeval score the two are
identical (both remove the call); they differ in which sites end up `0/0` against `./.`, counted
from the records carrying `FOREIGN_SHARE` against the truth. `PVC_FOREIGN_GATE=off` with the rule
on turns the gated rule off, to see whether the share rule replaces it.

**What was built.** psp 1.7: each observation carries, beside its shared-difference list, one mask
a read pair over that list (`SequenceObservation::shared_difference_masks`; a pair carrying none is
a zero, so the count is the observation's pairs; a pair is listed at the first observation of its
sequence that names it). The merge gathers an allele's masks per sample
(`AlleleSharedDifferences::pair_masks`), the record carries them to the spill beside the positions
(`HetSharedDifferences::pair_masks`), and pass three decides (`samples_held_by_share`).

**Runs on rick** (`tmp/rs/share/rick_share.sh`): HG002 whole genome at 30x and 10x, psps
regenerated, four calls from them: `base`, `nocall`, `ref`, `nogate`.

Scoring needs the research key declared: bcftools refuses to subset samples while an INFO key is
undeclared, so the arms with the rule on were scored after `bcftools annotate -h` adds a
`FOREIGN_SHARE` line (`tmp/rs/share/rick_share_rescore.sh`).

**Result (2026-12-16; vcfeval inside the confident regions, SNPs and indels together).**

| Depth | Records the rule held | False calls, base → rule | True variants found, base → rule | F |
|---|---|---|---|---|
| 10x | 3,748 | 23,494 → 22,893 (−601) | 3,696,077 → 3,695,569 (−508) | 0.9714 → 0.9714 |
| 30x | 12,982 | 6,822 → 6,131 (−691) | 3,855,386 → 3,854,390 (−996) | 0.9946 → 0.9945 |

`ref` and `nocall` score identically, as expected: in one sample both take the call away. At 10x
the rule removes about six false calls for every five true ones; at 30x about seven for every ten
true ones. `nogate` (the rule on, the gated rule off) changes two things at once and does worse at
both depths (10x: −322 false, −487 true). On HG002 the share rule is a roughly even trade, not a
gain; where its `./.` against `0/0` choice matters is a cohort, which this run does not measure.

### Settled sites and the floor as contamination (2026-12-16)

The floor (§5 of `read_stray.md`) stands in for contamination when no sequencing batches are
given. Checked on the structured simulation (48 samples, F_ST 0.25, five libraries contaminated at
2–5 %; `tmp/rs/share/rick_contam_sim2.sh`), four arms: read-stray off/on × batches given or not.

- **30x.** The floor tracks the planted share (planted 2/2/3/5/5 %, floor-based 2.6/2.4/3.5/4.0/4.1
  %, the contamination model 1.7/1.7/2.9/3.4/3.3 %), and the arm with the floor and no batches
  calls with fewer false heterozygotes in the contaminated samples (3 against 7) than the
  contamination model. Without either, the run refuses (conA2's inbreeding segments switch 5.1
  times a megabase, limit 5).
- **10x and 3x.** Every arm without batches refuses to call: contaminated samples' inbreeding
  segments switch 15–24 times a megabase at 10x. The floor is fitted in call-from-psps's first pass
  after those segments, so it cannot protect them; the contamination model is fitted earlier, in
  estimate-parameters.

**The settled-sites bug.** Below 15x mean depth a cohort sample fits its table from settled sites
(prior of homozygous alternative ≥ 0.999 given the other samples). The frequency behind that prior
was the windowed inbreeding fit's, kept 1/(4n) from 0 and 1: at 48 samples it could not exceed
0.9948, so no site settled below about 250 samples. Fixed in b69a904a (the route reads the
unbounded frequency; the inbreeding fit keeps its margin). At 10x every sample now fits from 58
sites (before: none); the calls barely move (clean samples: 22,405 → 22,407 true heterozygotes
found of 22,987; false heterozygotes 85 → 86; contaminated samples unchanged). At 3x still no site
settles.

**Why settled sites cannot see contamination.** A site is settled when the other samples are all
homozygous alternative, so another cohort sample's reads there carry the alternative too.
Contamination from inside the cohort is invisible at exactly those sites; the 10x floors (0 to
0.0046, with the 5 %-contaminated libraries at 0 and 0.0016) show it. §10 Q4's choice — no
foreign share for a shallow cohort sample — is right, and below 15x contamination is the
contamination model's alone. Together with the ordering above, the contamination model cannot be
replaced by the floor.

**Further checks.** A 10 %-contamination run at 30x was invalid as first made: `samtools merge`
renamed the contaminating reads' read group (no `-c`), so they formed a library of their own;
re-run with `merge -c -p` (`rick_contam10b.sh`). An F2 at 15x gave no floor at all (1,062 SNPs in
4 Mb, and settled sites never exist in an F2); the contamination model put all 50 plants at 0 %.
Re-run at 30x with `snp_rate=0.005` (`rick_f2_30x.sh`) so the plants fit from their own reads.

**Results of the two re-runs (2026-12-16, b69a904a).**

- *10 % contamination at 30x* (inbA04, inbC04, outA02 each given 10 % of another sample's reads,
  one read group). Estimated share of foreign reads, floor-based against the contamination model:
  inbA04 14.0 % / 12.3 %, inbC04 13.0 % / 11.0 %, outA02 11.6 % / 14.3 %; conA2 (planted 5 %) 4.0
  % / 4.2 %. Both find it. Without batches every arm refuses: inbC04's inbreeding segments switch
  31 times a megabase (limit 5), with the floor fitted or not — the ordering problem above. With
  batches the calls are the same with read-stray on or off (outA02: 19 false heterozygotes at
  reference sites, 28 at homozygous-alternative sites; 1,057 of 1,077 true heterozygotes found).
- *F2 at 30x* (50 plants, 4 Mb, `snp_rate=0.005`). Every plant fits its floor from its own reads;
  the largest floor-based foreign share is 0.36 %, and the contamination model puts all 50 at 0 %.
  Hybrids are not read as contaminated. The four arms' calls are the same to within one
  heterozygote (80,135 of 82,532 found; 522 false heterozygotes at reference sites).

So the floor measures contamination at 30x as well as the contamination model does, without
batches, and does not mistake hybrids for it; what stops it replacing the model is that it is
fitted after the inbreeding segments, and that below 15x it is not fitted at all.

### Step 6 — the design of §3.5 (only if step 5 pays)

The first pass decides "own" from its genotypes; the walk lists the reference sequence too and
stores each read's mask over its observation's list; the psp moves to 1.7; calling forms the
fingerprinted class from mask and genotypes; `PVC_FINGERPRINT_OWN` is removed. Its own plan, after
step 5.

## 3. What could go wrong

- **The own-variant file comes from final calls**, better than the first pass's genotypes will be.
  Step 5 measures an upper bound for step 6; step 6 must be measured again.
- **The class count doubles**, so per-class arrays double: 162 entries a read group, negligible.
- **A fingerprinted class may come out at a very high rate** (about 1 in 3 at every MAPQ in
  `probe.py`); with many reads at a site all fingerprinted, a true allele could be explained away.
  The 19 heterozygotes of §3.5 are the warning; step 5 counts heterozygotes lost.
