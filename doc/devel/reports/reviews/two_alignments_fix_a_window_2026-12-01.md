# Two-alignments fix A: an STR allele is the read's bases across the repeat and its flank window (2026-12-01)

**What this is.** Phase 2, approach A, of the two-alignments work
(`two_alignments_case_catalogue_2026-12-01.md`). Near a repeat an aligner can write reads of one
haplotype with different CIGARs. pvc built its STR alleles from the repeat's bases and left the
flanks to the SNP/indel path, so it saw two alleles where there was one, or split one allele's
support between an STR record and a flank record. Approach A stops reading the CIGAR there: an STR
locus covers its repeat **and a few flank bases on each side**, and a read's allele is the bases it
shows between the two outer edges of that window, however the aligner arranged its events inside.
Reads with the same bases become one observation.

Branch `cq-fix-a-window` (from `cq-two-alignments-cases`, 7b66e92e). Measured against `main`
(c72e8e66, the binary the catalogue's baseline was recorded with). The measurement scripts are in
`two_alignments_fix_a_window_2026-12-01/` beside this report.

**Answer.**

- **The catalogue improves in every category and at every depth.** Cases right or split, main
  against A: constructed 26 → 33 of 60 with each aligner and with stutter, with invented haplotypes
  27 → 6; HG002 two-alignment sites 55 → 64 of 84 (invented 31 → 20); previous STR-edge sites 43 →
  56 of 104 (47 → 30); stuttering 6 → 7 of 15 (6 → 3); tomato 4 → 9 of 15 (16 → 10); issue 1, 3 → 3
  of 3 with two now right rather than split. At 100 reads a position every constructed case is
  right, at 1 and 20 samples, with both aligners and with stutter (§3.1).
- **HG002's tandem-repeat benchmark improves at every depth when a tract is judged with 10 bases
  either side**: genotypes right 1,941 → 2,040 homopolymers and 1,404 → 1,471 longer repeats at 5×,
  3,556 → 3,582 and 2,948 → 2,984 at 30×, 3,630 → 3,645 and 2,984 → 3,027 at 50×. Judged over the
  tract alone it gains at 5× and loses 7 to 48 tracts a class at 10× to 50×, mostly records that
  now carry a flank SNP with the repeat, which that comparison cannot place (§3.2). Per site, inside
  the benchmark regions, A is better at more sites than it is worse at every depth (569 against 288
  at 5×, 185 against 112 at 50×).
- **The stuttering benchmark gains** 165 right segment genotypes and loses 265 false calls; bundles
  lose 46 right genotypes (§3.3).
- **A window of 6 bases**, not 15: a wider window loses reads that cross it, and 15 bases lost
  tracts on HG002 at every depth (§1.5). **Misreads in the window are the cost**, about one more
  distinct sequence per locus; reading a flank base below Phred 20 as the reference's brings that
  back to main's level (§1.6).
- **1,326 lines of `src` fewer**: issue 1's two edge rules, the lone-misread rule, the generic
  walk's rewrite beside tracts and fix 2's exception for a substitution beside a deletion are gone,
  each removed with its scores kept (§4). psp format 1.2; files 0.3% to 1.9% smaller (§2).

## 1. The design

### 1.1 What changes

Typing widens every STR segment and bundle by up to **6 flank bases on each side**, taken from the
generic ground beside it (`region_typing::widen_str_ground`). A widened segment is measured and
called as a **one-member STR bundle** over that region. The bundle path already reads a read's
bases over a whole stretch (its *hull*), finds the reference repeat runs inside it, prices stutter
in each run and prices everything else — now the flank bases too — as substitutions or as
sequencing indels (`str_bundle_loci.md` §6–§7). So A needed no new likelihood: it reuses the
bundle machinery and moves the boundary between the two paths.

### 1.2 How the two paths split the ground

**By typing, so the split is a partition.** The widened STR region is cut out of the generic region
beside it before either path walks, so the SNP/indel path never sees the flank bases the STR record
covers, and no event in the window is counted twice. A side is widened by `min(6, gap − 15)` bases,
where `gap` is the distance to the next repeat feature or the contig's end and 15 is the flank the
STR path anchors a read on beyond its region (the bundle radius). So the anchor stays on sequence no
other repeat holds, as typing already guaranteed for an unwidened segment, and two widened
neighbours never overlap. A segment with a neighbour exactly 15 bases away on both sides is not
widened and is measured as before, from its reads' own alignments.

**Requested regions.** A cohort locus is built by the requested region that holds its first base,
and the widened locus starts up to 6 bases before the repeat. On GIAB HG002's tandem-repeat
benchmark, whose regions start and end a few bases from (or inside) their repeats, the first version
therefore called almost none of them. The run's analysed regions are now adjusted
(`run::segments::grown_over_str_ground`): a region that overlaps a repeat grows over its whole STR
region, and one that overlaps only the flank window gives that part up. Two rules were tried first
and dropped. Claiming by the repeat's first base lost 31 tracts right at 30× against the overlap
rule: regions that start inside a repeat, as chr10:125,517,735 starts three bases into its
`CCCCTC` tract. Claiming by its middle base lost 60 homopolymer tracts more: regions that end inside
one, as chr10:45,557,127 ends 11 bases into a `T27`. §7 says what
the overlap rule costs.

### 1.3 Partial reads

A read that holds one outer flank and stops inside the window is a partial observation, as at a
bundle before, scored from the end it held: the runs and fixed bases it got past are compared as
for a complete read, the run it stopped in gives a lower bound, and what it never reached says
nothing (`str_bundle_loci.md` §7.6). One change was needed. The cohort merge builds a locus only
where some sample shows two non-reference reads, and it counted complete reads only; with the
window, at 5 reads a position, many repeats had no complete non-reference read left and were never
built (HG002 chr10:100,665,466 at 5×, an `A11`/`A13` heterozygote main calls from three reads). **At an STR locus a partial
read is now compared with the reference over the end it held** — its bases against the reference's
start, or its end — and counts in both halves of the keep rule
(`SampleLocusObservations::non_reference_and_compared_reads`). Generic loci are unchanged.

### 1.4 Candidates and the emission

Unchanged from the bundle path. A candidate is a window sequence shown by two crossing reads of one
sample and a tenth of them (`str_bundle_loci.md` §7.2). Stutter acts on the repeat run: a read is
the allele with whole-unit slips in each run at that run's stutter price, then read with the
substitution rate, and a length change no run's slip makes is priced as a sequencing indel
(`str_bundle_loci.md` §7.3). A flank SNP in the window is part of the allele, so the record carries
it with the repeat.

### 1.5 The window size: 6 bases

The task started from ±15, the reach of issue 1's rule 1. A wider window loses reads that cross it:
over the 50,000 HG002 regions at 30×, the share of an STR locus's reads that cross it whole falls
from 66% at main to 54% with 6 bases and 41% with 15, and a read that stops inside the window is
weaker evidence than one that crosses. Measured with the same build at three window sizes (HG002:
genotypes right over each tract and 10 bases either side, GIAB v1.0.1, 3,944 homopolymer and 3,397
longer-repeat tracts with a truth variant; catalogue: cases right or split, and invented haplotypes):

| | main | 6 bases | 10 bases | 15 bases |
|---|---|---|---|---|
| HG002 5×, homopolymers / longer | 1,941 / 1,404 | **2,040 / 1,471** | 1,963 / 1,442 | 1,859 / 1,351 |
| HG002 10× | 2,915 / 2,359 | **2,964 / 2,404** | 2,897 / 2,372 | 2,781 / 2,284 |
| HG002 30× | 3,556 / 2,948 | **3,580 / 2,985** | 3,545 / 2,987 | 3,455 / 2,930 |
| HG002 50× | 3,630 / 2,984 | **3,642 / 3,026** | 3,612 / 3,024 | 3,536 / 2,972 |
| catalogue, constructed (minimap2) | 26, 27 invented | 33, 6 | 33, 6 | 33, 5 |
| catalogue, HG002 two-alignment sites | 55, 31 | 63, 21 | 61, 22 | 62, 21 |
| catalogue, previous STR-edge sites | 43, 47 | 56, 30 | 54, 30 | 57, 29 |
| catalogue, stuttering | 6, 6 | 7, 3 | 7, 3 | 5, 3 |
| catalogue, tomato | 4, 16 | 8, 11 | 6, 9 | 5, 12 |
| catalogue, issue 1 | 3, 0 | 3, 0 | 3, 0 | 3, 0 |

(The build measured here still had fix 2's exception and issue 1's rules, the latter inert on
widened sides, and grew a requested region over any STR region it touched; §3 has the final
build's figures.) Only 6 bases beats main in both classes at every depth; the catalogue gains
nearly all it gains at 6. The events two alignments move — a deletion before the repeat with
an extra unit, a SNP an insertion slid past — sit within a few bases of the repeat's edge.

### 1.6 Distinct sequences per locus, and the remedy

**A misread in the window makes a read's sequence one of its own.** Most of the new sequences are
single reads with a substitution in a flank base, often the base right after a homopolymer: at HG002
chr10:10,435,129 (30×), five of the 19 reads crossing a 3-base window show the `G` after a `T20` as
`T`, and with those five as a sequence of their own the sample was called `1/2` where the truth,
and main, have `1/1`.

**The remedy: a flank-window base read below Phred 20 is read as the reference's**
(`SsrLocus::mask_window_flanks`), and the read's quality gate judges its repeat bases only, so a
poor tail in the flank no longer drops a read whose repeat was read well. Repeat bases are never
changed. It decided calls: with 15-base windows at 30×, before the region and keep-rule changes,
homopolymer genotypes right over the tract ±10 went from 2,264 to 2,686 of 3,944 with it, and at
chr10:10,435,129 the call is `1/1`.

**Folding singletons one substitution away from a stronger sequence was not built.** At 3 reads a
position a true flank SNP is often seen once in a sample, and folding it into the reference's
sequence would erase it there. The bar that makes a sequence a candidate (two reads and a tenth of
the sample's) already keeps singletons out of the candidates; a singleton that remains costs one
observation row and is scored against the candidates with its substitution priced.

Distinct complete sequences per STR locus and sample, and observation rows (complete and partial)
per STR locus and sample, read from the psps:

| data | build | STR loci × samples | distinct sequences, mean (99th percentile) | rows, mean | reads crossing whole |
|---|---|---|---|---|---|
| HG002 30×, 50,000 regions | main | 24,051 | 2.04 (6) | 12.2 | 66% |
| | 6 bases, no remedy | 24,372 | 3.12 (11) | 18.0 | 54% |
| | 6 bases, remedy (A) | 24,372 | 2.15 (7) | 17.0 | 54% |
| | 15 bases, no remedy | 24,758 | 3.18 (11) | 24.6 | 40% |
| | 15 bases, remedy | 24,759 | 2.11 (6) | 23.4 | 41% |
| HG002 300×, the chr20 regions | main | 549 | 6.47 (23) | 58.0 | 64% |
| | A | 561 | 7.38 (25) | 80.6 | 53% |
| tomato, 63 accessions × 80 regions (8 Mb) | main | 273,988 | 1.21 (3) | 3.1 | 80% |
| | A | 276,516 | 1.27 (4) | 4.7 | 66% |

With the remedy, distinct sequences stay within 14% of main's at every depth measured. Partial rows
grow by about 40%: the reads that stop inside the window.

## 2. The psp format and its size

**Format 1.2** (`psp/header.rs`, `psp_file_format.md` "Format 1.2"). No field changed, but an STR
record now covers its window and its head counts anchored partial reads, so a 1.1 psp is refused,
as the 2026-11-03 rule asks. Files are **smaller**, because the generic path no longer writes a
record for each flank base the STR records took over:

| data | main, bytes | A, bytes | change |
|---|---|---|---|
| HG002 30×, one psp | 83,413,693 | 81,818,345 | −1.9% |
| HG002 300×, chr20 regions, one psp | 6,183,949 | 6,125,589 | −0.9% |
| tomato, 63 psps | 3,382,917,466 | 3,372,809,552 | −0.3% |

## 3. The scores

### 3.1 The case catalogue, against main (c72e8e66)

`run_catalogue.sh` over the inputs in `cq-two-alignments-cases/tmp/two_alignments`; A's results are
`results/20261201_144123/`, main's `results/20261201_114253/`. Direct mode; psp mode scored the same
as direct mode in every category for both.

| category | cases | right / split / wrong, main | A | samples right / split / wrong / no-call / ambiguous, main | A | invented, main → A | missed, main → A |
|---|---|---|---|---|---|---|---|
| constructed (minimap2) | 60 | 19 / 7 / 34 | 33 / 0 / 27 | 456 / 76 / 94 / 4 / 0 | 579 / 6 / 41 / 4 / 0 | 27 → 6 | 16 → 13 |
| constructed, bwa mem | 60 | 19 / 7 / 34 | 33 / 0 / 27 | 456 / 78 / 92 / 4 / 0 | 579 / 6 / 41 / 4 / 0 | 28 → 6 | 17 → 13 |
| constructed, with stutter | 60 | 19 / 8 / 33 | 33 / 0 / 27 | 458 / 77 / 92 / 3 / 0 | 579 / 6 / 42 / 3 / 0 | 26 → 7 | 16 → 13 |
| HG002 two-alignment sites | 84 | 45 / 10 / 29 | 62 / 2 / 20 | 45 / 10 / 29 / 0 / 0 | 62 / 2 / 20 / 0 / 0 | 31 → 20 | 33 → 25 |
| HG002, previous STR-edge sites | 104 | 32 / 11 / 52 | 52 / 4 / 39 | 32 / 11 / 52 / 0 / 9 | 52 / 4 / 39 / 0 / 9 | 47 → 30 | 59 → 47 |
| stuttering benchmark | 15 | 5 / 1 / 9 | 7 / 0 / 8 | 723 / 7 / 20 / 0 / 0 | 734 / 0 / 16 / 0 / 0 | 6 → 3 | 1 → 1 |
| tomato | 15 | 4 / 0 / 11 | 9 / 0 / 6 | 271 / 52 / 72 / 0 / 14 | 378 / 0 / 17 / 0 / 14 | 16 → 10 | 1 → 2 |
| issue 1 | 3 | 0 / 3 / 0 | 2 / 1 / 0 | 2 / 4 / 0 / 0 / 0 | 4 / 2 / 0 / 0 / 0 | 0 → 0 | 0 → 0 |

**By configuration** (cases right / split / wrong, and invented haplotypes; constructed with
minimap2, the bwa and stutter copies score alike):

| configuration | main | A |
|---|---|---|
| constructed, 1 sample, 3× | 1 / 0 / 14, 5 | 3 / 0 / 12, 4 |
| constructed, 1 sample, 100× | 9 / 5 / 1, 1 | **15 / 0 / 0, 0** |
| constructed, 20 samples, 3× | 0 / 0 / 15, 17 | 0 / 0 / 15, 2 |
| constructed, 20 samples, 100× | 9 / 2 / 4, 4 | **15 / 0 / 0, 0** |
| HG002 two-alignment sites, 5× / 30× / 300× | 8 / 1 / 19, 19 · 18 / 4 / 6, 7 · 19 / 5 / 4, 5 | 12 / 0 / 16, 14 · 25 / 1 / 2, 3 · 25 / 1 / 2, 3 |
| previous STR-edge sites, 5× / 30× / 50× (ambiguous apart) | 3 / 1 / 27 · 14 / 5 / 13 · 15 / 5 / 12 | 6 / 0 / 25 · 22 / 2 / 8 · 24 / 2 / 6 |

**The named cases.** The stuttering benchmark's chr1:813,131 goes from 4 samples wrong and 2 split
of 50 to 2 wrong and none split, no invented haplotype. Fix 2's guard chr10:28,797,709 is unchanged
(wrong at 5×, right at 30× and 50×). Of the previous STR-edge sites' 104 site-depths, 21 turn right
(13 from wrong, 8 from split) and one from wrong to split; one turns wrong: chr6:10,870,621 at 30×,
the misread last base that the lone-misread rule fixed, which A removed (§4). **Tomato SL4.0ch06:14,511,632 is still wrong in all 39 accessions**: its
`T5` is not an STR by the tomato typing (5 copies against a floor of 8), so it is generic ground and
outside A's reach; it needs a fix on the generic path (B or C). The 20-sample 3× cases stay wrong,
as the catalogue says they are for depth, but their invented haplotypes fall from 17 to 2.

### 3.2 HG002's tandem-repeat benchmark, four depths

`call-from-alignments --defaults --call-satellites --refine-genotypes off` over the 50,000 Tier 1
regions, scored by `benchmarks/lib/tract_qual_experiment.py` with `--truth-errors`, over main's
tract list (21,416 tracts). *Tract*: the two called sequences over the tract equal the truth's;
*tract ±10*: the same over the tract and 10 bases either side. Of 3,944 homopolymer and 3,397
longer-repeat tracts the truth calls variant:

| depth | class | both call a variant, main → A | right over the tract, main → A | right over tract ±10, main → A |
|---|---|---|---|---|
| 5× | homopolymer | 2,471 → 2,558 | 1,988 → 2,039 | 1,941 → **2,040** |
| | longer | 2,089 → 2,180 | 1,429 → 1,467 | 1,404 → **1,471** |
| 10× | homopolymer | 3,420 → 3,460 | 2,934 → 2,927 | 2,915 → **2,966** |
| | longer | 2,981 → 3,016 | 2,356 → 2,345 | 2,359 → **2,404** |
| 30× | homopolymer | 3,844 → 3,847 | 3,545 → 3,504 | 3,556 → **3,582** |
| | longer | 3,320 → 3,328 | 2,922 → 2,887 | 2,948 → **2,984** |
| 50× | homopolymer | 3,874 → 3,874 | 3,612 → 3,564 | 3,630 → **3,645** |
| | longer | 3,337 → 3,346 | 2,956 → 2,926 | 2,984 → **3,027** |

**Why the tract alone disagrees from 10× up.** The scorer rebuilds the two sequences over the tract
from the records. When a record carries a flank SNP with a length change, as A's window records do,
the boundary between tract and flank inside the allele is the scorer's guess. At chr10:117,342,393
A calls the truth's two lengths (+3 and +7 `AC` units) with the hom `T>C` four bases after the tract
inside the same alleles, and the tract comparison scores it "truth allele never offered". Tract ±10
compares whole sequences and has no boundary to guess.

**Per site** (`str_edge_fix2_early_stop_2026-11-30/sitecmp.py`, every stretch where the two call
sets differ, scored against the truth; *better* is more truth haplotypes, or as many and fewer false
ones). Split by whether the stretch lies inside one benchmark region, where the truth is complete,
or crosses a region's edge, where it is not:

| depth | inside a region: A better / worse | crossing a region edge: A better / worse |
|---|---|---|
| 5× | 569 / 288 | 123 / 242 |
| 10× | 502 / 342 | 143 / 385 |
| 30× | 235 / 174 | 119 / 432 |
| 50× | 185 / 112 | 105 / 423 |

At region edges A calls repeats main never called — those that start before a region (§1.2) — and
the truth file says nothing outside its regions, so a variant A calls there is scored false whether
it is or not. Of the 409 sites worse at 30× with no truth record at all, 380 cross an edge.

### 3.3 The stuttering benchmark

The catalogue's copy of the cohort (50 samples × 15×, `design=pcr`, seed 20261009), every sample at
every STR segment and bundle, scored by `scripts/ng_str_stutter_score.py` through the suite's
`stutter_score_callers.py`:

| | segment cells, main | A | bundle cells, main | A |
|---|---|---|---|---|
| variant, right | 57,173 | **57,338** | 10,550 | 10,504 |
| variant, same lengths, other bases | 36 | 33 | 6 | 12 |
| variant, wrong | 2,372 | **2,175** | 170 | 172 |
| variant, called reference | 1,705 | 1,740 | 177 | 215 |
| reference, right | 85,754 | **86,019** | 13,830 | 13,855 |
| reference, false call | 2,960 | **2,695** | 267 | 242 |

Segments gain on every count but "called reference" (+35); bundles lose 46 right variant cells,
38 of them to calls of the reference.

### 3.4 Tomato

No truth; the catalogue's 15 tomato cases judge A against the stutter-aware read-bases check:
right 4 → 9, accessions wrong 72 → 17 and split 52 → 0, invented haplotypes 16 → 10. One case got
worse: SL4.0ch05:10,815,261 (`T11` then `(AT)n` then `A7`; accessions right / split / wrong 17 / 6 / 4
→ 18 / 0 / 9), where the
window's record carries 14 alternative alleles spelling the `T` run, the `AT` pair and the `A` run
together, and stutter in two runs of one record mixes them. 14 accessions are ambiguous in both.

## 4. Code removed

Every removal below was made in its own step and scored; none lost a score A had, except the
lone-misread rule's one site (chr6:10,870,621 at 30×).

| removed | lines | why A makes it unnecessary | what removing it moved |
|---|---|---|---|
| `locus_generation/tract_edge.rs` — issue 1's rule 1 (a flank indel moved onto the tract) and rule 2 (an edge insertion split where the units stop), applied by both paths | 619 | the flank bases they move events out of are inside the STR record now; no path decides between flank and tract | nothing measurable: with every segment widened, the rules applied only to the sides typing could not widen |
| the STR path's call of them and the lone-misread-leftover rule (`ssr.rs`) | about 200 | the misread last base is a flank-window base, masked when its quality is low | chr6:10,870,621 at 30× right → wrong (catalogue) |
| the generic walk's rewrite of reads beside an adjacent tract, and the `AdjacentTract`/`called_ground` plumbing that fed it (`pileup/genome_walk.rs`, `pileup/generator.rs`, `locus_generation/mod.rs`) | about 250 | same as rule 1 and 2 | — |
| `run/tract_edge_length_changes.rs`, the end-to-end tests of issue 1's rules | 664 | the rules are gone; issue 1's three cases are in the catalogue, two right and one split | — |
| fix 2's exception for a substitution spelling a deletion cut short: the expected share of cut-short reads, the binomial test, four constants and their tests (`run/records.rs`) | about 250 | its motivating site (chr10:28,797,709, a `G>A` joining a flank to an `A15`) lies in the `A15`'s window | HG002 benchmark unchanged at 5×, 10×, 30×, one tract fewer right ±10 at 50×; catalogue HG002 61 → 62 right, tomato 8 → 9 right and 56 → 17 accessions wrong |

In all, 2,109 lines of `src` were removed and 783 added (`git diff --numstat 7b66e92e..` over
`src/`), the additions mostly the window, its tests and documentation. Fix 2's re-read of insertion spellings stays: it is a
generic-path rule for insertions anywhere (GIAB HG003 chr15:96,140,584).

**What could go next, not done here.** With every repeat widened, the STR segment generator with its
unit-slip delimiter now measures only the segments typing could not widen, and the stutter census
reads a widened segment's tract through the bundle locus. Measuring those few as bundles too would
let the segment generator, the segment calling path (`call_one_ssr_locus`, `select_ssr`,
`shape_ssr_locus`) and the unit-slip delimiter go. That changes the census and needs the stutter
fit re-measured, so it is left (§8).

## 5. The gate

`scripts/code_quality_oracle.sh --identity` with A's binary: **56 outputs differ from the baseline,
every one the caller writes** — every psp (format 1.2, and the STR records), every fitted parameters
file (the stutter census of a widened tract), every VCF and coverage-window file; the two repeat
catalogs and the inputs are identical. The baseline's four tomato16 outputs that main's own
contamination change already moved are among them; with every caller output moving, a comparison
against main's own gate run says nothing more. Timing was not run.

## 6. The range

- **One sample to thousands.** The window and the remedy are per read and per sample; the keep rule
  counts per sample, as before. At one sample nothing is pooled and the catalogue gains at 1 sample
  (3× and 100×) as at 20. At thousands, A adds only observation rows (about 40% more rows a locus
  and sample, nearly all partial reads) and the bundle path's per-run scoring, which was built and
  measured for bundles; a window
  sequence carried by one read in each of many samples is still held out by the per-sample bar.
- **3 reads a position to hundreds.** Fewer reads cross the window (54% against main's 66% at 30×),
  which matters most where reads are few; that is why the window is 6 bases and why partial reads now count toward the
  keep rule; HG002 at 5× gains most (99 more homopolymer tracts right ±10). At 300×, distinct
  sequences per sample grow from 6.5 to 7.4 a locus and partial rows by 39%; the masked flank keeps
  most misreads out, and the candidate bar the rest.
- **Short and long reads.** With 100-base reads the window takes 12 more bases from a read that must
  already span the repeat and two 15-base anchors, so repeats near the 100-base typing cap lose more
  complete reads than at 150. Long reads cross the window whole almost always, and are where A costs
  nothing; their indel errors in the flank are priced as sequencing indels by the bundle model, not
  masked (only substitutions at low quality are).

## 7. Risks

- **Two runs whose requested regions split one repeat both call it** (§1.2): the overlap rule trades
  the first-base rule's one-owner guarantee for the HG002 tracts it lost. A panel split for parallel
  jobs must not cut through a repeat; `generate-psps` per region and `run_ground` are the places to
  check.
- **Calls at region edges are new.** A calls repeats that cross a requested region's edge, which main
  left uncalled; their truth is unknown on HG002 (§3.2).
- **A flank SNP now travels inside the STR record**, so a tool that reads `REPCN`/the tract alone, or
  scores the tract alone, sees one record where there were two; the tract-only comparison of §3.2 is
  one such tool. Widened segments are written as bundle records (`REPCNB`, per-run `RU`/`PERIOD`).
- **Interacting stutter in one window**: a window over two close runs (tomato SL4.0ch05:10,815,261)
  lets two runs' stutter combine into many alternative alleles.
- **Cross-platform digests were re-recorded on macOS only**; Linux must be compared before merging.

## 8. Open questions, with a recommendation

1. **Window size: 6 bases.** Recommend keeping 6; it is a constant (`STR_WINDOW_FLANK_BP`), not an
   option, because its effect on the psp's meaning is recorded only by the format version.
2. **Requested-region ownership: overlap rule (A as built) or one owner per repeat.** Recommend the
   overlap rule for single runs, and refusing (or warning on) a panel whose regions cut a repeat.
3. **Measure every segment as a bundle and delete the segment STR path** (§4, "what could go next").
   Recommend measuring it next: it is the largest removal A makes possible, but it moves the stutter
   census and the fit.
4. **Tomato SL4.0ch06:14,511,632 and other two-alignment sites on generic ground.** Outside A; B or C.

## Files

- `src/region_typing/mod.rs` — `STR_WINDOW_FLANK_BP`, `widen_str_ground`; both typing routes call it
  (`repeat_catalog/segments.rs` for the catalog).
- `src/locus_generation/mod.rs` — widened segments routed to the bundle generator; the keep rule's
  partial reads at STR loci.
- `src/locus_generation/ssr.rs`, `ssr/bundle.rs`, `ssr/classify.rs` — the window's flanks on the
  measured ground, and `mask_window_flanks`.
- `src/parameter_estimation/joint/census/writer.rs` — the census of a widened segment's tract.
- `src/run/segments.rs` — `grown_over_str_ground`.
- `src/run/records.rs` — fix 2 without its deletion exception.
- `src/psp/header.rs`, `doc/devel/ng/spec/psp_file_format.md` — format 1.2.
- `two_alignments_fix_a_window_2026-12-01/` — `hg002_run.sh`, `hg002_score.sh`, `hg002_table.sh`
  (the benchmark runs and tables), `sitecmp_all.sh` and `sitecmp_inside.py` (per site),
  `stutter_run.sh`, `psp_measure.sh` with `count_obs.py` (distinct sequences and sizes),
  `per_run.sh` (catalogue by configuration). They write under the worktree's `tmp/`.
