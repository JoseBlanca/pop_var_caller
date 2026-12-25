# SNPs seen in one tomato accession at low depth: are more of them false on `principled` than on `main`?

*Measured on rick, 2026-12-25. `main` a08fbea1, `principled`
75d85ce4 (the code of 577af825), each with its own psp files and fitted parameters. 63 tomato accessions called together,
the first 30 Mb of chromosome 1 (SL4.0ch01:1–30,000,000). The design, the runs and the scripts
(`benchmarks/tomato_singletons/`) are an agent's; it stopped at an account limit when the runs had
finished, and the tables, their reading and section 4 are the coordinating session's. Nothing was
tuned on these figures.*

## Answer

**Yes, by a small amount in number, and the extra false calls are partly the one-strand pattern
seen in HG002.** Judged by reads neither caller saw:

| | SNPs called in one accession | of those judged, not confirmed |
|---|---:|---:|
| 3 reads a position, `main` | 93,368 | 632 (7 in 1,000) |
| 3 reads a position, `principled` | 95,350 | 1,164 (13 in 1,000) |
| 10 reads a position, `main` | 12,540 | 68 (6 in 1,000) |
| 10 reads a position, `principled` | 12,726 | 118 (10 in 1,000) |

In exchange `principled` misses fewer real ones: of the variant genotypes `main` is sure of at full
depth in one accession, it misses 24.9 in 100 at 3 reads a position against 26.7, and 0.9 in 100 at
10 against 1.6.

**The same runs showed a much larger fault at full depth, which this measurement was not looking
for** (section 4): `principled`'s fit of misplaced reads takes some accessions' heterozygotes for
homozygotes with half their reads misplaced. One accession goes from 3,706 confident heterozygous
SNPs to none. That comes first.

## 1. How it was measured

Every accession was thinned to 3 and to 10 reads a position (read pairs kept or dropped whole, the
same thinning for both builds) and the 63 called together at each depth and at full depth (6 to 42
reads a position). For an SNP called in exactly one accession, the judge is **that accession's own
reads that the thinning left out**: confirmed when two or more show the allele, not confirmed when
eight or more cover the position and none does, otherwise not judged. An accession counts only if
its full depth is at least twice the thinned one: all 63 at 3, 22 at 10.

Two other judges, each build's full-depth calls, are in `tables.A.txt`. They are not used for the
answer because of section 4: `principled`'s full-depth calls lack real variants.

**What this judge cannot tell.** A misread that recurs at the same place in every read of a library
recurs in the left-out reads too and counts as confirmed, so the false share is a lower bound, for
both builds. Reads from another copy of the sequence do the same. Tomato lines are mostly inbred,
and this is one stretch of one chromosome with much repeated sequence in it.

## 2. By QUAL

SNPs called in one accession; not confirmed, of those judged, in 100:

| QUAL | 3 reads: `main` | `principled` | 10 reads: `main` | `principled` |
|---|---:|---:|---:|---:|
| under 10 | 4.2 of 6,258 | 18.5 of 627 | 6.9 of 160 | 38.5 of 39 |
| 10–15 | 1.3 of 4,196 | 7.6 of 1,316 | 7.8 of 116 | 18.3 of 60 |
| 15–20 | 0.7 of 9,970 | 6.3 of 3,054 | 0.6 of 154 | 21.8 of 55 |
| 20–30 | 0.6 of 13,220 | 6.7 of 5,001 | 2.1 of 236 | 21.2 of 137 |
| 30–50 | 0.2 of 18,088 | 1.3 of 22,675 | 0.2 of 571 | 6.2 of 352 |
| 50 or more | 0.3 of 38,549 | 0.2 of 58,988 | 0.4 of 11,047 | 0.2 of 11,759 |

The low bands look much worse on `principled`, but they also hold far fewer calls: it gives real
singletons higher QUAL, so what is left below 30 is richer in false ones. QUAL separates true from
false better, and it is not the same scale as `main`'s. **At the same number of calls** (each
build's best by QUAL), the difference is smaller: at 3 reads 960 not confirmed against 632, at 10
reads 87 against 68.

SNPs called in two or three accessions go the same way: at 3 reads 1,958 of 467,598 not confirmed
against 679 of 458,808 (4 in 1,000 against 1.5), at 10 reads 433 of 76,554 against 137 of 75,418.
Indels cannot be judged by this method.

## 3. What the extra false calls look like

SL4.0ch01:6644872 `C>G`, SRS3394599 at 3 reads a position, called `1/1` at QUAL 33: three reads
show `G`, all on the forward strand, at bases 124, 148 and 142 of 151, each with five to seven
other differences from the reference. None of the 23 left-out reads shows it. `main` does not call
it.

Of the SNPs only `principled` calls, with three or more reads showing the allele:

| | all those reads on one strand | most of them with 3 or more other differences (any number of reads) |
|---|---:|---:|
| 3 reads, not confirmed | 24 of 36 | 287 of 466 |
| 3 reads, confirmed | 341 of 974 | 1,890 of 3,873 |
| 10 reads, not confirmed | 27 of 38 | 45 of 70 |
| 10 reads, confirmed | 94 of 223 | 138 of 290 |
| called by both builds and confirmed, 10 reads | 606 of 11,717 | 814 of 11,987 |

So the one-strand pattern is there, about two in three against about four in ten among the real
ones only `principled` calls. In HG002 it was 84 in 100 against 23. The reads concerned also tend to
differ from the reference elsewhere, near their ends, which points to reads in the wrong place or
badly aligned as well as to misreads. A term for a misread recurring on one strand would address part
of this, not all.

## 4. At full depth, `principled` loses heterozygotes in some accessions

**A real site.** SL4.0ch01:1587913 `G>A` in SRS3394594: 15 of 15 reads show `A`; `main` calls `1/1`
at GQ 55. At 10 reads a position `principled` calls it too, QUAL 102. At full depth `principled`
writes no record.

**Why.** For samples of 15 reads a position or more, `estimate-parameters` fits the share of
misplaced reads from the sample's own reads. For HG002 it is 0.0002. Here it is 0.2 to 0.5 in 11 of
the 72 read groups fitted that way and 0.01 to 0.2 in 17 more. A homozygote with half its reads
misplaced looks the same as a heterozygote, and the fit chose the first. Calling then believes the
sample's reads are half foreign, and discounts them.

Confident (GQ 30 or more) SNP genotypes in the first 6 Mb:

| accession | fitted share of misplaced reads (largest read group) | heterozygous, `main` | `principled` | homozygous, `main` | `principled` |
|---|---:|---:|---:|---:|---:|
| SRS3394598 | 0.50 | 3,706 | 0 | 2,290 | 1,453 |
| SRS3394594 | 0.39 | 111 | 0 | 2,943 | 2,926 |
| SRS3394549 | 0.37 | 133 | 0 | 2,134 | 2,053 |
| SRS3394568 | 0.27 | 3,534 | 3 | 1,724 | 1,800 |
| SRS3394560 | 0.23 | 99 | 8 | 2,170 | 2,207 |
| SRS3394561 | 0.12 | 95 | 43 | 2,984 | 3,008 |
| SRS3394599 | 0.008 | 875 | 899 | 36,515 | 37,044 |
| SRS3394605 | 0.005 | 146 | 308 | 2,778 | 2,696 |

There is no truth here, so some of `main`'s heterozygotes may be false (reads of two collapsed
copies). But a caller that finds none in an outbred accession where the reads split evenly is wrong.
The earlier reviews measured this fit on 2 Mb of the same accessions, where the largest share was
0.009, and on HG002; neither shows it. It does not touch samples under 15 reads a position. It is
being fixed on branch `floor-hets`.

## 5. Not done

- The rest of chromosome 1 (two more parts were planned; the first has enough calls to answer).
- Full-depth judgement of indels and of repeats free of section 4's fault.

Left on rick: `~/dv-gap-day/tomato-singletons/`, 33 GB.
