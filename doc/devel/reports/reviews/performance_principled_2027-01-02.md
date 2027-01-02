# Time and memory of `principled`, 1–2 January 2027

Branch `principled-perf`, 15 commits over `principled` at `daef89b9`, merged on 2027-01-02 (`38a798fb`).

**Every output is the same, byte for byte**: VCFs, psps (but for the line that names the program's
commit) and parameter files. A change that would have moved a result was left out; the one worth a
decision is at the end.

## 1. What changed for each command

Laptop (Apple, 6 fast cores), shipping builds, one run each, base against the branch. *Work* is the
number of processor instructions, in billions; it repeats within 1%, where the time moves by a few
in 100.

| command and data | time (s) | work | peak memory (MB) |
|---|---|---|---|
| `generate-psps`, human HG06807 at 30x, 4 Mb | 43.6 → 29.4 | 1,030 → 696 | 633 → 246 |
| the same reads, the whole genome as the ground | 82.1 → 50.5 | 1,993 → 1,144 | 1,042 → 637 |
| `generate-psps`, human HG002, the identity check's regions | 34.8 → 29.6 | 774 → 639 | 284 → 231 |
| `generate-psps`, one tomato at 11x, 8 Mb | 11.4 → 8.7 | 307 → 257 | 330 → 273 |
| `estimate-parameters`, 16 tomatoes, 100 kb, 2 threads | 43.5 → 32.5 | 2,755 → 1,989 | 147 → 145 |
| `estimate-parameters`, 63 tomatoes, 3.5 Mb, 4 threads | 1,363 → 1,012 | 139,897 → 99,984 | 561 → 550 |
| `call-from-psps`, 63 tomatoes, 3.5 Mb, 4 threads | 24.3 → 18.3 | 1,786 → 1,397 | 240 → 247 |
| `call-from-psps`, one human at 30x, 4 Mb, 4 threads | 4.5 → 4.4 | 74.6 → 74.5 | 80 → 85 |
| `call-from-alignments`, 63 tomatoes, 200 kb, 4 threads | 8.3 → 7.3 | 409 → 359 | 3,710 → 2,058 |

rick (Linux), on larger data:

| command and data | time (s) | CPU time (s) | peak memory (MB) |
|---|---|---|---|
| `generate-psps`, HG06807 at 30x, chromosome 20 | 769 → 627 | 1,010 → 869 | 331 → 285 |
| `call-from-alignments`, 100 tomatoes in 157 whole-genome CRAMs, 2 Mb, 8 threads | 751 → 675 | 2,946 → 2,501 | 5,732 → 4,499 |

**For a whole genome, expect the chromosome 20 figure and not the 4 Mb ones.** In 4 Mb, what a run
does once at its start weighs more.

## 2. What was done

**Making psps**

- *Reads that could be placed a few bases away* (`b19bf26c`). The check compared each read with the
  reference at every shift in turn. It now compares all shifts together and stops a shift once it can
  no longer matter.
- *Reference bases* (`34d8d5c0`) are read a stretch at a time, and not base by base.
- *Positions before a region* (`d86e76a0`). The walk starts some bases early, for the reads that
  reach into the region. Positions from which nothing can reach it are now passed over.
- *Choosing the positions that feed the fit* (`0734c477`, `f621d87c`): one call to the hash function
  for each position where there were several. It is most of the gain at the start of a whole-genome
  run.
- *Base-quality recalibration* (`e9e00723`). Its first pass kept every read of its region to the end;
  it now lets each one go once counted. The saving is for regions of up to 10 Mb; a whole genome is
  taken in pieces of 100 kb and gains little.
- *The list of segments of a genome* (`48b297de`): 4.4 million for a human, 390 MB before and 142 MB
  now.
- *The repeat catalog* (`e83387eb`). Where one repeat of a chromosome had to be left out, the
  chromosome's whole list was copied to do it. It is no longer copied.

**Fitting and calling**

- *SNP/indel fit* (`d22e4934`) and *hidden-duplication filter* (`94a6edc9`): the allele frequencies
  tried for a sample are computed together, which lets the processor do several at a time.
- *Duplicated and inbred segments* (`07c229ee`): the expected depth of each state is looked up, and
  not computed each time.

**Calling straight from alignments** (`9adb7a57`)

- Each open CRAM has a thread that decodes the next 10,000 reads and waits. While waiting it kept the
  memory the decoding had used. It now returns it.
- The reference under those 10,000 reads was also kept. Where reads lie far apart (an exome, GBS, a
  file cut to some regions) that is megabases for each file. It is now dropped.

## 3. Checks

- The whole test suite passes on the last commit: 6,303 tests.
- The output-identity check (`scripts/code_quality_oracle.sh --identity`), with the final shipping
  build: VCFs, parameters and catalogs identical. It reports the psps because their header names the
  commit. Psps of four cases were compared without that line: identical.
- On rick, the psp of chromosome 20 is identical, and so is the VCF of the 100 tomatoes.

## 4. Tried and left out

| tried | result |
|---|---|
| A short route for columns where every read shows one plain base | 0.6% less work, no change in time |
| Remembering the next duplicated segment between records | 1% less work, no change in time |
| Three decoded blocks for each CRAM, and not four | 2% more work, 1% less memory |

## 5. For the owner: the bases beside repeats

Calling widens each repeat by some flank bases. `generate-psps` walks those flanks a second time,
only to count bases for the fit. In the 4 Mb human case this takes about a quarter of the main
thread's time for 2.5% of the bases.

Most of the flanks hold none of the positions the fit keeps, about 1 in 1,500 over the genome. But
every flank base also enters two totals: how far the sequencer's base qualities can be trusted, and
how often a base is misread after a run of equal bases. Skipping the flanks without a kept position
would save most of that time and change those totals, so the parameters and some calls would move.

It was not done. It needs an accuracy run, and that is the owner's decision.

## 6. Where the time and memory are now

- `generate-psps`: the walk itself, and the flanks of section 5.
- `call-from-psps` on 63 samples: no single part takes more than 7% of the samples of the profile.
  The largest is the genotype probabilities for genetic groups.
- `call-from-alignments`: memory grows with the number of files, since all stay open.
- `repeat-catalog` of the human genome peaks at 3.5 GB. Not looked at; it runs once for a reference.
