# ng — the segments file

*Reference, 2026-12-27, revised 2027-01-01. Written by `pvc estimate-parameters` beside its parameters
file, as `<output>.segments.tsv`, and read by `pvc call-from-psps`. `pvc dev detect-segments` writes it
alone. How the segments are found is in
[`../impl_plan/duplicated_and_inbred_segments.md`](../impl_plan/duplicated_and_inbred_segments.md)
§4.1 and §7; the code is `src/segment_detection/file.rs` (the format) and
`src/cli/segments_of_the_run.rs` (the file beside a parameters file).*

## 1. What it is for

Some samples of a cohort carry a stretch of the genome in more copies than the reference has. Their
reads from every copy land on the one the reference shows, and where the copies differ the sample
looks heterozygous. The file says, for each sample, where those **duplicated segments** are, so that
the sample is called `./.` there and the other samples are called as usual.

**A record that a segment only touches is `./.` too.** Take a deletion of `chr01` 182,000–182,005 and
the sample of §2, whose segment ends at 182,000: the sample is left out of the whole record, because
part of the reads that show the deletion, or do not, come from the other copies. Records of other
samples can be the wider ones: if the sample shows a SNP at 182,004 and another sample a deletion
from 181,999 that reaches it, the first is left out of the record that holds both. How the merge
does it is in [`cohort_merge.md`](cohort_merge.md) §4.7.

The file also says how inbred each sample is **along its genome**: a selfed line is homozygous
almost everywhere, except where a segment came in from a recent cross. Calling uses the coefficient
of the place it is calling.

**Duplicated segments are looked for in cohorts of five samples or more.** In a smaller one the other
samples are too few to tell a duplication from uneven depth, and the file has no duplicated segment. It
says so in its third line, and calling then leaves duplications to its final filter.

A run with `--defaults`, or of `call-from-alignments`, has no segments file. It treats each chromosome
as one segment that is not duplicated, with the sample's genome-wide inbreeding coefficient.

## 2. An example

Fields are separated by tabs; they are aligned here for reading.

```text
##pvc-segments=2
##psp-set-digest=d0f5f8638bf7f451
##duplicated-segments=looked_for
sample      C01  segments  0.787369  0.5143  0.9979  9500  2  2
duplicated  C01  chr01     177001    182000  4.00    1.000
duplicated  C01  chr01     415001    419500  3.00    0.999
inbreeding  C01  chr01     1         0.989800
inbreeding  C01  chr01     2310001   0.012400
sample      C02  not_inbred  0.041200  0.0000  0.9120  0  0  0
```

C01 carries two duplicated segments, of 5,000 and 4,500 bases. It is inbred from the start of
`chr01` to position 2,310,000, and not inbred from there on.

## 3. The lines

**Positions are 1-based and both ends are inside.** Contigs are named as in the reference. Segments
are whole windows of 500 bases, but for one that reaches the end of its contig, which ends there.

The first three lines are the format, `2`; the digest of the psps the segments were found in; and
whether duplicated segments were looked for, `looked_for` or `not_looked_for`. The digest covers each
psp's sample name and its closing record, in any order of the files.

**The file is the same wherever the segments come from.** Where duplications were looked for, they and
the inbred segments were found together, from the psps' summaries and before the fits. Where they were
not, each sample's inbreeding along its genome was estimated after the fits, from the reads at the
cohort's SNPs ([`local_autozygosity.md`](local_autozygosity.md)), and no `duplicated` line is written.

Each sample has one `sample` line, followed by its own lines:

| line | fields after the sample's name |
|---|---|
| `sample` | outcome (§4); inbreeding coefficient over the genome; how often inbred and not inbred genome alternate, per megabase; share of the genome where the two are told apart with a probability of 0.9 or more; duplicated bases; number of `duplicated` lines; number of `inbreeding` lines |
| `duplicated` | contig; first position; last position; copies, on average over the segment; probability that it is duplicated, on average over the segment |
| `inbreeding` | contig; first position; inbreeding coefficient |

**A `duplicated` line is also written where only patches of another copy's reads are placed**, a few
kilobases at a time, because the copies are too different in between. The number of copies cannot be
told from so few reads: those windows count as 3 in the average, the fewest a duplication has.

**And where the sample lacks the place and copies elsewhere give it reads.** In the tomato, 12 of 63
accessions have no reads from 4.7125 to 4.7695 Mb of chromosome 1, but for a few kilobases where every
read is another copy's. The whole place is written as one segment, or a few. How many copies there are
is not known; it is written as 3.

An `inbreeding` line holds from its position to the next one's on the same contig, or to the
contig's end. The coefficient of a place is judged from the genome around it and not from the place
itself: calling multiplies it by the reads of that same place, which would otherwise count twice.

## 4. The outcome of a sample

| outcome | what it means | how the sample is called |
|---|---|---|
| `segments` | inbred segments were found and can be trusted | with its `inbreeding` lines |
| `not_inbred` | no inbred segment was found | at its genome-wide coefficient |
| `untrustworthy` | inbred and not inbred genome alternate more than 5 times a megabase, or fewer than 75 of every 100 windows are told apart | at its genome-wide coefficient |
| `declared` | the user gave the coefficient with `--inbreeding`, and duplications were not looked for, so nothing was estimated | at the coefficient given |

The genome-wide coefficient is the one in the parameters file. A coefficient the user gave with
`--inbreeding` is used everywhere, whatever the outcome.

**Duplicated segments count whatever the outcome.**

**The final filter uses another model where duplicated segments were looked for**, found or not:
samples with one copy may carry either allele ([`hidden_paralog_filter.md`](hidden_paralog_filter.md)
§3.2). With `not_looked_for` it is the filter of a run with `--defaults`.

## 5. The file and its parameters go together

**The parameters file names its segments file by digest**: `segments_file` in its `[autozygosity]`
section. A run of `call-from-psps` looks for `<parameters>.segments.tsv` and refuses a file with another
digest, so parameters are never used with the segments of another run. The section also tells the two
kinds of run apart:

| `[autozygosity]` in the parameters file | written by `estimate-parameters` | what `call-from-psps` does at ploidy 2 |
|---|---|---|
| `segments_file`, and no row | having looked for duplicated segments, and fitted each sample without its own | needs the segments file. `--no-inbreeding-segments` leaves only the inbreeding along the genome out |
| `segments_file`, and a row a sample | not having looked for them: fewer than five samples, or `--no-duplicated-segments` | needs the segments file, unless `--no-inbreeding-segments` is given: it holds nothing else |
| no `segments_file`, or no section | no: by a pvc older than 2027, or in the log of a run with `--defaults` | refuses, and says to run `estimate-parameters` again. With `--no-inbreeding-segments` it calls without segments |

At another ploidy a file of the first kind is refused, and the others are used without segments.

**The segments found before the fits are written before them.** The fits of a large cohort take hours.
If they fail or are stopped, the next run is given the file left, with `--segments`, and does not look
again:

```text
pvc estimate-parameters --reference g.fa --psp psps/ --output cohort.parameters.toml \
    --segments cohort.parameters.toml.segments.tsv --force
```

`--segments` takes the file of `pvc dev detect-segments` too, and copies it beside the parameters file.

**An existing segments file is not replaced without `--force`**, as the parameters file is not, and the
run is refused before anything is read. The file named by `--segments` is the one exception.

**A parameters file edited by hand is used with its segments.** The edit does not change the digest it
names. Where the inbreeding was estimated after the fits, it was estimated under the values from before
the edit.

`call-from-psps` refuses a segments file that is not there or is not the one its parameters name. Both
commands refuse one for these reasons:

- **The psps are not the ones it was made from.** Each sample is judged beside the others, so its
  segments can change when a sample is added, removed or written again.
- **It is cut short or altered**: a sample has fewer or more lines than its `sample` line says,
  its duplicated segments do not add up to the bases that line gives, its segments are out of order
  or overlap, a contig is not in the reference, or a position is past the contig's end. So is a value
  the detection never writes: a probability or a share outside 0 to 1, an inbreeding coefficient
  outside 0 to below 1, a negative number of copies, `NaN`, `inbreeding` lines for a sample whose
  outcome is not `segments`, or a contig whose first `inbreeding` line does not begin at position 1.
- **It has a sample the psps do not.** The digest already refuses a file made from more or fewer
  psps, so a subset of a cohort is never called with the whole cohort's file: run
  `estimate-parameters` on the subset. A file with this run's digest and one more sample was altered.
- **It is of format 1**, from before 2027. Run `estimate-parameters` again.

`estimate-parameters --segments` also refuses a file whose third line says `not_looked_for`.
`call-from-alignments` refuses parameters fitted without duplicated segments, because it cannot leave a
sample out of them. Write the psps with `generate-psps` and call them with `call-from-psps`, or fit the
parameters again with `--no-duplicated-segments`.

## 6. Limits

**Genomes in short contigs.** Each contig is judged from its start, and a short one holds too little
to tell inbred genome from the rest. Measured on 12 wholly inbred made-up samples of 0.8 Mb cut in
contigs, five of them with a duplication of 30 kb (`reviews/segments_detection_2026-12-31.md`):

| contigs of | coefficient, 30 reads | windows decided | duplicated windows found | coefficient, 3 reads | windows decided | duplicated windows found |
|---:|---:|---:|---:|---:|---:|---:|
| 100 kb | 0.99 | 1.00 | 300 | 0.99 | 1.00 | 300 |
| 20 kb | 0.99 | 1.00 | 300 | 0.95–0.97 | 0.90 | 295 |
| 10 kb | 0.96–0.97 | 0.99 | 300 | 0.87–0.89 | 0.60 | 290 |
| 4 kb | 0.82–0.84 | 0.32 | 300 | 0.70–0.72 | 0.09 | 282 |
| 1 kb | 0.59–0.60 | 0.01 | 293 | 0.53–0.56 | 0.01 | 76 |

The true coefficient is close to 1, and the duplicated windows are 300. Where fewer than 75 of every
100 windows are decided the outcome is `untrustworthy` (§4), so the wrong coefficients are not used:
**inbreeding along the genome needs contigs of about 10 kb at 30 reads and 20 kb at 3 reads**.
Duplications are still found in shorter ones, but for contigs of 1 kb at 3 reads. There is no
minimum length of contig, and none falsely duplicated was seen.
