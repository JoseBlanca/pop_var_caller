# Finding duplicated and inbred segments before calling: exploration plan

*Status: exploration, 2026-12-26. Branch `dup-inbred-segments`, split from `principled` 28032e73.
Nothing here is built into `pvc` yet. The owner agreed the structure on 2026-12-26; the numbers
that decide whether it is adopted do not exist yet (§5).*

## 1. The problem

**A hidden duplication is a segment that some accessions carry in two or more copies and the
reference has once.** The reads of all the copies pile up on the one, and the differences between
the copies look like heterozygotes. Two steps of `pvc` meet these false heterozygotes in the wrong
order:

- `estimate-parameters` looks for the **inbred segments** of each sample, and a run of false
  heterozygotes breaks an inbred segment in two.
- The **hidden-duplication filter** removes such sites, but only after calling has ended.

Measured on 63 tomato accessions, chromosome 1, 0 to 30 Mb, all reads. `pvc` rejects a sample's
inbred segments when inbred and non-inbred genome alternate more than 5 times a megabase:

| sites given to the detection of inbred segments | accessions accepted |
|---|---:|
| `pvc`'s own run, before the filter | 20 of 63 |
| the same model, on the sites left in the final calls | 63 of 63 |

The final calls lack sites for other reasons too, such as low QUAL. A run that marks the filtered
sites instead of dropping them will separate the two effects.

**The filter also misses duplications where accessions with one copy carry the alternative allele.**
At SL4.0ch01:5,959,000–6,163,723, 21 accessions look heterozygous; in the 19 checked, depth is
about 1.8 times that of the 900 kb before, and reads split evenly between the alleles. The filter's
model says that an accession without the duplication shows the reference. Here, at 207 of the 223
sites where 15 or more accessions are heterozygous, 3 or more are homozygous for the alternative.
The model cannot explain them, so it keeps the sites as real variants.

## 2. The structure

**Once per sample, when its psp file is made.** `generate-psps` reads everything and writes a small
summary into the psp file's trailer, the section that already holds the census:

- the sample's normal depth at each GC content, that is, the depth one copy gives;
- its depth along the genome, in short windows;
- the reads of each allele at every position where the sample differs from the reference.

**Once per cohort, before the other fits.** The summaries are read, not the records, and all the
samples are used together:

1. **Duplicated segments**: which stretches of the genome, and which samples carry each. This needs
   depth, allele counts and a rough first inbreeding coefficient per sample; it does not need the
   fitted error model.
2. **The fits of `estimate-parameters`**, without the duplicated segments. Collapsed duplications
   have misled one of these fits already
   ([report](../../reports/misplaced_reads_and_heterozygotes_2026-12-25.md)).
3. **Inbred segments**, with the fitted error model, each sample's duplicated segments left out.
4. **Duplicated segments again**, now that the inbred ones are known: a heterozygote inside an
   inbred segment is evidence of a duplication.

**Calling** then writes `./.` for a sample inside a segment it carries duplicated, and keeps the
site for the other samples (owner, 2026-12-26).

**A sample's segments may change from one cohort to another**, as its genotypes already do. The
owner accepts this: the reason for the summary is time, not a fixed answer per sample.

## 3. The duplication model, corrected

Today's model compares two explanations of a site:

- **a real variant**: every sample has one copy, and its genotype is `0/0`, `0/1` or `1/1`;
- **a duplication**: samples that carry it have more depth and a fixed share of alternative reads;
  the others have one copy **and show the reference**.

**The change: under a duplication, the samples with one copy have a genotype like any other sample**,
`0/0`, `0/1` or `1/1`, in the proportions that the allele's frequency and the sample's inbreeding
give. The frequency is integrated over, as in the first explanation. Nothing is tuned.

**The risk** is that the second explanation becomes flexible enough to take real variants, since it
includes the first when few samples carry the duplication. Integrating over its unknowns charges
for that flexibility; whether it charges enough is measured in §4, on human truth sets.

This change can be tried in today's filter, before and apart from the new structure.

## 4. The steps

Each step ends with a report to the owner before the next begins.

1. **The corrected model in today's filter.** Does it find the 205 kb block? How many real variants
   does it lose on HG002 and HG06807, and how many false ones does it remove?
2. **The summary, outside `pvc`.** An example program reads a psp file and writes the summary to a
   file of its own. Measured: its size beside the psp file's, and the time to make it.
3. **One by one against together.** Duplicated segments of the 63 tomato accessions, from each
   summary alone and from all of them, at full depth and at 3 reads a position.
4. **Inbred segments without the duplicated ones.** How many accessions are accepted, and whether
   real heterozygous blocks survive, such as that of SRS3394568 at 646,261–1,233,793.
5. **The decision**, with the owner: build it into `pvc`, build a part, or stop.

## 5. How a result is judged

- **HG002 and HG06807**, against their truth sets: false and missed calls, beside `principled` as it
  is and DeepVariant.
- **Simulated genomes with hidden duplications**, the ones the filter was measured on: the only data
  where the true segments and their carriers are known.
- **Tomato has no truth set.** It shows whether the 205 kb block is found and whether inbred
  segments are accepted. An accepted sample is not proof that its segments are right.

## 6. Open questions

- **One sample alone** has only its own depth and allele counts, and `pvc` uses no inbred segments
  below five samples. The duplicated segments must do no harm there: finding none is acceptable,
  removing real variants is not.
- **Thousands of samples.** The cohort step reads every summary. Its time and memory must be
  measured before it is built in, and it must not hold every sample's whole genome at once.
- **`call-from-alignments` has no psp files**, so no summaries. Keeping today's filter at the end
  for that command is the proposal; it means two methods to maintain.
- **Indels and repeats.** A segment applies to every record inside it, but indels and repeats
  outside the segments found would lose today's per-record check unless calling keeps one.
- **Depth windows leave gaps** where the psp holds no depth, such as satellites and STR bundles
  (`window_coverage.md` §8).
- **Real copy-number variants**, where the reference itself is right and a sample has gained a copy,
  look the same as a hidden duplication. `./.` is the intended answer for both.
