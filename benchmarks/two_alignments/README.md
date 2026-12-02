# One haplotype aligned two ways: the case catalogue

Near a repeat, an aligner can write the same read sequence in more than one way: a deletion
here and an insertion there, or a mismatch and a shorter insertion. Which it picks depends on
where the read starts and stops. Reads of one haplotype then reach pvc with different CIGARs, and
pvc, which builds its candidate alleles from them, can see two alleles where there is one. This
directory holds cases of that problem, each with its correct answer, and a scorer that runs a pvc
binary on all of them. The design, how the cases were found and today's baseline are in
`doc/devel/reports/reviews/two_alignments_case_catalogue_2026-12-01.md`.

## Running it

```
benchmarks/two_alignments/run_catalogue.sh <pvc binary>                 # every case
benchmarks/two_alignments/run_catalogue.sh <pvc binary> --only constructed,constructed_bwa,issue1

# sources: constructed, constructed_bwa, constructed_stutter, stutter, hg002, prev, tomato, issue1
```

It prints one line per case that is not right and totals per category and mode, and writes
`summary.txt`, `coverage_table.tsv` and every VCF under `tmp/two_alignments/results/<time>/`. About
four minutes on the laptop at 4 threads once the inputs exist. The first run builds the inputs it
lacks into `tmp/two_alignments/` (git-ignored): the constructed cases in seconds, the stuttering
cohort in about 15 minutes (it needs the simulator: `cargo build --release --example
ng_str_stutter_benchmark`). HG002's BAMs and the tomato CRAMs are read from the main checkout's
`benchmarks/`; the issue-1 reporter's BAMs from `<main checkout>/tmp/issue1/download/` (only
their BAMs and FASTA are read; nothing of theirs is executed).

## What a verdict means

For each case and sample, the called genotypes over the case's window are turned back into the
sample's two haplotype sequences and compared with the expected two (`score.py`):

| verdict | meaning |
|---|---|
| right | both haplotypes as expected |
| split | the expected haplotypes are one reading of unphased records that allow another: one haplotype written as pieces in several records |
| wrong | a haplotype is not the expected one |
| nocall | the sample has only `./.` in the window |
| ambiguous | the expected answer itself is ambiguous (stutter and a second haplotype fit the reads alike, or a truth the earlier reviews found wrong); never right or wrong |

*Invented* counts called haplotypes no sample carries; *missed*, true ones no sample is called with.

## Files

| file | what it is |
|---|---|
| `shapes.py` | the constructed shapes: alleles, genotype patterns, why each exists |
| `make_constructed.py` | builds one configuration: reference, wgsim reads, minimap2 alignments, expected haplotypes |
| `stutter_rates_pcr.tsv` | the stuttering benchmark's `pcr` stutter rates, for the constructed cases with stutter (`--stutter pcr`) |
| `make_stutter_cohort.sh` | the stuttering benchmark's 50-sample, 15× cohort |
| `catalogue/*_sites.tsv` | the real sites chosen, with why |
| `catalogue/*_cases.tsv`, `*_expected.tsv` | windows and expected haplotypes (`build_real_cases.py` writes them) |
| `lib/readbases.py`, `find_sites.py` | the read-bases check: which reads of one haplotype were written another way |
| `lib/stutter.py`, `validate_stutter.py` | the stutter-aware reading of a sample's reads (haplotype, stutter or ambiguous), and its check against a truth |
| `classify_hg002.py`, `classify_stutter.py`, `select_sites.py` | which flagged sites carry a true haplotype, and the subset drawn |
| `score.py`, `summarise.py`, `coverage_table.py`, `run_catalogue.sh` | the scorer |
