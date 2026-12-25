# Review by running, second part: genetic groups, the optional paths, size and ploidy — 2026-12-25

*Branch `principled` at 577af825, built on rick (podman, the dev image) and run there. Fixes and
this report are on branch `review-behaviour2`. It continues
[`behaviour_across_input_range_2026-12-25.md`](behaviour_across_input_range_2026-12-25.md), whose
"Not covered" list is its scope, with that review's method and its checking script
(`scripts/vcf_wellformed_check.py`). Every figure below was measured in this review unless it
says otherwise, and each says on which data.*

The laptop was rebooted during the review; the runs on rick were not interrupted.

## Summary

**One defect that destroys data, found and fixed.** `pvc resume-calling --scratch-dir <dir>`
removed `<dir>` and everything in it whenever it stopped on "cannot be resumed", unless
`--keep-tmp-on-error` was given. Pointed by mistake at a directory that is not a scratch
directory, it removed that directory: in this review, a results directory holding a parameters
file, eight VCFs and their logs (section 3.1).

**Nothing else ended in a panic, a hang, an ill-formed file or a wrong refusal.** The checking
script and `bcftools view` report no fault in any of the 91 VCFs checked, none holds an internal
key (`_PVC_…`), every pair of runs that must give the same bytes did (52 comparisons), and every
refusal provoked on purpose names its cause.

**Findings left for a decision, none of them built:**

| | what | where | size, and on what |
|---|---|---|---|
| A | a genotype is written, from the prior, although its `PL` is 0 for every genotype; whether it is called or `./.` turns on the last bit of a sum | 3.3 | 5,417 of 2,449,188 genotypes (22 in 10,000), 63 tomato accessions at 3 reads a position |
| B | `call-from-psps` at 504 samples keeps its four workers waiting three quarters of the time | 4.2 | wall time 4.4 times that of 252 samples for twice the CPU time; clones of 63 tomato accessions, 500 kb |
| C | an inbreeding coefficient written with a standard error of 0.00002 | 2.6 | 5 of 16, 5 of 63 and 21 of 48 samples in three fits; read by nothing in calling |
| D | `estimate-parameters` on 16 copies of one sample runs 1 h 44 min to the pass limit three times | 2.5 | one cohort made for the purpose; the output is sound |
| E | `resume-calling` still removes the scratch directory when it fails after the resume point loaded | 3.1 | by the help's wording; hours of calling at stake |
| F | a genotype at `GQ` 37 with `DP` 0, from reads over part of a repeat's window | 3.5 | 13 genotypes in 3 records of the same tomato calls |
| G | a membership row written with 16 decimals where four would do; a message that advises a fit `estimate-parameters` refuses | 2.4, 5 | wording |

**Size.** One sample over a whole chromosome and a cohort of up to 1,008 files are in section 4.
Memory grows in proportion to the samples or slower. Time does not, in two places: the number of
passes of the fit, and finding B.

## 1. What was run

All on rick with the release build of 577af825, at 4 threads unless the row says otherwise.
"Checked" means: exit status; no `panicked` in the output; `bcftools view` reads the file with
nothing on standard error; `scripts/vcf_wellformed_check.py` finds no fault; no line of the file
holds `_PVC_`. The psp files were all written by this build.

The data:

- **Tomato**: the first 63 samples of the accuracy suite's catalogue, 2 Mb of chromosome 1
  (SL4.0ch01:2,000,001–4,000,000), brought down to about 3 reads a position by the earlier
  review. Cohorts of the first 5, 16 and 63.
- **A simulated cohort in three genetic groups**
  (`benchmarks/cohort_groups/structured_sim`, the copy under
  `~/pop_var_caller-principled-ma/tmp/structsim/`, read only): 48 samples, 3 Mb, 3 reads a
  position, simulated with F_ST 0.25 between the groups; the same design simulated with F_ST 0.05
  and with F_ST 0 (no groups). Each cohort holds inbred lines, outbred samples, three admixed
  samples and five with planted contamination.
- **HG002** (GIAB) at 30 reads a position: the suite's panel (100 regions, 572 kb) and the whole
  of chr20 (64.4 Mb).

| input | what was run | checked, beyond the above | outcome |
|---|---|---|---|
| simulated cohort in three groups, 48 samples, 3 Mb | `estimate-parameters` three times: twice the same, once at 2 threads with the files in reverse order | the parameters file and the inbreeding-segments file, byte for byte | the same bytes all three times; 3 groups, pairs' F_ST 0.277, 0.285, 0.282 (simulated at 0.25); 1,820 markers |
| the same | `call-from-psps` with the fitted file, at 4 threads and at 1; with `--no-inbreeding-segments`; with the built-in numbers | 1 thread against 4; the membership rows of the file against the rows the calling log writes back | exit 0, no fault, 4,343 records; the same bytes at 1 and 4 threads; the 48 rows are the same text in file and log |
| the same | the fitted file with its groups taken out (`groups = 1`, no rows), `--no-inbreeding-segments` | calls with groups against calls without, field by field | section 2.2 |
| the same | the fitted file with its membership section edited in 23 ways | which are refused; which change the calls; file against log | section 2.3 |
| the three-group design on 1 Mb: F_ST 0, 0.05, 0.25 | fit and call | the number of groups; file against log | 1 group ("no axis of variation stands above the noise"), 2 groups (F_ST 0.112), 3 groups (0.282, 0.277, 0.275); exit 0, no fault |
| F_ST 0.25 on 1 Mb with a sample that has no reads; with two samples at a tenth of a read a position; with one sample at 30 reads a position | fit and call | the rows of those samples | section 2.4; exit 0, no fault |
| 16 tomato accessions | fit; call; `--refine-genotypes` twice, at 1 thread, with the built-in numbers on both routes | twice, 1 thread against 4, direct against psp | the same bytes in all three comparisons; 19,725 records with refinement, 19,728 without |
| the same | a run stopped by `--refine-window-bytes 1000`, then `resume-calling` | the resumed VCF against the run that was not stopped | the stopped run exits 1 and keeps its scratch directory; resumed with a budget that fits it gives the same bytes; resumed with the same small budget it stops again and keeps the directory; the build of 56438546 refuses the directory (another layout) |
| the same | `resume-calling` on a directory that is not there, and on the results directory | | the first is refused; **the second removed the results directory** (section 3.1) |
| 16 tomato accessions | `--sequencing-batches`: eight files that must be refused, a file that is not there | each refusal's message | all refused in 3 s, before the fit, with the line and the cause (unknown sample, a batch of one, no sample, a sample twice in two batches and in one, spaces for tabs, three columns). A file with CRLF line ends is accepted, as the parser intends |
| the same | `--sequencing-batches` with all 16 in one batch, twice; in two batches; three samples listed; a file with comments | twice; the calls | the same bytes twice; exit 0, no fault, 20,168 records each |
| 16 tomato accessions, psp files written over four regions of 400 kb | fit; every region in one run; one run a region; two regions given last first; a line repeated | joined against the one run (segments on, hidden-duplication filter off) | the same records in every comparison |
| the same | `--regions` with part of a region, a span over two, another chromosome, an empty file, a region cut in two touching lines | | each refused before anything is called, naming the line and what the psp files cover |
| 5 tomato accessions | `--call-satellites` and without, both routes with the built-in numbers; fit; fitted call at 4 and 2 threads | direct against psp; 4 threads against 2 | the same bytes in every comparison; 3,307 records with satellites, 3,305 without |
| the same | `--call-satellites` with `--generic-path-only`; psp files with and without `--call-satellites` in one cohort | | the first refused by both commands; the second refused naming two samples and "the setting for repeat ground" |
| HG002, 572 kb | both routes with and without `--call-satellites`; fit; `--refine-genotypes`; `--start-from` its own file; `--sequencing-batches` naming it alone | direct against psp; refinement against none; the two parameters files | the same bytes on both routes; with `--refine-genotypes` only the header differs (`ran=no,why="one sample: no other sample to copy from"`); `--start-from` gives the same file; the batch of one is refused |
| HG002, chr20 whole | both routes with the built-in numbers; fit; fitted call twice | direct against psp; twice | the same bytes, 101,743 records; fitted 101,077 records, the same bytes twice. Section 4 for time and memory |
| 16 tomato accessions | `--ploidy` 1, 3, 4, 5, 6, 8, 9 with the built-in numbers; 0, −1, 64, 1000, 2.5, `two` | the number of alleles of every `GT` | section 5 |
| 16 tomato accessions | `estimate-parameters --start-from`: the run's own file, twice, and written over the file it starts from; a file fitted on the first 16 for the first 20, and for the last 16; a file that is no parameters file, one that is not there, one fitted against another reference | twice; the calls against the plain fit's | section 3.2 |
| 5 tomato accessions; HG002 | `--generic-path-only` (no catalogue): both routes with the built-in numbers, fit, fitted call at 4 and 2 threads | direct against psp; 4 threads against 2 | the same bytes in each; 3,317 records (3,305 with the repeat paths), 893 for HG002; no record carries the repeat flag |
| the same | `--generic-path-only` psp files with a catalogue named; mixed with psp files written with the catalogue; called with a parameters file fitted on the other kind | | refused: `--catalog … was given, but the psps were written with --generic-path-only`; `do not agree on the setting for repeat ground`; the third by the inbreeding segments' record of the psp files they were estimated from |
| 16 tomato accessions; HG002 | a parameters file fitted at ploidy 2 with `--ploidy` 1, 3, 4; `--ploidy 4` with `--refine-genotypes`, at 1 thread, on the direct route; ploidy 12, 16, 17 on three samples | 1 thread against 4; direct against psp | section 5 |
| HG002 chr20; the simulated cohort; 16 and 63 tomato accessions; 16 at ploidy 4 | `--explain-loci` at the sites `extremes.py` picks and 150 drawn at random | the file with the option against without; written `GT`, `GQ`, `GP` against the table | section 3.4 |
| 30 simulated samples of one population (`refine_sim`, 5 reads a position, 1 Mb) | fit; call | the number of groups | 1 group (255 markers, no axis above the noise); 29 samples `not_inbred`, one `untrustworthy`; exit 0, no fault, 1,203 records |
| 15 tomato accessions (the smallest cohort that gets groups) | fit; call | | 2 groups, F_ST 0.67; exit 0, no fault, 19,737 records |
| 63 tomato accessions, 500 kb, each under 1, 4, 8 and 16 names: 63 to 1,008 samples | fit; call with the fitted file and with the built-in numbers | | exit 0, no fault; section 4 |

## 2. Genetic groups

`estimate-parameters` splits a cohort of 15 samples or more into *genetic groups* and writes each
sample's *shares* in them (`[population_structure]`: `groups`, the pairs' F_ST, one `membership`
row a sample). Calling builds each sample's genotype prior from them.

### 2.1 What held

- **The fit is the same run twice, at another thread count and with the files in another
  order**: the parameters file and the segments file, byte for byte (48 simulated samples in
  three groups: 4 threads twice; 2 threads with the `--psp` arguments reversed).
- **Every written membership row sums to one**: none of the 1,069 rows in the 26 parameters
  files with groups (cohorts of 15 to 252 samples) lies more than 1e-12 from one (the worst,
  2.2e-16), nor any of the 504 rows of the 504-sample file. No share is negative.
- **The calling log writes back the rows the file holds**, the same text, in every one of them.
- **Calling with groups is the same at 1 and 4 threads** (4,343 records).
- **A cohort simulated without groups gets one**: `groups = 1`,
  `reason = "no axis of variation stands above the noise"`, leading eigenvalue 0.655 of the edge
  an axis must clear. At F_ST 0.05 the fit keeps two groups of the three simulated (F_ST 0.112
  between them); at 0.25, three.

### 2.2 Calls with groups against calls without

The simulated cohort in three groups (48 samples, 3 Mb, 3 reads a position), `call-from-psps
--no-inbreeding-segments` with the fitted file and with the same file edited to `groups = 1`:

```
python3 groups_off.py fit.toml fit.nogroups.toml
pvc call-from-psps … --parameters fit.toml --no-inbreeding-segments --output psp.noseg.vcf.gz
pvc call-from-psps … --parameters fit.nogroups.toml --no-inbreeding-segments --output nogroups.noseg.vcf.gz
```

- 4,343 records with groups, 4,361 without: every record of the first is in the second with the
  same REF and ALT; the 18 more are at QUAL 2.9 to 4.2.
- **`PL` and `DP` differ in no genotype** of the 208,464 compared: the reads' likelihoods do not
  depend on the groups.
- `GT` differs in 3,425 genotypes (16 in 1,000), `GQ` in 169,226, `GP` in 141,410; QUAL in 931
  records (by −8.3 to +4.1), with `AF`, `AC` and `ABPEN`.
- `AD` differs in one genotype and `REPCN` in six. The six follow their `GT`. The one `AD`
  (SL4.0ch01_8M:176679 `TGG>T`, sample admAB1, one read: `0/0 … 1,0` with groups, `0/1 … 0,0`
  without) is by specification: `--explain-loci` shows the record is two records of a repeat's
  edge merged into one, where `GQ` is the lower of the two and a read may be counted in `DP` and
  in no allele's `AD` (`str_edge_deletion_alleles.md` §6.3–6.4).

With the segments on, the edited file is refused, which is right: the segments file records a
digest of the parameters file it was estimated under (`were estimated under other numbers than
this run's parameters file holds (digest 7be6cf9f9bef34f6 in the segments file,
cae99fb8fe586fc0 for the parameters file)`), and the message names `--no-inbreeding-segments`.

### 2.3 The membership section edited by hand

The fitted file of the three-group cohort, one edit at a time, called with
`--no-inbreeding-segments` and compared with the unedited file's calls.

| edit | outcome |
|---|---|
| none | the same bytes; file and log hold the same rows |
| one share raised by 3e-13 (the row sums to one within 1e-12) | accepted and **held as written**: the log writes `0.15340000000030002, 0.7727, 0.0739`, the file's text; the same bytes as the unedited file's calls |
| one row summing to 0.9996 | accepted and divided by its sum: the log writes `0.15346138455382155, 0.772609043617447, 0.07392957182873149`; the calls differ |
| one row summing to 0.99, to 1.01 | refused: `membership sums to 0.99, and a sample's shares sum to 1` |
| a share of 1.2 beside −0.2; a share `nan` | refused: `holds 1.2, and a share is a fraction in [0, 1]`; `holds NaN …` |
| a row one share short, one long | refused: `holds 2 shares, and the cohort has 3 groups` |
| a row removed, given twice, added for a sample the run does not have | refused, each naming the sample or the count |
| the rows in another order | accepted; the same bytes |
| `groups = 1` with the rows left, `groups = 0`, `groups = 4` | refused |
| the pairs' F_ST one value short, absent, 1.5 | refused: `holds 2 values, and 3 groups have 3 pairs` |
| the pairs' F_ST all 0 | accepted (0 is in [0, 1]); the calls differ |
| every sample whole in the first of three groups | accepted; the calls differ |

So the rule that a row within 1e-12 of one is held as written holds from the file to the calls
and to the log.

### 2.4 Samples the group fit can say little about

The F_ST 0.25 design on 1 Mb, 48 samples at 3 reads a position:

- **A sample with no reads** added (49 samples): the fit, the calls and the checks all pass. Its
  row is the cohort's proportions, `[0.3333…, 0.2083…, 0.4583…]`, and its inbreeding coefficient
  is written `0.5286` with standard error 0.48, `warrant = "fitted_here"`,
  `covered_positions = 0`. The 48 others' groups and F_ST are the same as without it.
- **Two samples at a tenth of a read a position** (an outbred one of group 3, an inbred line of
  group 1, in place of their files at 3): they are placed in their own groups with less
  certainty (`[0.016, 0.056, 0.928]` against `[0.0001, 0.0172, 0.9827]`; `[0.797, 0.038, 0.166]`
  against `[1, 0, 0]`), with coefficients 0.07 ± 0.23 and 0.60 ± 0.47 (0.0006 and 0.99 at 3
  reads a position).
- **One sample at 30 reads a position among 47 at 3**: still three groups, F_ST 0.281, 0.277,
  0.273; its own row `[0.0006, 0.9994, 0]` against `[0.0006, 0.9992, 0.0002]`.

**A row is not always written to four decimals.** Shares are rounded to four decimals, and a row
whose rounded shares then sum to 0.9999 or 1.0001 is divided by that sum, which writes
`[0.0106010601060106, 0.9876987698769876, 0.0017001700170017]` (sample outC04, the F_ST 0.25
cohort on 1 Mb). The row sums to one and reads back to the same bits, so nothing is wrong with
it; it is harder to read than `[0.0106, 0.9877, 0.0017]`. Recommended, not built: give the
rounding's remainder to the largest share instead of dividing.

### 2.5 The 63 tomato accessions

About 3 reads a position, 2 Mb. Two groups, F_ST 0.638 between them, from 4,280 markers; 47 of
the 63 samples are whole in one group.

- **Calls with groups against calls without** (`--no-inbreeding-segments` both): 38,876 records
  against 39,094, 38,699 of them the same REF and ALT. In those, `GT` differs in 2,926 of
  2,438,037 genotypes (12 in 10,000). The records that are in one file only are repeats whose
  set of written alleles differs (SL4.0ch01:2009189 `AA` > `AAAAA,AAAA,AAA,A` with groups,
  `AAAAAA,AAAA,AAA,A` without: an allele no genotype names is not written). `PL` differs in 70
  genotypes of four records and `AD` in 6, two of the four records being SNPs without the repeat
  flag (SL4.0ch01:2034177 `C>T`, sample SRS3394584: `0/0:24:4:2,0:0,17,52` with groups,
  `0/0:22:4:1,0:0,8,43` without). `--explain-loci` there shows why, and it is by design: the
  SNP record is cut from a repeat's window (SL4.0ch01:2034175–2034195, 11 alleles seen, 4 kept),
  whose next record is `T>TT,TTT` with groups and `T>TT` without; an allele no genotype names is
  not written, and the `AD` and `PL` of the records cut from the window follow the alleles
  written.
- **The same reads under sample names that sort the other way round** (`R62_SRS3394549` …
  `R00_SRS3394638`, the header's `SM` changed and nothing else):
  - with the built-in numbers, **every field of every record is the same** (39,797 records,
    2,507,211 genotypes);
  - the group fit is the same: two groups numbered the same way, F_ST 0.638, and no row of the
    63 differs;
  - the other fitted numbers differ from the ninth significant digit on
    (`carrier_shape_a = 0.2725121145785842` against `0.27251211381865365`), as sums taken in
    another order do, and with them 3 genotypes of 2,449,188 change between a call and no call,
    21 `GQ` and 40 `GP` values, and QUAL in 2 records by 0.1 and 0.8. The three are genotypes
    whose reads do not tell the genotypes apart (section 3.3): SL4.0ch01:2058390 `T>TG`, SRS3394550,
    `1/1:9:1:0,0:0,0,0:0.114,0.003,0.883` under one set of names and
    `./.:.:1:0,0:0,0,0:0.114,0.003,0.883` under the other.

  `run_streaming.md` §12 promises the same output for the `--psp` arguments in any order, which
  holds byte for byte (2.1). It does not promise it for other sample names, and this is the size
  of what the names change.
- **Every sample twice** (the first 16 accessions and the same reads under a second sample and
  read-group name, 32 samples): two groups, each sample and its copy in the same group; of
  311,152 pairs of genotypes none differs in `GT`, 2,642 differ in `PL`, 16 in `GQ`, 12 in `GP`.
  The `PL` differences are the earlier review's: the base-quality table is measured on reads
  chosen by a hash of the read-group name.
- **One sample 16 times** (the reads of SRS3394549 under 16 sample names): the fit does not
  converge and says so. It ran 1 h 44 min at 4 threads (16 different accessions take 8 min):
  each of the three starting points went to the limit of 200 passes with one parameter of 120,
  "the fixed non-reference share", still 0.27 standard errors from the peak, all three at the
  same log-likelihood (−1.435684e6). The file is written, records
  `ended = "at_the_pass_limit"` for the three, and holds one group (`0 markers, and the fit
  needs 100`) and 16 samples `not_inbred`; the calls made with it pass every check (1,269
  records). Nothing is wrong in the output. What it costs is time: two starting points repeat
  for 70 minutes what the first had shown, because the rule that stops a starting point early
  ("heading where start 1 converged") needs a start that converged. Recommended, not built: a
  starting point that reaches the pass limit at the log-likelihood of an earlier one, to the
  digits printed, is a repeat and the later ones can be skipped.

### 2.6 An inbreeding coefficient written with a standard error of 0.00002 — an observation

**What is written.** With two groups or more, each sample's coefficient in `[inbreeding]` comes
from the group fit (`inbreeding_against_groups = true`). In the file fitted on 16 tomato
accessions (2 Mb, about 3 reads a position):

```
{ sample = "SRS3394552", inbreeding_coefficient = { value = 0.7400000254693296, standard_error = 1.629573573522702e-5, warrant = "fitted_here", observations = { covered_positions = 2963 } } },
{ sample = "SRS3394553", inbreeding_coefficient = { value = 0.9883157450726737, standard_error = 0.006905938967242737, … covered_positions = 2948 } } },
```

A coefficient known to five decimals from 2,963 positions at three reads each is not believable,
and the value sits within 3e-8 of a round number. Five of the 16 samples are written like this
(0.74 twice, 0.96, 0.99 twice); in the fit of the 63 accessions, three at `0.79999…` and
`0.80000…` with errors of 0.00003 to 0.0003; in the simulated three-group cohort, 21 of 48.

**Why** (read in `src/genetic_groups/inbreeding.rs`, not measured). The coefficient is scored
only at 0, 0.01, … 0.99. A prior over those 100 values is fitted from the cohort, with no shape
imposed, and such a prior ends as a few spikes. The written value is the mean of the sample's
posterior over the 100 values and the written error is that posterior's spread, the prior taken
as known. When one spike holds nearly all of a sample's posterior, the mean is that grid value
and the spread is near zero: a share of 2.5e-6 on the next value gives exactly the
`0.74000003 ± 0.000016` above. So the error leaves out both the 0.01 step and the uncertainty of
the prior itself.

**What it means.** The value is a legitimate estimate (the grid value the cohort's prior and the
sample's reads agree on). The standard error is not one: it says how concentrated the posterior
is on a grid, and reads as a precision 200 times better than the step. A search of `src/calling`, `src/run` and `src/cli` finds the error carried into the run's
parameters and read by nothing, so no call depends on it; it misleads whoever reads the file.
**Recommended, not built**: write an error no smaller than the step allows (0.01/√12 ≈ 0.003),
or say in the file's comment that the error is the spread over a grid of 0.01 under a fitted
prior. Which of the two is the owner's choice of what the column means.

## 3. The optional paths

### 3.1 `resume-calling` removed a directory that held no resume point — fixed

**What happened.** The command, with `--scratch-dir` naming the results directory of the 16
tomato accessions and not a scratch directory:

```
pvc resume-calling --scratch-dir runs/t16 --output runs/t16/resumed3.vcf.gz --threads 1 --force
```

It stopped with exit status 1, and `runs/t16` was gone: the fitted parameters file, its segments
file, eight VCFs, their logs, the kept scratch directory of the stopped run. Reproduced on a
directory made for it:

```
$ ls -R inputs/victim
inputs/victim:  notes.txt  sub
inputs/victim/sub:  more.txt
$ pvc resume-calling --scratch-dir inputs/victim --output inputs/t/out.vcf.gz --threads 1 --force
error: the run cannot be resumed from `inputs/victim`: the resume point's
`inputs/victim/resume.json` could not be read: was the run stopped before calling ended?: No
such file or directory (os error 2)
$ ls -R inputs/victim
ls: cannot access 'inputs/victim': No such file or directory
```

**Why.** A calling run owns its scratch directory and removes it when it ends, by success or by
error, unless `--keep-tmp-on-error` (`RunScratch`, `src/cli/calling_run.rs`). `resume-calling`
took the directory it was given as its own in the same way, *before* reading the resume point
from it. So every way out before the resume point had loaded removed the directory: one that is
no scratch directory at all, and also a real resume point written by another build of pvc
(refused for its layout number), which that build could still have finished. The existing test
of the refusal passed `--keep-tmp-on-error`, the one setting under which nothing is removed.

**Fix.** The directory becomes the run's to remove only once the resume point has been read from
it. A directory that is refused is left as it was. Test
`a_directory_with_no_resume_point_is_not_removed` (`src/cli/resume_calling/tests.rs`): before
the fix `3 passed; 1 failed`, after it `4 passed; 0 failed` (the module's tests). No call and no
written figure changes. Seen on real directories with the release build of the fix: a directory
with two files and no resume point is refused and left; a scratch directory kept by the earlier
review's build (layout 3, this build reads 4) is refused and left, 14,644 kB before and after;
and a run stopped and resumed by the fixed build writes the same bytes as the run that was not
stopped.

**Left, a design question.** A resume that fails *after* the resume point loaded (the output
cannot be written half way, the filter stops on anything but a window over its budget) still
removes the directory unless `--keep-tmp-on-error`. That is what the help says. But the
directory exists only because an earlier run kept it on purpose, and it holds hours of calling:
for the stop on a window over its budget the code says so itself and keeps it. Options: (1)
`resume-calling` never removes the directory on a failure, only on success (recommended; the
flag then has no effect on this command and can stay as accepted and ignored); (2) leave it.

### 3.2 What held

- **Refinement** (`--refine-genotypes`) on 16 accessions: the same bytes twice, at 1 thread and
  at 4, and on the two routes with the built-in numbers. On one sample it does not run and the
  header says why.
- **A stopped run finished by `resume-calling`** is the run that was not stopped, byte for byte.
- **`--sequencing-batches`**: the fit is the same bytes twice; every malformed file is refused
  before the fit with its line.
- **`--regions` on the psp route** with the inbreeding segments on: one run over four regions
  and four runs over one give the same records; a line that is not exactly one region the psp
  files were written over is refused with what to write instead.
- **`--call-satellites`**: the two routes agree; a cohort mixing psp files written with and
  without it is refused.
- **`--generic-path-only`**: the two routes agree, on five accessions and on one sample; the
  fitted call is the same at 4 and 2 threads; every mix with the catalogue's kind of psp file or
  parameters file is refused with the cause.
- **`estimate-parameters --start-from`** on 16 accessions: the same file twice, and the same
  whether or not the output is the file it starts from. Started from its own result it takes
  110 s where the plain fit takes 474 s, and does not land on the same bits: the fitted numbers
  agree to about seven digits, and the calls made with the two files differ in 1 `GT` of 315,648
  (SL4.0ch01:2656365, a four-allele repeat, `2/2` against `0/0` at `GQ` 3 both, posteriors 0.457
  and 0.455), 157 `GQ`, 671 `PL` by one unit, and QUAL in 542 records by −1.4 to +2.0. A file
  that is not a parameters file, a file that is not there and a file fitted against another
  reference are each refused in 3 s with the cause. Started from a file fitted on other samples
  (the first 16, for the last 16) it runs to the end, in 1,427 s.

### 3.3 A genotype is written although its reads do not tell the genotypes apart — a design question

**What is written.** In the calls of the 63 tomato accessions (2 Mb, about 3 reads a position,
fitted file), 5,417 of 2,449,188 genotypes (22 in 10,000) carry a called `GT` beside a `PL` that
is zero for every genotype and an `AD` that is zero for every allele; 1,473 of them name a
non-reference allele. Counted with `tmp/rick/flat_called.py`. One of them:

```
SL4.0ch01:2005851 G>A  SRS3394586  GT:GQ:DP:AD:PL:GP  0/0:12:1:0,0:0,0,0:0.942,0.001,0.057
```

One read, which supports neither allele; the three genotypes equally likely to the nearest
Phred; and `0/0` at `GQ` 12, which is the prior's answer. In the same file 9,469 genotypes that
have reads and the same all-zero `PL` are written `./.`. With the built-in numbers the counts are
5,570 called and 9,900 not; in the simulated three-group cohort (48 samples, 3 Mb), 35 and 169.

**Why.** `vcf_output.md` §7.1 writes `./.` for a sample "whose reads are wholly uninformative",
and the code tests that as *the likelihoods of all genotypes are the same number, bit for bit*
(`reads_said_nothing`, `src/calling/quality/mod.rs`; its comment argues for exact equality and
against a tolerance). A sample with no read meets that test always. A sample with a read that
supports no candidate allele meets it only when the arithmetic happens to round the same way for
every genotype. `--explain-loci` writes the unrounded likelihoods; over 150 sites of the tomato
calls drawn at random (9,450 genotypes, `tmp/rick/flat_spread.py`):

| the largest difference between two genotypes' log-likelihoods | genotypes | written |
|---|---:|---|
| 0 exactly | 1,009 | `./.` |
| above 0, under 1e-6 | 1 | called |
| 1e-6 to half a Phred (0.115) | 13 | called |
| more | 8,427 | called |

Real genotypes of the second and third rows: SL4.0ch01:2742863, SRS3394572, the four first
genotypes' log-likelihoods all `-3.095108226528964` to sixteen digits and a difference of 4.6e-10
further down the row, written `3/3` at `GQ` 2.2; in the simulated cohort SL4.0ch01_8M:2532375,
inbA02, `-0.16375057891749195`, `-0.16375057891758127`, `-0.16375057891767064` (a difference of
1.8e-13), written `1/1` at `GQ` 4.2.

**What it costs.** The written call is the prior's, at a low `GQ`, so a reader who filters on
`GQ` loses nothing. But the rule that separates the two outcomes is rounding, and it shows:
this is where the same reads under other sample names changed three genotypes between a call
and `./.` (section 2.5; the last digits of the fitted numbers moved, and with them which rows
round to equal).

**Options.** (1) Leave it: §14 Q4 of `vcf_output.md` already leans against a quality floor, and
these calls have low `GQ`. (2) Make the test "no two genotypes' likelihoods differ by more than
the file can show", that is, every `PL` of the sample written as 0: then `GT` is `./.` exactly
when the written `PL` says nothing, a reader can check the rule from the file alone, and no
threshold is chosen that the format did not choose already. On the tomato calls it would turn
5,417 genotypes (22 in 10,000) into `./.`. (3) A relative tolerance near the arithmetic's
precision (1e-9): removes the dependence on rounding, keeps the 13-in-9,450 kind called.
**Recommended: (2)**, for the reason that it is the only one of the three whose outcome can be
read off the record. Not built: it changes calls, and the code's own comment decided otherwise.

### 3.4 The written figures against pvc's own table (`--explain-loci`)

For each of five outputs, the sites `tmp/rick/extremes.py` picks (a `GQ` of 99 on three reads or
fewer, a `GQ` of 90 or more on one read, QUAL of 200 or more on four reads or fewer a called
sample) and 150 records drawn at random were called again with `--explain-loci`, and the written
`GT`, `GQ` and `GP` compared with the table (`tmp/rick/explain_check.py`).

- **No output holds a genotype at `GQ` 99 on three reads or fewer, or at 90 on one read.**
- **The option changes no byte of the VCF** in any of the five.
- **`GT` and `GQ` agree with the table in every genotype compared**: 133 and 127 (HG002 chr20,
  fitted and built-in numbers), 6,600 (the simulated cohort), 7,799 (63 accessions), 2,019 and
  1,993 (16 accessions at ploidy 2 and 4).
- Two kinds of difference, both by specification: a genotype the table calls and the file
  writes `./.` has `reads_were_uninformative=true` in the table (`vcf_output.md` §7.1); and a
  `GP` that is not the table's posterior belongs to a record that dropped an allele no genotype
  names, after which `GP` is divided to sum to one (§7.2). At ploidy 4 the second is common, 95
  of 1,993 genotypes: SL4.0ch01:2874923 `C>A`, SRS3394549, table posterior 0.377 for `0/0/0/1`,
  written 0.413, the third candidate `G` holding the 8.7% that was dropped.
- **Genotypes written with `DP` 0 and a `PL` that is not flat** (SL4.0ch01:3365559 `A>G`, 63
  accessions: `0/0:37:0:0,0:0,3,11`) are the subject of section 3.5.

### 3.5 A genotype at `GQ` 37 with `DP` 0 — an observation

In the calls of the 63 accessions, 13 called genotypes in 3 records have `DP` 0, and 8 of them a
`GQ` of 20 or more: SL4.0ch01:3365559 `A>G`, sample SRS3394568, `0/0:37:0:0,0:0,3,11:1,0,0`.
`--explain-loci` shows the three records (3365559, 3365575, 3365576) are cut from one repeat's
window (SL4.0ch01:3365559–3365578, 31 alleles seen), and that the samples concerned have a read
that covers part of the window only (`evidence … TTGGC … witness=partial`). Such a read is
scored, so the `PL` is not flat and the genotype is called, and it is not counted in `DP` or
`AD`, which count reads over the whole window. The figures are right by their definitions; the
record reads as a confident call from no read. `vcf_output.md` does not say that `DP` leaves
these reads out. Recommended: say it there, or count them in `DP` (as the merged repeat-edge
records already let `DP` exceed the sum of `AD`). Not changed here: it alters a written figure
and is the owner's choice of definition.

## 4. Size

### 4.1 One sample, a whole chromosome

HG002 at 30 reads a position, the whole of chr20 (64.4 Mb), 4 threads:

| step | wall time | CPU time | peak memory |
|---|---:|---:|---:|
| `call-from-alignments --defaults` | 537 s | 608 s | 165 MB |
| `generate-psps` | 704 s | 935 s | 324 MB |
| `call-from-psps --defaults` | 29 s | 88 s | 144 MB |
| `estimate-parameters` | 87 s | 232 s | 184 MB |
| `call-from-psps --parameters` | 29 s | 87 s | 145 MB |

The two routes write the same bytes (101,743 records). One sample's inbreeding segments come out
`not_inbred`, with no estimate, as below five samples.

### 4.2 A cohort made larger by cloning

**What the cohort is.** The psp files of the 63 tomato accessions over 500 kb
(SL4.0ch01:2,000,001–2,500,000, about 3 reads a position), each written again from the same
reads under 4, 8 and 16 sample and read-group names: 252, 504 and 1,008 samples. **A cohort of
clones is not a real cohort**: it has the file count, the bytes and the arithmetic of one, but
every genotype appears in whole multiples, the group fit finds the copies (3 groups at 252, 5 at
504, where the 63 accessions give 2; at 504 the shares stop at the limit of 500 rounds and the
file says `converged = false`), and the number of passes the fit needs is that of this odd
cohort. So the table says how time and memory grow with the number of files, not what a real
cohort of that size costs.

All at 4 threads on rick, which was running other jobs (load 17 to 24 on 32 cores); psp files in
the page cache. Time is wall / CPU.

| samples | `estimate-parameters` | its peak memory | `call-from-psps` fitted | its peak | `call-from-psps --defaults` | its peak |
|---:|---:|---:|---:|---:|---:|---:|
| 63 | 858 s / 3,387 s | 143 MB | 11.6 s / 39 s | 182 MB | 8.5 s / 28 s | 169 MB |
| 252 | 6,932 s / 27,493 s | 311 MB | 45 s / 169 s | 296 MB | 32 s / 120 s | 285 MB |
| 504 | 11,927 s / 47,283 s | 581 MB | 325 s / 437 s | 422 MB | 141 s / 259 s | 349 MB |
| 1,008 | not finished: 2 h 41 min, second starting point of three at pass 56 | 1.1 GB so far | not run | | 291 s / 500 s | 644 MB |

A sample, CPU time:

| samples | `estimate-parameters` | fitted call | `--defaults` call |
|---:|---:|---:|---:|
| 63 | 54 s | 0.63 s | 0.44 s |
| 252 | 109 s | 0.67 s | 0.47 s |
| 504 | 94 s | 0.87 s | 0.51 s |
| 1,008 | | | 0.50 s |

**Memory grows in proportion or slower**: about 1 MB a sample in `estimate-parameters`, 0.5 MB a
sample in calling, at this region size.

**`estimate-parameters`: a pass over the data is linear, the number of passes is not.** A plain
pass takes 7.6 s, 25.6 s and 51 s at 63, 252 and 504 samples, and about 84 s at 1,008 (4 min 10 s for three), which is in proportion or better. The
passes: at 63 samples one starting point of three runs to its end, in 28 passes, and the other
two are stopped early as heading to the same place; at 252 and 504 all three run to their own
end, in 47 to 63 passes each. That is what makes 252 samples cost 8.1 times 63 and not 4 times.
Whether a real cohort of 252 also sends its three starting points to three ends this review
cannot say. The inbreeding segments are a small part and linear: first pass 4.2 s, 21 s, 41 s;
their fit 7 s, 33 s, 63 s.

**`call-from-psps`: the CPU time is linear and the wall time is not — a finding.** With the
built-in numbers, from 252 to 504 samples the CPU time doubles (120 s to 259 s) and the wall
time grows 4.4 times (32 s to 141 s). It is not the disk and not the other jobs: run again with
the files cached (`read_bytes` 0 in `/proc/<pid>/io`), 252 samples took 27.6 s and 504 took
142.8 s and 140.2 s. Twenty seconds into the run, `ps -L` shows the four worker threads at 86%
of a core each at 252 samples and at 24% each at 504, the process as a whole at 368% and 174%:
at 504 samples the workers wait three quarters of the time for something one thread does. The
log places it in the calling loop (`calling: done … 22s elapsed` against `2m12s elapsed`). From
504 to 1,008 the wall time doubles again (141 s to 291 s), so the step from 252 to 504 is a
threshold and not a curve. With the fitted file at 504 samples the same: 325 s of wall time for
437 s of CPU time. **Not followed to its cause** (a profile of the main thread at 504 samples
would show it; candidates are whatever hands loci to the workers or takes their records back).
At 8 threads or more the loss would be larger, since one thread sets the pace.

**The open-file limit is checked before any work.** 1,008 psp files under `ulimit -n 1024` are
refused at once by both commands, with the count needed (1,040) and which limit has to be raised.

## 5. Ploidy other than 2

- **`estimate-parameters` refuses any ploidy but 2**, at once: `--ploidy 4: estimate-parameters
  fits diploid samples only; call at another ploidy with --defaults instead`. So no parameters
  file, no genetic groups and no inbreeding segments exist at another ploidy.
- **Calling with the built-in numbers** at ploidy 1, 3, 4, 5, 6, 8 and 9 on 16 tomato
  accessions: exit 0, no fault, 19,621 to 20,279 records, and every `GT` of every record has as
  many alleles as the ploidy.
- **Refused**: 0 (`is not a positive number of genome copies`), 64 (`this caller scores
  genotypes up to 16 copies of the genome`), −1, 1000, 2.5 and `two` (by the argument parser).

- **A parameters file fitted at ploidy 2 with another `--ploidy`** is refused in 2 s, on the 16
  accessions and on HG002: `--ploidy 4 disagrees with …/fit.toml, whose numbers were fitted at
  ploidy 2; drop the flag to call at the file's ploidy, or fit the cohort at 4`. The advice to
  "fit the cohort at 4" cannot be followed, since `estimate-parameters` refuses ploidy 4; the
  message should say `--defaults` as the other one does. Wording only; not changed here.
- **`--refine-genotypes` at ploidy 4** steps aside and says so in the header
  (`##neighbourEvidence=<ran=no,why="ploidy 4; the pass models two copies">`); the records are
  the same as without the option. Ploidy 4 gives the same bytes at 1 and 4 threads and on the
  two routes (20,238 records).
- **Ploidy 12 and 16** on three accessions: exit 0, no fault (2,722 and 2,690 records). Peak
  memory is 109 MB at 12 and 505 MB at 16, on three samples and 2 Mb: it grows with the number
  of genotypes a site has, not with the data. **Ploidy 17** is refused at once (`this caller
  scores genotypes up to 16 copies of the genome`).
- **One sample** (HG002, 572 kb) at ploidy 1, 3 and 4 with the built-in numbers: exit 0, no
  fault (551, 896, 896 records).

## 6. Not covered, and limits

**Not covered:**

- **A real cohort of several hundred samples or more.** The clones say how the commands grow
  with the number of files; the number of passes, the groups and the calls of such a cohort are
  not those of a real one.
- **`estimate-parameters` at 1,008 samples to its end**: it was still running, 2 h 41 min in, when
  this was written; it is stopped by its own limit at 7 h.
- **The fitted call at 1,008 samples**, which needs that file.
- **A whole chromosome on a cohort**, and whole genomes: the cohort runs are on 0.5 to 3 Mb.
- **Depths above 30 reads a position** on these paths, and the optional paths at ploidy other
  than 2 beyond `--refine-genotypes`.
- **Contamination (`--sequencing-batches`) checked for the rightness of its estimates**: only
  that it runs, refuses and repeats. The same for refinement and for the groups: this review
  compares runs with each other, not calls with a truth.
- **`--generic-path-only` psp files called with a parameters file fitted on catalogue psp
  files, with the segments off**: with them on it is refused by the segments' record of the psp
  files; the run with `--no-inbreeding-segments` was not made.
- **`--regions` on the psp route over a whole chromosome's worth of regions**, and CRAM input.
- **The cause of finding B.**

**Limits of the brief exceeded, both briefly:** for about one minute my runs used about 12
threads on rick, when a script meant to pause a `pvc` process paused its wrapper instead
(corrected by pausing the process by its PID); and while psp files were written two or four at a
time, my runs' load went to about 9 for some minutes. `uptime` stayed under 32 throughout (17 to
24, with the other jobs). Nothing was run on kimura, nothing in `/tmp`, no process but mine was
stopped, and no directory was removed with `rm -r`: except by pvc itself, which is section 3.1.

**How this report was closed.** The review's agent stopped at an account limit after its last
measurement. The size table's last row, this section's figures for it and this paragraph were
written by the coordinating session from the run's log; the rest is the agent's. The whole test
suite passed on rick on the tree with the fix (`test_full.log`: 6,030 library tests passed, 0
failed, and every other test program).

## 7. Where things are

- **Branch `review-behaviour2`** (worktree `../pop_var_caller-review-behaviour2`), on top of
  `principled` 577af825, not merged, not pushed.
- **On rick, `~/dv-gap-day/review-behaviour2/`**, 18 GB, all of it removable: `src/` 6.1 GB
  (the clone, with the fix applied, and its builds in `target-container/`), `runs/` 11 GB
  (outputs, logs and psp files: `clones.psps` 3.2 GB, `tom.psps` 2.1 GB, `hg002.chr20` 0.9 GB,
  `tom3x.psps` and `tom3x.rev.psps` 0.8 GB each), `inputs/` 0.4 GB, `bin/` 0.2 GB (`pvc`, the
  build of 577af825; `pvc_fixed`, with the fix), `results.tsv` (one line a command: case, step,
  exit status, wall and CPU seconds, peak memory), the logs and the scripts. The scripts are also in the
  worktree's untracked `tmp/rick/`.
