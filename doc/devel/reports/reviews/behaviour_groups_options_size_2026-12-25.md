# Review by running, second part: genetic groups, the optional paths, size and ploidy — 2026-12-25

*Branch `principled` at 577af825, built on rick (podman, the dev image) and run there. Fixes and
this report are on branch `review-behaviour2`. It continues
[`behaviour_across_input_range_2026-12-25.md`](behaviour_across_input_range_2026-12-25.md), whose
"Not covered" list is its scope, with that review's method and its checking script
(`scripts/vcf_wellformed_check.py`). Every figure below was measured in this review unless it
says otherwise, and each says on which data.*

**State of this report: interim.** Written at 11:30 on 2026-12-25, with the runs of sections
marked *pending* still going on rick. The laptop was rebooted during the review; the runs on rick
were not interrupted.

## Summary so far

**One defect that destroys data, found and fixed.** `pvc resume-calling --scratch-dir <dir>`
removed `<dir>` and everything in it whenever it stopped on "cannot be resumed", unless
`--keep-tmp-on-error` was given. Pointed by mistake at a directory that is not a scratch
directory, it removed that directory: in this review, a results directory holding a parameters
file, eight VCFs and their logs (section 3.1).

**Nothing else ended in a panic, a hang, an ill-formed file or a wrong refusal** in the runs that
have finished: the checking script and `bcftools view` report no fault in any of the 57 VCFs
checked so far, no written VCF holds an internal key (`_PVC_…`), every pair of runs that must
give the same bytes did, and every refusal provoked on purpose names its cause.

What is still running or still to run is in section 6.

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
| 63 tomato accessions, 500 kb, each under 16 names: 63 samples | fit; call | | exit 0, no fault; section 4 |

**Not valid, to be run again** (section 6): the `--start-from` runs and the runs that use a
parameters file fitted at ploidy 2 with another `--ploidy` read the file the removed directory
held; and the `--generic-path-only` runs named a catalogue, which that option refuses
(`the argument '--catalog <CATALOG>' cannot be used with '--generic-path-only'`).

## 2. Genetic groups

`estimate-parameters` splits a cohort of 15 samples or more into *genetic groups* and writes each
sample's *shares* in them (`[population_structure]`: `groups`, the pairs' F_ST, one `membership`
row a sample). Calling builds each sample's genotype prior from them.

### 2.1 What held

- **The fit is the same run twice, at another thread count and with the files in another
  order**: the parameters file and the segments file, byte for byte (48 simulated samples in
  three groups: 4 threads twice; 2 threads with the `--psp` arguments reversed).
- **Every written membership row sums to one**: none of the 368 rows in the eight files with groups written so far (cohorts
  of 16, 48 and 63 samples) lie more than 1e-12 from one (the worst, 2.2e-16). No
  share is negative.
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
  without) is to be looked at with `--explain-loci` (pending).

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
  `0/0:22:4:1,0:0,8,43` without). *Pending*: `--explain-loci` there, to see whether these are
  records cut from a repeat's window, where the written `AD` and `PL` follow the alleles kept.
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
    with no informative read at a cut-off: SL4.0ch01:2058390 `T>TG`, SRS3394550,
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
- **One sample 16 times**: `estimate-parameters` had not finished after 53 minutes at 4 threads
  (16 different accessions take 7), in the second of its three starting points, pass 77 of at
  most 200, with one parameter of 120 ("the fixed non-reference share") moving between 0.27 and
  0.39 standard errors from the peak for 41 cycles. Stopped by hand to let the queue move;
  *pending*: the same run with a limit of three hours.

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
`a_directory_with_no_resume_point_is_not_removed` (`src/cli/resume_calling/tests.rs`). No call
and no written figure changes.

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

## 4. Size

*Pending for the cohort.* One sample, HG002 at 30 reads a position, the whole of chr20 (64.4 Mb),
4 threads:

| step | wall time | CPU time | peak memory |
|---|---:|---:|---:|
| `call-from-alignments --defaults` | 537 s | 608 s | 165 MB |
| `generate-psps` | 704 s | 935 s | 324 MB |
| `call-from-psps --defaults` | 29 s | 88 s | 144 MB |
| `estimate-parameters` | 87 s | 232 s | 184 MB |
| `call-from-psps --parameters` | 29 s | 87 s | 145 MB |

The two routes write the same bytes (101,743 records). One sample's inbreeding segments come out
`not_inbred`, with no estimate, as below five samples.

## 5. Ploidy other than 2

- **`estimate-parameters` refuses any ploidy but 2**, at once: `--ploidy 4: estimate-parameters
  fits diploid samples only; call at another ploidy with --defaults instead`. So no parameters
  file, no genetic groups and no inbreeding segments exist at another ploidy.
- **Calling with the built-in numbers** at ploidy 1, 3, 4, 5, 6, 8 and 9 on 16 tomato
  accessions: exit 0, no fault, 19,621 to 20,279 records, and every `GT` of every record has as
  many alleles as the ploidy.
- **Refused**: 0 (`is not a positive number of genome copies`), 64 (`this caller scores
  genotypes up to 16 copies of the genome`), −1, 1000, 2.5 and `two` (by the argument parser).

*Pending*: a parameters file fitted at ploidy 2 used at another ploidy; ploidy 16 and 17;
`--refine-genotypes` at ploidy 4; one sample.

## 6. Still running or to run, at the time of writing

- Genetic groups on the 63 tomato accessions and the variants of section 2.4's last line.
- The cohort of 252, 504 and 1,008 samples (the 63 tomato accessions under 4, 8 and 16 names).
- `--explain-loci` at sites with extreme figures.
- The runs named "not valid" in section 1.
- The whole test suite on the final tree.

## 7. Where things are

- **Branch `review-behaviour2`** (worktree `../pop_var_caller-review-behaviour2`), on top of
  `principled` 577af825, not merged, not pushed.
- **On rick, `~/dv-gap-day/review-behaviour2/`**: `src/` (the clone and its build), `bin/pvc`,
  `runs/` (outputs, logs, psp files), `inputs/`, `results.tsv` (one line a command: case, step,
  exit status, wall and CPU seconds, peak memory), and the scripts. The scripts are also in the
  worktree's untracked `tmp/rick/`.
