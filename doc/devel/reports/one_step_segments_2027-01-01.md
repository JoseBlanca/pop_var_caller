# The segments and the parameters in one step

*2027-01-01, branch `fit-with-segments`, from `principled` 9dbd38e0. Not merged.*

## 1. What changed for the user

Calling a cohort with its duplicated segments left out took one command more than calling it without,
and its file had to be named twice more:

```text
pvc detect-segments     --reference g.fa --psp psps/ --output segments.tsv
pvc estimate-parameters --reference g.fa --psp psps/ --segments segments.tsv --output cohort.parameters.toml
pvc call-from-psps      --reference g.fa --psp psps/ --segments segments.tsv \
    --parameters cohort.parameters.toml --output calls.vcf.gz
```

Now it is what is done with any cohort:

```text
pvc estimate-parameters --reference g.fa --psp psps/ --output cohort.parameters.toml
pvc call-from-psps      --reference g.fa --psp psps/ --parameters cohort.parameters.toml --output calls.vcf.gz
```

`estimate-parameters` finds each sample's duplicated and inbred segments, writes them to
`cohort.parameters.toml.segments.tsv`, and then fits the parameters with each sample left out of its
duplicated segments. `call-from-psps` takes that file from beside the parameters.

| case | what is done |
|---|---|
| five samples or more | as above |
| fewer than five samples | a duplication cannot be told from uneven depth, so none is looked for. Each sample's inbreeding along its genome is estimated after the fits, and the final filter uses its model for that case. The same records as until now without `--segments`. The log says why |
| `estimate-parameters --no-duplicated-segments` (Advanced) | the same, in a cohort of any size, to compare |
| `estimate-parameters --segments FILE` (Advanced) | uses a file already made: the one that a run left when its fits failed or were stopped, or the file of `pvc dev detect-segments` |
| `estimate-parameters --inbreeding X` | duplicated segments are still looked for, and the coefficient X is used along the whole genome |
| `call-from-psps --no-inbreeding-segments` | as until now: each sample at its genome-wide coefficient. The duplicated segments are still left out |
| `call-from-alignments` | as until now: it refuses parameters fitted without duplicated segments. Its help says that it leaves the duplications in some samples to the final filter |

`detect-segments` is now `pvc dev detect-segments`.

## 2. What to decide or know before merging

1. **A parameters file edited by hand is now called with its segments.** Until now it was refused,
   because the segments file held a digest of the parameters. Now it is the parameters file that holds
   the digest of the segments, and an edit does not change it. The user guide says to change a value by
   editing the file, which now works with no option.
2. **`pvc dev detect-segments` refuses fewer than five samples.** It wrote a file without segments, which
   nothing can use now.
3. **The environment variable `PVC_AUTOZYGOSITY` is gone.** `--no-duplicated-segments` and
   `--no-inbreeding-segments` do what its one value, `off`, was used for. A run with it set warns that
   pvc does not read it.
4. **Two combinations are no longer possible**: a segments file with `--defaults`, and a segments file
   with parameters fitted without it. Both called a sample `./.` in its duplicated segments with numbers
   that had taken its reads there.
5. **Files of older runs are refused**, with a message that says to run `estimate-parameters` again.
   There are two kinds: parameters files that name no segments file, and segments files of format 1.
6. **The benchmarks that fit parameters now look for duplicated segments** in cohorts of five samples or
   more, because that is what a user's run does. Their next results are not comparable with the previous
   ones on that point alone. `refine_sim` keeps its four arms: without duplicated segments and with
   them, each with refinement off and on.
7. **`scripts/code_quality_oracle.baseline` has to be recorded again** where its inputs are: the
   parameters and segments files of its 16 tomato accessions, HG002 and the sample at 3 reads changed
   form. It was not done here.

## 3. One format of file

The two ways of finding inbred segments wrote two formats. They now write one, format 2 of
[`segments_file.md`](../ng/spec/segments_file.md), whose third line says whether duplicated segments were
looked for:

```text
##pvc-segments=2
##psp-set-digest=d0f5f8638bf7f451
##duplicated-segments=looked_for
```

The estimate made after the fits loses nothing in it: positions are whole numbers, and coefficients keep
the 6 decimals they had. Its own format, reader and writer were deleted (about 670 lines, and another
860 of the module that matched it to the parameters file).

The search (`src/segment_detection/`) and the fits still know nothing of each other.
`src/cli/estimate_parameters.rs` runs one, writes its file, and hands the fits the places to leave out.

## 4. The same results as the separate commands

The build before this branch (`principled` 9dbd38e0) and this one ran on the same psps, all from the
simulated tomato F2 cohort, each with the commands a user types.
"Segment lines" are the lines of the segments file below its header.

| run | segment lines | fitted numbers | VCF records |
|---|---|---|---|
| 8 samples, segments looked for | 717, all the same | all the same | 2,615, all the same |
| 8 samples, without them (`--no-duplicated-segments`) | 86, the same content in the new format | all the same | 2,617, all the same |
| 3 samples | 3, the same content in the new format | all the same | 2,606, all the same |
| 8 samples, `--inbreeding 0.5`, segments looked for | 717, all the same | all the same | 2,615, all the same |
| the whole cohort, 102 samples, segments looked for | 8,780, all the same | all the same | 2,679, all the same |

What differs in each pair is what names the files: the format number and the line on duplicated segments
in the segments file, the comment and the digest in the `[autozygosity]` section of the parameters file,
and two header lines of the VCF (the command line, and the parameters file's name and checksum).

The 8 samples carry one duplicated segment, of 500 bases, so that case says little of how samples are
left out. The whole cohort is the one that tests it: 662 duplicated segments, 434,500 bases, with at
least one in each of the 102 samples.

**Three checksum tests were recorded again** (`src/cli/cross_platform_digests.rs`), after showing that
the difference is only the one meant:

- two cohorts of 2 samples: without the four new lines of the `[autozygosity]` section, the old
  checksums of the parameters and of the calls come back exactly;
- one cohort of 21 samples, which is now searched for duplicated segments: with
  `--no-duplicated-segments` the old checksums come back in the same way. With the search, the fitted
  numbers, the 462 genotypes, their GQ, DP and AD, and the QUAL of the 22 records stay. `PARALOG_LR`
  moves in the 22 records (at chrV:32 from −6.2318 to −6.8453), because the final filter uses its model
  for a cohort already searched.

They were recorded on macOS (arm64) only. The tests exist to compare platforms, so they have to be run
once on Linux.

## 5. Tests, and what they catch

Each case of §1 has a test in `tests/inbreeding_segments.rs`, which runs the program as a user does, or
beside the code. One makes the fit fail after the search, by changing a byte of one psp, and checks that
the segments file stays, that the next run is refused over it and told of `--segments`, and that with
`--segments` it ends as a run that never failed.

Fifteen wrong changes were made in the code, one at a time. Fourteen made at least one test fail:

- the fits not given the duplicated segments, and the calling not given them;
- the segments file's digest not checked, and the file not asked for under `--no-inbreeding-segments`;
- the file written after the fits, and the file given with `--segments` not copied;
- a file already there replaced without `--force`, and one that stops even the run given it;
- duplications looked for below five samples, and the final filter's model for them used there;
- `--segments` taking a file in which duplications were not looked for;
- `call-from-alignments` taking parameters fitted without duplicated segments;
- the coefficient of `--inbreeding` ignored;
- psps of an older pvc refused only after the reference is read.

The fifteenth was not caught: the samples searched in the order the user names them, not in name order.
It would also let one sample given twice pass, if other psps are named between its two. A test was added
that fails with that change.

## 6. What was not done

- **The scripts were not run.** The benchmark suite, `refine_sim`, the STR scripts and the two oracle
  scripts were changed to the new commands and checked only for syntax.
- **No real cohort was run.** Every comparison of §4 is on simulated F2 samples. No run was made at
  high depth, nor with HG002.
- **`scripts/code_quality_oracle.baseline`** was not recorded again (§2, item 7).
- **The checksum tests were not run on Linux** (§4).
- **The time of a run was not compared.** The same work is done in one command. In the whole F2 cohort,
  with 4 threads, the separate commands took 27 s for the search and 74 minutes for the fits, and the
  single one 80 minutes, but other jobs ran beside both.

## 7. Proposed changes to the user guide

`doc/user/` is the owner's text and was not touched. Each item gives the passage and its replacement.

### `calling.md`

**The line under the table**, "Given the same samples and the same parameters, the two modes write the
same calls.", becomes:

> Direct mode does not look for the segments of the genome that some samples carry duplicated, nor for
> those where a sample is inbred ([Methods § 7](methods.md#7-inbreeding)). Without them, and given the
> same samples and the same parameters, the two modes write the same calls.

**"Direct mode", the item on `--parameters`**, becomes:

> - `--parameters` uses a parameters file instead of the built-in values. With five samples or more, make
>   that file with `estimate-parameters --no-duplicated-segments`: direct mode cannot leave a sample out
>   of its duplicated segments, and refuses parameters that were estimated without them.

**"2. Estimate the parameters", the paragraph that begins "`--psp` takes psp files or directories"**,
becomes:

> `--psp` takes psp files or directories; a directory contributes every `.psp` file in it. This step reads
> summaries stored at the end of each psp, not the whole file, except for samples with few reads and
> cohorts of fewer than five samples, whose psps it also reads once.
>
> With five samples or more, it first looks for the segments of the genome that each sample carries
> duplicated or inbred, and writes them beside the parameters file, as
> `cohort.parameters.toml.segments.tsv`. Keep the two files together: the next step reads both. A
> *duplicated segment* is one that a sample carries in more copies than the reference has. The reads of
> all the copies are placed on one, and where the copies differ the sample looks heterozygous. Each sample
> is left out of the estimates in its duplicated segments.

**The same section, one more item under "Options worth knowing"**:

> - `--segments` the segments file that a run left behind, if it stopped after finding the segments and
>   before writing the parameters. With `--force`, the next run uses it instead of looking for the
>   segments again.

**"3. Call", a paragraph after the command**:

> A sample is not called (`./.`) in the records that touch one of its duplicated segments. The other
> samples are called there as anywhere.

### `parameters.md`

**"What is estimated", the paragraph that begins "The F of the file is one value for the whole genome of a
sample"**, becomes:

> **The F of the file is one value for the whole genome of a sample.** `estimate-parameters` also finds the
> stretches of each sample's genome that are inbred, the inbreeding segments, and inside and outside them
> `call-from-psps` uses its own values instead of this one
> ([Methods § 7](methods.md#inbreeding-segments)). With five samples or more, it finds them before
> estimating the parameters, together with the segments that the sample carries duplicated, and leaves the
> sample out of the estimates in the duplicated ones. It stores both kinds in a file beside the parameters
> file, named after it with `.segments.tsv` added. The parameters file records which segments file goes with
> it, in the `[autozygosity]` section. With fewer than five samples no duplicated segment is looked for,
> and each sample's inbreeding along its genome is estimated after the parameters. `call-from-psps` changes
> neither file.

The sentence on the rows of the `[misplacement]` section stays true: "For the samples with fewer than 15
reads a position, the rows of the `[misplacement]` section are estimated by reading the records of the psps
once."

**"Changing a value", the first two sentences**, become:

> Edit the file and pass it to the calling step with `--parameters`. Keep its name, or rename the segments
> file beside it in the same way: `call-from-psps` looks for the name of the parameters file with
> `.segments.tsv` added.

The rest of that paragraph, from "To change one built-in value in direct mode", stays. A block copied from
a log is used with `call-from-alignments`, or with `call-from-psps --no-inbreeding-segments`.

### `recipes.md`

**"A cohort", the paragraph after the `estimate-parameters` command**, becomes:

> Before estimating the parameters, this command looks for the segments that each sample carries duplicated
> or inbred ([Methods § 7](methods.md#inbreeding-segments)). It stores them in a file beside the parameters
> file, `cohort.parameters.toml.segments.tsv`. Keep the two files together.

**The paragraph after the `call-from-psps` command**:

> This command calls with the segments stored beside the parameters file. In the segments that a sample
> carries duplicated, it gets no call (`./.`). To call with one F per sample instead of the inbreeding
> segments, add `--no-inbreeding-segments`; the duplicated ones are still left out.

**"A large cohort on a cluster"**: in the introduction, step 2 and step 4, "the inbreeding segments" becomes
"the duplicated and inbreeding segments". The paragraph after the command of step 2 gets:

> If this job stops after it has found the segments, its log names the file they are in. Give it to the next
> job with `--segments cohort.parameters.toml.segments.tsv --force`, and it does not look for them again.

The last sentence after step 4, "If the psps change, repeat step 2: pvc refuses segments that were estimated
for other psps or other parameters.", stays true.

### `options.md`

**The row of `--no-inbreeding-segments`**: "that `estimate-parameters` stored beside the parameters file"
stays true. Add at the end: "The duplicated segments are still left out."

**Two rows for `estimate-parameters`**, beside that of `--start-from`:

| Option | Default | Change it when |
|---|---|---|
| `--segments` | the segments are looked for | a run stopped after finding them: give the file it left |
| `--no-duplicated-segments` | off: with five samples or more, duplicated segments are looked for | you want to compare with a run that does not look for them, or to use the parameters with `call-from-alignments` |

### `methods.md`

**"Inbreeding segments", the paragraph that begins "So `estimate-parameters`, once it has estimated the
parameters"**, describes what is now done only with fewer than five samples, where no sample gets segments,
or with `--no-duplicated-segments`. In the other cohorts the segments come from a model of two kinds of
segment at once. Proposed replacement of that paragraph:

> So `estimate-parameters` looks in each sample for inbreeding segments: stretches of the genome in which
> the sample's two copies are identical by descent. With five samples or more, it does so before estimating
> the parameters, together with the segments the sample carries duplicated. The genome is read in windows
> of 500 bases. In each, the depth of the sample and its reads at the variable sites say whether the sample
> is inbred there, not inbred, or carries the place in several copies. The coefficient used at a site is
> judged from the genome around it and not from the reads of the window it is in, so that they are not
> counted twice, once in the prior and once in the likelihood.

The item **"A sample with no inbred region"** keeps its first sentence and loses the second ("pvc compares
the model with segments against a model without any…"), which describes the estimate made after the
parameters. The item **"In a cohort of fewer than five samples"** stays, with one sentence more: "Duplicated
segments are not looked for either, and the hidden-duplication filter is what is left for them."

**The last paragraph of the section**, "The segments are stored in a file…", becomes:

> The segments are stored in a file beside the parameters file, which records which segments file is its
> own. `call-from-psps` reads both files and calls with the segments; with `--no-inbreeding-segments` it
> calls with the genome-wide F of each sample instead, and still leaves each sample out of its duplicated
> segments. When a cohort is called in several jobs, they all read the same segments:
> [A large cohort on a cluster](recipes.md#a-large-cohort-on-a-cluster).

**The section on the hidden-duplication filter** says nothing of the segments. It needs a paragraph on what
the segments already take out and on the model the filter uses after them, which is for the owner to write or
ask for: the numbers are in `segment_detection_2026-12-26.md` §10 and §11.

### `vcf.md`

**After "A sample whose reads cannot tell the genotypes apart is not called"**:

> **A sample is not called either in the segments it carries duplicated**, whatever its depth: its reads
> there come from several copies. They are listed in the segments file beside the parameters file.

### `limits.md`

One more limit: "**Duplicated segments need five samples or more**, and psp mode. With fewer samples, and in
direct mode, duplications in some samples are left to the hidden-duplication filter. Psps written before
pvc stored their segment summary are refused by `estimate-parameters`, unless it is given
`--no-duplicated-segments`; write them again with `generate-psps`."
