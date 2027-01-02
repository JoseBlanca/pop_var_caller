# ng — the VCF a run writes: one file for SNPs, indels and repeat tracts

*Design spec, 2026-08-30. **Built: `src/vcf/`.** One document, one module:
`src/vcf/` (the writer's stream wiring — which stage feeds it — stays in the run's own
documents; see §1.2).*

*Reads on: [`calling_quality.md`](calling_quality.md) §3.5 (the one quality field this file's QUAL
column is), [`cohort_merge.md`](cohort_merge.md) §4.2 (the allele table and per-sample support every
record is written from), [`typed_regions.md`](typed_regions.md) §2.3 (the reference partition that
keeps two records off the same base), and [`parameters_file.md`](parameters_file.md) §7 (the file
written beside this one). Read by: whoever builds emission — steps 11a and 11b of
[`ng_proposal.md`](ng_proposal.md) — which own what is *dropped*; this document owns what an
emitted record *looks like*.*

*Production's equivalents are two separate writers producing two separate files:
`d9e7b076:src/vcf/header.rs` +
`d9e7b076:src/vcf/record_encode.rs` (the SNP/indel file) and
`d9e7b076:src/ssr/cohort/vcf_out.rs` (the repeat-tract file).
Everything said about them is a record of what they do, not a proposal to change them — `src/vcf/`,
`src/ssr/` and `src/var_calling/` are frozen production.*

---

## 1. What this is

**Production writes two VCFs per cohort: one from the SNP/indel caller, one from the repeat-tract
caller. ng writes one.** The two production files were never designed against each other — they
disagree on which depth `DP` counts, on whether a filtered locus is written or vanishes, on whether
a thin sample is no-called or force-called, and on what the header says about where the file came
from. A user who wants "the variants" must merge them with outside tooling, and the merge has no
rules because nobody wrote any.

ng removes the reason for the split. Both of its locus kinds already share one internal shape — a
reference span, a table of sequence alleles, and per-sample support against that table
([`cohort_merge.md`](cohort_merge.md) §4.2) — and the reference partition guarantees a repeat
tract's bases and a generic locus's bases are never the same bases
([`typed_regions.md`](typed_regions.md) §2.3). So one record shape covers both, records interleave
in genome order, and a repeat-tract record differs from a SNP record only by carrying a few extra
fields.

### 1.1 Goals

1. **One file, one record shape.** A repeat-tract record and a SNP record differ in annotations,
   never in structure. Any VCF-consuming tool that understands one understands the other.
2. **Every disagreement between the two production formats is resolved by a stated rule**, not by
   whichever writer happened to run. §2 lists the disagreements; §5–§8 resolve each.
3. **A record carries what a downstream filter needs**, in the annotate-and-defer style of
   freebayes, GATK and GangSTR — the two quality penalties, the mapping-quality contrasts, the
   repeat annotations. What ng drops inline is step 11's decision; what survives must not need a
   re-run to be re-filtered.
4. **The file identifies its run.** Reference, command line, caller version, and the parameters
   file written beside it ([`parameters_file.md`](parameters_file.md) §7) — production's tract
   file carries none of these.
5. **Degrade across the committed range** — one sample to several thousand, three reads a position
   to several hundred (`CLAUDE.md`). §10.
6. **Byte-identical output at any worker count**, the run-wide rule
   ([`run_streaming.md`](run_streaming.md) §1 goal 4), which for a text format means the encoding
   of every number is part of the format (§11).

### 1.2 Non-goals, and what this document does not do

- **It does not decide what is dropped.** The emission threshold, the inline artifact drops, and
  the hard-drop-versus-annotate choice are steps 11a and 11b
  ([`ng_proposal.md`](ng_proposal.md)). This document defines the FILTER vocabulary those steps
  write into (§8) and the invariant they must keep (§5, QUAL), nothing more.
- **It does not compute any value.** QUAL, GQ and the penalties are
  [`calling_quality.md`](calling_quality.md)'s; AF/AC/AN come off the calling loop; AD/DP come off
  the merge. This document says how each is *spelled*, and which record carries which.
- **It does not define the tract quality.** `calling_quality_ssr.md` is unwritten; when it exists,
  its numbers land in the same columns with the same meanings (§5).
- **No gVCF.** Reference-confidence blocks, `<NON_REF>`, per-position invariant output — a
  different output mode with its own memory shape. Deferred with a home (§13).
- **No phasing.** ng computes none ([`ng_proposal.md`](ng_proposal.md) step 10 — a genuine gap,
  owned there). Every genotype is written unphased, `/` never `|`.

### 1.3 Vocabulary

- **generic record** — a record from the SNP/indel path: a cohort locus the generic caller scored.
  Covers SNPs, indels, and multi-variant loci chained by overlap
  ([`cohort_merge.md`](cohort_merge.md) §4.1).
- **tract record** — a record from the repeat-tract path: one catalogued repeat tract, its alleles
  full tract sequences ([`candidate_alleles_ssr.md`](candidate_alleles_ssr.md)).
- **the run's sample order** — the fixed order the run holds its samples in, the same order every
  per-sample column and every per-sample loop uses
  ([`run_streaming.md`](run_streaming.md) §6.2). The sample columns of this file are that order.
- **no-call** — a sample the record carries no genotype for, written `./.` with every per-sample
  field it cannot honestly fill written `.`. Distinct from a confident `0/0`, and never
  substituted for one.

---

## 2. The two production formats, and where they disagree

What follows is the record of what exists, condensed to the points a unified format must rule on.
Full field lists are in the two writers' own code (§ preamble links).

**The SNP/indel file** (`src/vcf/`): VCFv4.4 via noodles. INFO `AF,AC,AN,DP,CA,MQRef,MQAlt,MQDiff,
MQDiffT,PARALOG_POST`; FORMAT `GT:GQ:DP:AD` (+`GP` opt-in); FILTER only `PASS`/`EMNoConv` — every
other rejection is a silent drop. Header carries `##source`, `##commandline`, `##paralogFilter`,
contigs with md5. Indels anchor-based and left-aligned. Every sample always gets a concrete
genotype — there is no no-call. `DP` (per sample) is the sum of `AD`, by construction.

**The repeat-tract file** (`src/ssr/cohort/vcf_out.rs`): VCFv4.4 hand-formatted. INFO `PERIOD`
only; FORMAT `GT:GQ:REPCN:DP:AD`; FILTERs `notPeriodic`, `tooManyAlleles`, `lowDepth` — a filtered
locus **is written**, with every sample no-called. Header carries contigs (no md5) and a warning
line; no source, no command line, no reference. Alleles are full tract sequences; a full-tract
deletion takes the base to the left as anchor, or the letter `N` when the tract starts the contig.
Thin or imbalanced samples are no-called (`./.`). `DP` is all spanning reads, so `DP − ΣAD` is the
reads no called allele explains.

The disagreements, each resolved at the section named:

| the two files disagree on | SNP/indel file | tract file | ng — resolved at |
|---|---|---|---|
| can a sample be no-called? | never | yes, `./.` | yes, both kinds — §7 |
| per-sample `DP` counts what? | reads on the record's alleles (`= ΣAD`) | every spanning read (`≥ ΣAD`) | every read observed — §7 |
| a locus that fails a locus-level check | vanishes | written, on its FILTER | format supports both; policy is step 11's — §8 |
| header provenance | source + command line | none | full, plus the parameters file — §4 |
| anchor for an empty allele | always present (anchor-indel form) | left base, or an invented `N` | left base; right base at contig start; never `N` — §5 |
| QUAL when in doubt | recomputed at write time (the shipped defect) | computed at write time | written once upstream, never recomputed — §5 |

---

## 3. One record shape — the decision

**Every record is: a reference span, sequence alleles over that span, one site quality, and
per-sample support.** A tract record is that shape plus repeat annotations; nothing else marks it.

**Alleles are literal sequences everywhere.** Both production paths already do this (the tract file
follows HipSTR's convention), and the alternative — GangSTR's symbolic `<STR12>` ALTs — was
rejected because it cannot spell two same-length alleles that differ in sequence, which are 43% of
HG002's heterozygous tracts and a class ng's candidate selection was specifically built to keep
([`candidate_alleles_ssr.md`](candidate_alleles_ssr.md) §5). A consumer that only wants lengths
reads `REPCN` (§7) and never parses a sequence.

**A tract record is marked by the `STR` flag, and its annotations travel with it.** One INFO flag
(`STR`), always accompanied by `RU` and `PERIOD` (§6) — GATK's own convention for repeat records
(its `STR` flag beside `RU`), so tools that know that output already understand this one, and
selecting either kind of record is one expression (`bcftools view -i 'STR=1'` for the tracts,
`-e` for the rest). The flag and the annotations are written from the same branch of one writer,
so they cannot disagree. Decided with the owner, 2026-08-30 (§14 Q1). *Rejected:* a
`INFO/LOCUS_TYPE` string enum — an invented spelling where a field convention already exists.

**Records never claim the same base.** Within a path, loci are disjoint by construction
([`cohort_merge.md`](cohort_merge.md) §4.1; tracts are catalogue entries, disjoint by the
partition); across paths, the reference partition is exclusive and complete
([`typed_regions.md`](typed_regions.md) §2.3). The one place two records can share a *POS* — while
still not sharing a base — is the anchor shift, and §5 defines the order there.

*Amended 2026-10-29.* One step crosses the partition: an STR record **widened over a deletion into
its flank** claims flank bases the generic path also calls. The gathering pass merges every generic
record that overlaps such a record into it, as one record over their union whose alleles are
haplotypes ([`str_edge_deletion_alleles.md`](str_edge_deletion_alleles.md) §6), so the rule holds
without exception and **no record carries a `*` allele**. The encoder refuses one.

---

## 4. The header

In emission order:

```
##fileformat=VCFv4.4
##source=ng {CARGO_PKG_VERSION}
##commandline={argv, joined by single spaces}
##reference={the reference path the run was given}
##parametersFile={the parameters TOML written beside this file, by file name}
##contig=<ID={name},length={length}[,md5={md5}]>        one per contig, reference order
##INFO=...   ##FILTER=...   ##FORMAT=...                the declarations of §6–§8
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	{samples, in the run's sample order}
```

- **`##parametersFile` is new — neither production file has it, and it is the line that makes a
  run reproducible from its output directory.** [`parameters_file.md`](parameters_file.md) §7 has
  every run write the file; this line names which one. File name, not path — the pair travels as a
  directory, and an absolute path would be stale the first time it moved.
- **Contig lines come from the run's `ReferenceInfo`** ([`reference_info.md`](reference_info.md)):
  name and length always, `md5` when the reference FASTA was read (a run driven from a `.fai`
  alone has none — the attribute is omitted, not invented).
- **Every FILTER, INFO and FORMAT id the file can carry is declared, including `PASS`.** The tract
  writer's choice to leave `PASS` undeclared is legal VCF but gratuitous; declared costs one line.
- **Sample names are the run's sample order** and must match the merge's — production's header
  builder rejects a mismatch and duplicates (`d9e7b076:src/vcf/header.rs`),
  and ng keeps both refusals.
- **No warning lines.** Production's tract file writes `##ssrCallWarning=` (the apparent-F_IS
  notice). In ng that finding is a property of the *fit*, and the parameters file is where a
  fitted number's warrant lives ([`parameters_file.md`](parameters_file.md)); a VCF header is
  where nobody looks for it. The warning still reaches stderr at fit time.

### 3.4 An STR record that holds a flank change is written as several records (2026-12-02)

**The problem.** Since fix A an STR locus is called over its repeat and up to six reference bases
on each side, its *window* (`str_bundle_loci.md` §7.2), and its alleles span the window. A SNP
beside the repeat is then part of the STR allele: at HG002 chr1:15,977,333 the record
`TCTTTCTTTTTTTTTTTTTTAGATGG > TCTCTC…,TCTCTC…T…` holds a homozygous `T>C` at 15,977,336 and a
heterozygous one-base insertion in the T run, which the GIAB truth writes as two records. A tool
that compares variants one record at a time (`bcftools isec`, a join on `CHROM:POS:REF:ALT`) finds
neither in the window spelling.

**The rule.** The call is made over the window as before; **the writer's last step**, after the
hidden-duplication filter, refinement and phase from reads, rewrites each such record from its
finished line (`src/vcf/str_split.rs`):

- **a repeat record**: its alleles are the window alleles' bases between the two flanks, the
  distinct ones, trimmed of the bases they all share at either end (one base kept where an allele
  would be empty; where a repeat part is empty, the reference base before the repeat is prefixed,
  which must not itself vary). It keeps `STR`, `RU`, `PERIOD`, the copy numbers (`REPCN` where the
  window holds one run, `REPCNB` where it holds several) and gains `REPSTART`/`REPEND`, the
  repeat's first and last reference base;
- **one record per flank base** where some window allele differs from the reference's — a
  multi-allelic SNP where alleles carry different bases there;
- each record's **genotype** is the window genotype with each allele replaced by its part. A
  sample heterozygous in two or more of a window's records, or whose window genotype is already
  phased, has them written **phased**: `a|b` in the window genotype's copy order, `PS` the window's
  phase set or else the position of the sample's first heterozygous record of the window (only
  where the header declares `PS`);
- **`PL`** takes the best window likelihood that becomes each genotype; **`AD`** sums the window
  alleles' reads; `DP` is the window's.
- **A record whose alleles are the window's one for one keeps the window's `GQ`, `GP` and
  `QUAL`** (2026-12-25). That is every record cut from a window with two alleles, and a repeat
  record cut from a window whose alleles differ in the repeat alone: its genotypes are the
  window's genotypes, and calling's figures for them are already in the line.
- **A record in which two or more window alleles become one** (a flank base that several
  alleles share, a repeat part that two alleles with different flanks share) is written with
  sums: **`GP`** sums the window genotypes' posteriors that become each genotype (the
  marginal); **`GQ`** is read from the written genotype's sum as calling reads a call's from
  its posterior (`−10·log₁₀(1 − p)`, held at 99); **`QUAL`** is the chance that no sample
  carries a non-reference allele of the record, the product over the samples of the record's
  reference genotype's summed posterior, no higher than the window's.
- **The posteriors summed are calling's own, unrounded** (2026-12-25). The step works from the
  finished line, whose `GP` has three decimals, so the encoder also writes each sample's row
  with every bit, under an internal `FORMAT` key (`_PVC_GP`, `src/vcf/unrounded_posteriors.rs`)
  that the step reads and removes: no line of the file holds it. Every figure the step writes is
  then calling's number rounded once:
  - a row's entries sum to one before rounding, so the written row sums to one within 0.0005 a
    genotype, as §7.2 says of every row, and no entry is above one;
  - the `GQ` of a record's genotype is never below the window's, because the window genotype's
    posterior is one term of the sum.

  The line carries the rows from the encoder to this step through the hidden-duplication
  filter's spill, refinement and phase from reads; refinement, where it re-calls a sample or
  drops an allele, puts the row it wrote as `GP`, unrounded, in its place. **Only a line that
  can need them carries them**: an STR record read through a window, or a flank record of the
  hidden-duplication filter, with three or more alleles, and for the window record at least one
  allele that differs from the reference in a flank base. **Cost**: eleven characters a genotype
  a sample on those lines, so 67 bytes a sample at three alleles and 606 at ten, beside the
  roughly 50 and 400 such a line holds without them; §10 has what that came to on 63 tomato
  accessions. A line that would need the rows and reaches the step without them is not cut: it
  is written as one record, trimmed.

  **Before 2026-12-25 the step summed the line's three-decimal `GP`, for every record it
  wrote** (review `behaviour_across_input_range_2026-12-25.md` §3 and §7): a genotype at 0.9995
  or more was written as certain, `GQ` 99 (16 tomato accessions brought down to 3 reads a
  position, SL4.0ch01:2849491, sample SRS3394557, five reads, a posterior of 0.999504 and a
  window `GQ` of 33, written `1/1` at 99, and heterozygous at 21 reads); a sum of entries each
  rounded up was written above one (three accessions, SL4.0ch01:2888817: `0,0,1.001`); a sum of
  entries each rounded down came to 0.99; and in `QUAL` a reference posterior that rounded to 0
  was replaced by the genotype's `PL`, which is how a one-sample repeat record came to carry
  its reference genotype's `PL` as its `QUAL`.
- **`GT` is not always the most probable genotype of the record's `GP`** (§7.2 says it is for
  every other record). The genotype is the window's, allele by allele, so that the records of
  one window describe one pair of haplotypes; the marginal of one record can favour another.
  Two tomato accessions, SL4.0ch01:3390395: the window gives `0/0` 0.422, `0/1` 0.268 and
  `0/2` 0.303, both alternatives carry the flank base, and the flank record is written `0/0`
  with `GP` `0.422,0.571,0.007`.
- `AF` sums the window alleles' frequencies, `AC`/`AN` are recounted, `MQREF`/`MQALT`/`MQDIFF`
  are the window alleles' means weighed by their reads; `FILTER`, `PARALOG_LR`, `PARALOG_POST` are
  the window's;
- **a sample whose `PL` in a record is 0 for every genotype is `./.` in that record** (§7.1, since
  2027-01-02), and is neither counted in its `AC` and `AN` nor phased there;
- a record that varies in no allele, or that no sample is left carrying, is not written.

**Left whole, trimmed.** A window record with an indel in a flank (an allele the run parse could
not cut at the window's flanks; the encoder lists them under an internal key the last step
removes), and every other STR record — a segment with no room for a window, a record widened over
its flanks (`str_edge_deletion_alleles.md` §5.8) — is written as one record trimmed of the bases its
alleles share at either end.

**The hidden-duplication filter judges the window record whole** (`hidden_paralog_filter.md`
§3.8). Where it flags one, the window's flank changes also reach the last step as the filter's
flank records, judged on their own reads; they are written one record per base, and the window's
own flank records at the bases they cover are not. In drop mode only they remain; in tag mode the
window's repeat record is written beside them, tagged.

**No position carries two records because of this step.** The step works on clusters of records
whose spans overlap. Where a record it would write shares its position with another record, the
window is written as one trimmed record instead, and failing that as it came. Positions shared
before this step (the generic-then-tract tie of §5, a flagged window that cannot be split beside
its flank record in tag mode) are left as they were.

Why: measured in `reports/reviews/str_record_form_2026-12-02.md` (the five forms compared) and
`reports/reviews/str_split_2026-12-02.md` (this build).

---

## 5. The fixed columns

- **CHROM** — the contig's name, from the run's contig table. An id outside the table is a bug and
  panics (production's rule, both writers).
- **POS** — 1-based start of the record's reference span, after the anchor rule below.
- **ID** — `.` always. Neither production writer fills it; nothing consumes it. (The repeat
  catalog could stamp a stable tract id here one day — deferred, §13.)
- **REF** — the reference bases of the whole span, uppercase `{A,C,G,T,N}`. For a tract record
  that is the whole tract; for a generic record the whole chained locus. *Since 2026-12-02 (§3.4)
  a tract record is trimmed to the bases its alleles do not share; `REPCN` and `REPSTART`/`REPEND`
  describe the whole tract.*
- **ALT** — every non-reference allele in the record's allele-table order, comma-joined, each a
  full-span literal sequence. A multi-allelic site is **one record** — never split, never
  symbolic. `.` when a written record has no alternative (only reachable for a filtered tract
  locus, §8).
- **QUAL** — **the one site quality the record carries, already corrected — written, never
  recomputed.** [`calling_quality.md`](calling_quality.md) §3.5 is the design rule and records the
  shipped production defect (gate on one number, write another: 40–64 false positives on GIAB)
  that makes it a rule. The writer formats the field; it must not derive it. Numeric always, `0.0`
  floor, capped at 9999 upstream; for tract records the number is `calling_quality_ssr.md`'s to
  define and this column's meaning does not move.
- **FILTER** — §8.

**The anchor rule — one rule for both kinds.** VCF cannot write an empty allele. Whenever any
allele of the record would be empty (an insertion's or deletion's nature on the generic path; a
full-tract deletion on the tract path), every allele is prefixed with the reference base
immediately to the **left** of the span and POS moves one left. When the span starts at position 1
of the contig, the padding base is instead the reference base to the **right**, appended — the
VCF 4.4 rule for events at position 1. **Production's tract writer instead invents the letter `N`
there** (`d9e7b076:src/ssr/cohort/vcf_out.rs`) — a base the reference
does not contain, at an unshifted POS; not ported. Generic alleles arrive already left-aligned
([`cohort_merge.md`](cohort_merge.md) §4.2 — unification depends on it), so the anchor here is
presentation, not normalisation.

**Ordering, and the one legal POS tie.** Records are written in (contig order, POS) order,
**non-decreasing**, and two records may share a POS only through the anchor shift: a tract whose
record moved one left can land on the POS of the generic locus that owns the anchor base. At most
one generic and one tract record can meet this way (loci are disjoint within each path), and the
**generic record is written first** — its span genuinely starts there; the tract's starts one
base later. Production's generic writer enforces *strictly* increasing POS
(`d9e7b076:src/vcf/writer.rs`) and could, because it never shared a file
with the tract records; ng's writer relaxes exactly this far and no further — a third record at
the same POS is a bug.

---

## 6. INFO — what a site carries

Declarations, with what the value is and which records carry it:

```
##INFO=<ID=AF,Number=A,Type=Float,Description="Fitted frequency of each ALT allele, from the calling loop's converged pass">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Copies of each ALT allele in the called genotypes">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Total called allele copies (no-call samples excluded)">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Sum of the samples' DP">
##INFO=<ID=ABPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the allele-balance artifact test">
##INFO=<ID=SPPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the strand and read-position artifact test">
##INFO=<ID=BQPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the low-base-quality artifact test">
##INFO=<ID=MQREF,Number=1,Type=Float,Description="Cohort-pooled mean mapping quality of reads supporting REF">
##INFO=<ID=MQALT,Number=A,Type=Float,Description="Cohort-pooled mean mapping quality of reads supporting each ALT">
##INFO=<ID=MQDIFF,Number=A,Type=Float,Description="MQALT minus MQREF per ALT; negative means ALT reads map worse (multi-mapper fingerprint)">
##INFO=<ID=STR,Number=0,Type=Flag,Description="This record is a repeat-tract locus">
##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit of the tract, reference strand">
##INFO=<ID=PERIOD,Number=1,Type=Integer,Description="Repeat unit length in bases">
```

- **`AF`, `AC`, `AN`, `DP`** — the standard quartet, semantics as production's generic file: `AF`
  is the loop's fitted frequency (not derived from genotypes), `AC` is counted from the called
  genotypes, and `AC`-consistency with `AN` is asserted, not hoped. **One change: `AN` counts
  called samples only.** Production's generic `AN` is always `samples × ploidy` because it cannot
  no-call; ng can (§7), and an `AN` that counted absent genotypes would be wrong at every thin
  locus.
- **`ABPEN`, `SPPEN` — the two artifact penalties become annotations, and this is the decision
  [`calling_quality.md`](calling_quality.md) §12 left to this document.** Emitted on every generic
  record the correction ran on (0.0 when a test charged nothing). Two reasons: the uncorrected
  quality stays recoverable as `QUAL + ABPEN + SPPEN` wherever the floor did not bite — the §3.5
  rule keeps one *authoritative* number without hiding what was subtracted; and it is the
  annotate-and-defer convention every other caller follows
  ([`ng_proposal.md`](ng_proposal.md) step 11a), at a cost of two floats a record. Absent on tract
  records until the tract quality document defines its own corrections. **A third, `BQPEN`, since
  2026-11-01** ([`low_base_quality.md`](low_base_quality.md)): written beside the two, and declared
  in the header, only when `--low-base-quality-weight` is above zero, which it is by default.
- **`MQREF`, `MQALT`, `MQDIFF`** — ported from the generic file; the inputs (per-observation
  `mapq_sum` over `num_obs`) are already on every observation, both paths, so tract records carry
  them too — production's tract file simply never had them. A key whose pooled denominator is zero
  is omitted (`MQREF`) or written `.` per entry (`MQALT`, `MQDIFF`), production's rule.
  **`MQDiffT` (the Welch's t companion) is not ported** — two spellings of one contrast, and the
  production filter built on this family is the one that costs SNP recall at the knee
  ([`mapq_diff_filter`](../../reports/) history); one honest contrast plus a downstream threshold
  is enough surface.
- **`REPSTART`, `REPEND`** (2026-12-02, §3.4) — on a tract record whose call read the bases
  beside the repeat, the repeat's first and last reference base, so a reader can tell the repeat
  from the trimmed record's span.
- **`STR`, `RU`, `PERIOD` — the tract marker and its annotations, always together (§3).** The
  flag is GATK's convention and exists so that pulling either kind of record out of the file is
  one filter expression, not a presence test on a string field. `PERIOD` is production's one
  tract INFO field, kept (HipSTR's tag). **`RU` is new: production never writes the motif itself
  anywhere in its file** — a consumer wanting it must re-scan the reference — and the motif is on
  every catalogue entry already. `PERIOD = len(RU)` is redundant by construction and kept anyway:
  it is the field dumpSTR-style tools key on, and one integer per tract record is the whole cost.

*Changed during implementation (2026-10-11, [`str_bundle_loci.md`](str_bundle_loci.md) §7.5).* An
**STR bundle** record is a tract record too, with one `RU` and one `PERIOD` per reference run, in
hull order — `RU=CT,AT,T;PERIOD=2,2,1` — so both are declared `Number=.` (the header of every VCF
moved; segment records still write one value). `STR`'s description names bundles. **A bundle with no
run writes none of `STR`, `RU` and `PERIOD`**, which keeps this section's rule that the three travel
together; it is still the repeat path's record for the gathering of edge deletions (§6 of
`str_edge_deletion_alleles.md`), which merges into it the generic records it overlaps, and for the
writer's ordering.

**Not carried over, by name:** `CA` (production's chain-anchor flag — the chain machinery has no
ng counterpart); `MQDiffT` (above). `PARALOG_POST`, the hidden-duplication filter's probability, was
on this list until the filter was built; [`hidden_paralog_filter.md`](hidden_paralog_filter.md) §3.5
defines it.

---

## 7. FORMAT — what a sample carries

```
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, unphased">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Phred probability the called genotype is wrong, capped at 99">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Reads this sample observed at the locus, whether or not a written allele explains them">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads whose sequence matched each allele exactly, REF first">
##FORMAT=<ID=REPCN,Number=.,Type=Integer,Description="Repeat copy number of each called allele, GT order">
```

The FORMAT string is `GT:GQ:DP:AD` on a generic record and `GT:GQ:DP:AD:REPCN` on a tract record.

*Changed during implementation (2026-10-11, [`str_bundle_loci.md`](str_bundle_loci.md) §7.5):* an
STR bundle record writes `GT:GQ:DP:AD:REPCNB` instead —
`##FORMAT=<ID=REPCNB,Number=.,Type=String,...>`, each called allele's copies in every run joined by
`_`, GT order (`20_8_8,21_8_8`) — and a bundle with no run writes `GT:GQ:DP:AD`. `REPCN` is never
written on a bundle record and keeps its integer type. The counts are each allele's run parse
(§7.1 there), read off the alleles the record keeps, before any widening over the flanks.

- **`GT`** — allele indices in canonical non-decreasing order, `/`-joined, ploidy from the run's
  parameters. Decoding through the shared genotype-order table
  ([`genotype_table.rs`](../../../../src/calling/genotype_table.rs)) — the same enumeration
  `GP` would use if it is ever added, and the same at any ploidy.
- **`GQ`** — the number [`calling_quality.md`](calling_quality.md) §4 defines, integer-rounded,
  cap 99.
- **`DP` — every read observation the sample had at the locus.** The tract file's semantics,
  extended to both kinds, and a real change to the generic one: production's generic `DP` sums
  only the record's alleles, so a sample whose reads half-support an allele that candidate
  selection truncated shows a clean `DP == ΣAD` and the disagreement is invisible. Under this
  rule `DP − ΣAD` is, on every record, *how many of the sample's reads no written allele
  explains* — stutter at a tract, a dropped candidate or noise at a generic locus — which is
  exactly the per-sample artifact signal a downstream filter can use. The number is in hand: the
  merge holds the sample's full observation list before selection narrows it.
- **`AD` — reads whose observed sequence matched the allele, exactly.** Counts, not model
  responsibilities. **This is a deliberate break from production's tract file**, whose `AD` is
  the EM's per-allele responsibility split, rounded — a model output dressed as a count, which
  changes when the genotype does and fills only the called alleles' slots. ng's merge carries
  honest per-allele read counts for every allele of the table
  ([`cohort_merge.md`](cohort_merge.md) §4.2); the file reports those. A read showing a sequence
  the record does not carry is in `DP` and in no `AD` slot.
- **`REPCN`** — tract records only: each *called* allele's tract length in whole repeat units,
  in `GT`'s (sorted) index order — production computes it identically but leaves it in candidate
  order while sorting `GT`, so the two fields' entries need not correspond; ng aligns them. What
  a length-space consumer reads instead of parsing sequences (GangSTR's tag, and the field the
  benchmark concordance already maps HipSTR's `GB` onto).
- **A no-call sample writes `./.` with `.` in every other field it cannot fill** — `GQ` and
  `REPCN` always `.` (no genotype, no quality of it), `DP` and `AD` still written when the sample
  had reads (the evidence exists; the call does not). **A sample is never force-called to `0/0`
  for lack of evidence** — the run-streaming leaning
  ([`run_streaming.md`](run_streaming.md) §11 Q5), made a format rule here and confirmed by the
  owner, 2026-08-30.

#### 7.1 What "for lack of evidence" means — the sample's own likelihood, not its posterior

**A sample is written `./.` when its written `PL` is 0 for every genotype; with any other `PL` it is
called** (owner, 2027-01-02: *always write `./.`*). Such a sample's reads do not tell the genotypes
of the record apart by as much as the file can show, one Phred. The rule covers a sample with no
reads, one whose reads support none of the record's alleles, and, rarely, one whose reads match an
allele but are given almost no weight: 20 of the 711 genotypes it changed in 63 tomato accessions
over 1 Mb had an `AD` above 0. A reader can check it from the file alone: `scripts/vcf_wellformed_check.py` does.

**Until 2027-01-02 the test was that the likelihoods were the same number to the last bit.** A
sample without reads always passes that test. One with a read that supports no allele passed it only
where the arithmetic rounded the same way for every genotype. In 63 tomato accessions at about 3
reads a position, of the samples that had reads and a `PL` of all zeros, 9,469 were written `./.` and
5,417 were called from the cohort's allele frequencies
([`behaviour_groups_options_size_2026-12-25.md`](../../reports/reviews/behaviour_groups_options_size_2026-12-25.md)
§3.3).

**How the rule is applied**
([`written_genotypes`](../../../../src/vcf/assemble.rs)):

- **The `PL` judged is the one the record writes**, over the alleles it keeps. A sample whose one
  read shows a candidate that no sample is called with is `./.`, because over the alleles left its
  `PL` is all zeros. A `./.` can also remove the last carrier of an alternative; the alternative is
  then dropped, and the rule is asked again over what is left.
- **`AC`, `AN` and the presence of the record follow the written genotypes**, as for any `./.`. A
  record whose last carrier becomes `./.` is not written.
- **`AF`, `QUAL` and the other samples' genotypes do not depend on it.** The calling loop leaves a sample out
  of the cohort's allele counts and out of `QUAL` only where its likelihoods are exactly equal
  (`reads_said_nothing`), as before. Dropping an alternative rescales `AF` over the rest, as always.
- **Records written from a window record** (§3.4, and the flank records of the hidden-duplication
  filter) **are judged on their own `PL`.** A read that stops inside a repeat can settle the repeat's
  length and say nothing of a SNP beyond it: the sample is called in the repeat record and `./.` in the
  SNP's. A cut that would leave an alternative without a carrier is not made, and the window is
  written whole.
- **A record merged from an STR record and its flank's generic records has no `PL`** (§7.2). There a
  sample is `./.` where the STR record had it so, which the merged record does not show. Its `AF` is
  shared among its alleles by the copies called, so it can move a little with such a `./.`.
- **`--refine-genotypes` is the exception.** It re-calls every sample of a `PASS` record from
  neighbouring sites, writes a genotype beside a `PL` of zeros where there is evidence nearby, and
  leaves `./.` otherwise ([`neighbour_evidence_pass.md`](neighbour_evidence_pass.md) §4.2). It decides
  from `PL`, not from the `GT` it is handed, so this rule does not change what it fills.

**It must not be a test on the posterior, and the distinction is the whole of this section.** The
calling loop deliberately *calls* a sample with no reads: with a flat likelihood the prior decides
alone, and a genotype comes out ([`calling_em_loop.md`](calling_em_loop.md) §7). At a locus where
the fitted frequency is low, that posterior is not merely non-empty, it is **sharply peaked on
`0/0`** — so a rule of the form *write `./.` unless one genotype's posterior is well clear of the
rest* would confidently emit a genotype for exactly the sample that has no evidence, and no
threshold on the posterior can separate the two. The likelihood is what the reads said; the
posterior is what the reads said plus what the cohort assumed.

**This is also what the field does, in the two callers whose rule is legible.** `bcftools call -m`
no-calls a sample when every genotype's likelihood is equal — its own comment says "Skip samples
with zero depth, they have all pdg's equal to 0" — which is a flatness test rather than a depth
test ([`mcall.c:734, :783`](../../../../bcftools/mcall.c)). GATK carries the same predicate as
`isInformative`, `sum(log10 GL) < −0.1`
([`GATKVariantContextUtils.java:54-58`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java)),
and GATK 3 used it inline to force the no-call. freebayes drops a sample with no observations from
the record entirely, and both STR callers no-call on zero reads.

**A third route stays, and it is not evidential:** a sample the candidate step ruled uncallable
([`calling_em_loop.md`](calling_em_loop.md) §5.0) has evidence the locus's allele set cannot
represent, and is written `./.` for that reason.

**A floor on `GQ` is a fourth possible route and is deliberately not adopted here** — §14 Q4.

#### 7.2 `PL` and `GP` — the evidence and the answer, per genotype (added 2026-11-01)

```
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods, the most likely genotype 0, VCF genotype order">
##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype posterior probabilities, VCF genotype order">
```

**What they are for.** `GT` and `GQ` give one answer and how sure it is; a second pass that weighs
neighbouring loci — the planned neighbour-evidence pass
([`../research/neighbour_evidence_hmm.md`](../research/neighbour_evidence_hmm.md) §11), or any
external imputation tool — needs what the reads said about *every* genotype, and what the call made
of it. `PL` is the first and `GP` the second. With them and `AF`, a pass can rebuild the prior each
sample was called under (the report's §2). Every low-coverage imputation tool reads `PL`.

**Written on every record, always** — no option turns them off (owner, 2026-11-01). The FORMAT
string gains them after `AD`: `GT:GQ:DP:AD:PL:GP` on a generic record, `GT:GQ:DP:AD:PL:GP:REPCN` on
a tract, `GT:GQ:DP:AD:PL:GP:REPCNB` on a bundle with runs. §10 prices them.

- **`PL`** — the sample's genotype log-likelihoods from the final calling pass, the same row the
  call was scored with, converted to Phred and shifted so the most likely genotype is 0:
  `round(−10 · log10 e · (ℓ_g − max ℓ))`. Integers, as every tool that reads `PL` expects; one Phred
  unit is a likelihood ratio of 1.26, finer than any decision downstream draws.
- **`GP`** — the sample's posterior over the genotypes, the row `GT` is the argmax of and `GQ` is
  read from (but for the records §3.4 writes from an STR record with a flank change, whose `GT`
  is the window's). Probabilities, not Phred (VCF 4.3 onwards), written with three decimals and trailing
  zeros dropped (`0.998,0.002,0`), so a row sums to one within 0.0005 a genotype.
- **Order and length.** The genotype order is §7's, the shared table's — `0/0, 0/1, 1/1, 0/2, 1/2,
  2/2, …`, and at any ploidy the same enumeration `GT` decodes through. `Number=G` means one entry a
  genotype of the record's written alleles: `A(A+1)/2` at diploidy.
- **When the file keeps fewer alleles than the call was made over** — an alternative no sample was
  called with is dropped from `ALT` (`drop_alternatives_no_sample_calls`) — both rows keep only the
  genotypes whose alleles are all written, in the same order. `PL` is shifted again so its best kept
  genotype is 0; `GP` is divided by what is left so it sums to one, the dropped alleles carrying no
  call by construction. A widened tract keeps its alleles and their order and needs nothing.
- **A no-call** (§7.1) writes the rows it has. A sample whose reads say nothing writes its `PL`, all
  zeros, and its `GP`, which with no evidence is the prior it was
  scored under. That is the posterior honestly reported, not a call: `GT` stays `./.`, and §7.1's
  objection is to reading a genotype off that row, which nothing here does. It also saves a second
  pass rebuilding the prior from `AF` and the parameters file's seed (owner, 2026-11-01). A sample
  the candidate step set aside has no likelihood row at this locus and writes `.` in both.
- **A record merged from an STR record and the generic records in its flank**
  ([`str_edge_deletion_alleles.md`](str_edge_deletion_alleles.md) §6) writes `.` in both for every
  sample: its alleles are haplotypes assembled from two calls, and no likelihood was computed over
  them. 15 of 9,189 records carried no rows on the tomato measurement in §10, 172 of 76,229 on HG002
  chromosome 20.

**Memory.** The final pass already holds every called sample's likelihood row for the locus; the
posterior rows are a second table of the same size, kept until the record is assembled instead of
overwritten sample by sample (`calling_quality.md` §3.1 rejected keeping them to produce one number,
`GQ`; here they are output). At 3,000 samples and a ten-allele repeat tract — 55 genotypes — that is
1.3 MB a worker for one locus at a time.

---

## 8. FILTER — the vocabulary, and whose the policy is

```
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=EMNoConv,Description="The calling loop did not converge within its pass cap">
##FILTER=<ID=tooManyAlleles,Description="More candidate alleles segregate than the caller admits">
```

Three ids: two of production's four (one generic, one tract) in one namespace, plus `PASS`. A
record carries exactly one value; there is no `.` FILTER. *(Production's third tract value,
`notPeriodic`, was declared here until 2026-10-22, when the periodicity check that minted it was
removed (owner; [`candidate_alleles_ssr.md`](candidate_alleles_ssr.md) §7). Its header line went
with it. Its fourth, `lowDepth`, was declared until 2026-11-28 and never written: production
refused a tract whose cohort-summed depth was under ten, and this caller has no such gate. The
owner removed the line, because a header describes the file it heads.)*

**The format's rule: a locus-level refusal that is written at all is written on its FILTER, with
every sample no-called, `ALT .` where no alternative was established, and `QUAL 0`.** That is the
tract file's convention, and it is the right one for a locus the caller *looked at and could not
call* — a vanished locus is indistinguishable from an uncovered one, a filtered record says "here,
and don't trust it". **Whether each refusal is written or dropped is step 11's decision, not
this document's** — production answers it both ways today (the generic file drops everything, the
tract file writes its three), and [`ng_proposal.md`](ng_proposal.md) step 11a flags exactly this
annotate-versus-drop split as a choice to make deliberately. The vocabulary above is what that
decision writes into; new ids (an artifact drop that becomes a tag, a paralog verdict) are added
by the step that creates them.

---

## 9. Which loci appear at all

- **Invariant loci are never written.** Both production files agree, ng keeps it: no gVCF, no
  reference blocks (§1.2, §13). A locus every sample matched the reference at was already
  discarded by the merge's variability filter ([`cohort_merge.md`](cohort_merge.md) §4.3).
- **A locus called all-hom-ref by the loop is not written** (it established no variant; its
  absence means "nothing here", exactly as production's generic path counts it).
- **Below-threshold and artifact-dropped loci** — step 11b's threshold reads the QUAL this file
  would have written ([`calling_quality.md`](calling_quality.md) §12), and what it drops never
  reaches the writer. Not this document's rule; named so the reader knows where it lives.
- **Filtered-but-written tract loci** — §8's shape, if step 11 keeps production's behaviour.

---

## 10. One sample and three thousand, three reads and three hundred

**One sample.** Nothing branches. `AN = 2` (or `0` with the sample no-called — a legal, honest
record if a filtered tract locus is written there). The tract FILTERs still fire — their tests
are defined at `N = 1` ([`candidate_alleles_ssr.md`](candidate_alleles_ssr.md) §9).

**Three thousand samples.** A record's line is dominated by its sample columns — order of 20
bytes a sample, so ~60 KB a record, linear in `N` and bgzf-compressed on disk (§11). Nothing in
the format is quadratic and no header line grows with the cohort beyond the `#CHROM` line itself.
The real pressure at that scale is *which loci are written*, and that is step 11b's threshold, not
the format.

**`PL` and `GP` take a cohort file to about 2.4 times its size** (§7.2). Measured 2026-11-01 on 57
tomato accessions at 3× over five 100-kb regions (9,189 records): a sample's column goes from 16 to
39 bytes on average — 16 to 38 at a biallelic SNP or indel, 19 to 63 at a multi-allelic one, 26 to 81
at a multi-allelic repeat tract. They grow with the genotype count, `A(A+1)/2` at diploidy, so a
tract with ten written alleles carries 55 entries in each. A one-sample file grows less, 1.14 times
on HG002 chromosome 20 at 5×, because the fixed columns dominate its lines. The hidden-duplication
filter's spill holds the finished lines and grows by the same.

**The unrounded posteriors of §3.4 are on few lines, and on none of the file's.** Measured
2026-12-25 on 63 tomato accessions at 6 to 40 reads a position over 2 Mb, calling from psp files at
4 threads: 862 of the 43,531 written records were cut from a line that carried them. Calling took
112.0 to 113.0 s with them (five runs) and 112.4 to 112.7 s without (four), and the most memory
held was 296 to 315 MB, 307 on average, against 299 to 301 MB. A line that carries them is about 2.5 times as long as
without (eleven characters a genotype beside the eight or so of `PL` and `GP`), in the spill and in
memory for as long as the line is held; **at three thousand samples they add 1.8 MB to a line
with ten alleles and 17 MB to one with 32**, the most a repeat is written with, where the same
lines are about 1.2 and 15 MB without them. Not run at that size.

**Three reads a position.** No-calls are common and honest (§7) — this is where "never force-call
`0/0`" earns its place, and where `AN` counting only called samples keeps `AF`'s denominator
meaning something. `ABPEN`/`SPPEN` sit at or near zero by the ramp
([`calling_quality.md`](calling_quality.md) §7) and the file says so rather than omitting them.

**Three hundred reads.** The penalties carry the weight, and `DP − ΣAD` is large exactly at the
artifact shapes worth flagging. Wide tract records stay one line; nothing in the format degrades
with depth.

---

## 11. Cross-cutting: determinism, encoding, file mechanics

- **Byte-determinism is part of the format.** Same run inputs, same bytes, at any worker count.
  Consequence: every float's rendering is fixed — QUAL to one decimal (both production writers'
  choice), `AF`/`MQ*`/penalties to a stated precision the arch doc pins — and every list order in
  this document (allele-table order, GT-sorted order, the run's sample order) is load-bearing,
  not advisory.
- **Missing is `.`, absent is absent.** A key whose value is undefined for this record is omitted
  (`MQREF` with no reference reads); a defined key with an undefined *entry* writes `.` in that
  slot (`MQALT` for an ALT nobody's reads reached). Production's generic rule, kept, because the
  two mean different things to a parser.
- **Writing.** The writer consumes the run's genome-ordered record stream
  ([`run_streaming.md`](run_streaming.md) §10) and writes as it reads, enforcing §5's ordering
  rule. Bytes go to `{output}.tmp`, then flush, bgzf EOF block where applicable, fsync file and
  parent directory, atomic rename — production's sink, ported
  (`d9e7b076:src/vcf/sink.rs`). bgzf when the name ends `.vcf.gz`/`.vcf.bgz`,
  plain text otherwise.
- **Record encoding may be parallelised** (production formats records off-thread and writes in
  order, `d9e7b076:src/vcf/writer.rs`); an implementation detail with one
  format consequence — formatting must be a pure function of the record, which the determinism
  rule already requires.

---

## 12. Reuse map

| what | production code | how ng reuses it |
|---|---|---|
| header building over noodles, metadata validation (dup samples, dup contigs, contig overflow) | `d9e7b076:src/vcf/header.rs` | ported; declarations replaced by §4/§6–§8's set |
| GT decode through the genotype-order table; AC/AN tally with the range assertion | `record_encode.rs-625` (`d9e7b076:src/vcf/record_encode.rs`) | ported unchanged over ng's table |
| INFO omission rules for the MQ family | `d9e7b076:src/vcf/record_encode.rs` | ported; `MQDiffT` left behind (§6) |
| tract record shape: full-sequence alleles, anchor on empty allele, `REPCN` | `d9e7b076:src/ssr/cohort/vcf_out.rs` | shape ported into the one record shape; the `N` anchor fallback replaced by the position-1 right-anchor rule (§5); `REPCN` re-ordered to match GT (§7) |
| dense no-call row (`./.` placeholder per absent sample) | `d9e7b076:src/ssr/cohort/vcf_out.rs` | ported as §7's no-call spelling, minus the tract file's "DP also `.`" — ng writes evidence it has |
| ordered writer, atomic tmp-rename sink, suffix-switched bgzf | `d9e7b076:src/vcf/writer.rs`, `d9e7b076:src/vcf/sink.rs` | ported; strict-increasing POS relaxed to §5's one legal tie |
| one function for the gated and written QUAL | `d9e7b076:src/vcf/record_encode.rs` | **the property, not the mechanism**: ng writes the stored corrected quality and recomputes nothing ([`calling_quality.md`](calling_quality.md) §3.5) |

**Not reused, by name:** the tract file's EM-deconvolved `AD` (§7); its `N` anchor (§5); its
`##ssrCallWarning` line (§4); the generic file's silent-drop-only FILTER philosophy (§8 — the
vocabulary is format, the policy is step 11's); `PVC_*` environment overrides — anything that
changes this file's bytes is typed configuration, the repository rule.

---

## 13. Deferred, with a recommended home

- **gVCF / reference-confidence output.** A second output mode, not a variant of this one — it
  changes which loci exist, not how they are spelled. **Home:** step 11b's document, which owns
  emission; this format gains `<NON_REF>` machinery only if that document asks.
- **`PARALOG_POST`.** Reserved id, semantics as production's. **Home:** step 11a's document, with
  ng's paralog filter when one exists.
- ~~**`GP` (per-sample genotype posteriors).**~~ Added with `PL` on 2026-11-01, §7.2.
- **A stable tract id in the ID column.** The repeat catalog has one per tract; nothing consumes
  it yet. **Home:** here, the day a consumer names itself.
- **Tract-side artifact penalties.** `ABPEN`/`SPPEN` slots exist; what fills them at a tract is
  `calling_quality_ssr.md`'s, unwritten (§1.2).
- **Per-sample analysed-region no-calls** — a sample called over ground it never analysed
  ([`run_streaming.md`](run_streaming.md) §11 Q5). The spelling is §7's no-call; the plumbing
  (per-sample analysed regions reaching emission) is that question's.

---

## 14. Open questions

**Q1 — is one interleaved file what downstream tract tooling can read?** **RESOLVED — one
interleaved file (owner, 2026-08-30), with the `STR` flag added so either kind of record is one
filter expression away** (`bcftools view -i 'STR=1'` / `-e 'STR=1'`, §3). What remains is a
verification, not a decision: run the benchmark concordance tooling
(`benchmarks/lib/ssr_concordance.py`) and one external dumpSTR-class tool over a merged fixture
file — a tool that proves rigid gets a one-line pre-split, not a format change.

**Q2 — does anything downstream miss `MQDiffT`?** OPEN, low stakes. It is dropped on the argument
that one contrast suffices (§6); the June MAPQ-filter investigation used the plain diff, but if a
future filter wants the variance-aware form the sums it needs (`mapq_sum_sq`) are on the
observations and the field can return. **Settled by:** whoever builds step 11a's MAPQ filter,
against measurements, not preference.

**Q4 — should a genotype quality floor turn a called sample into `./.`, and at what value?** OPEN for
a floor on `GQ`; **settled for a `PL` of all zeros**, which is always `./.` (owner, 2027-01-02, §7.1).
That rule reads the reads' likelihoods and not the call's quality, and its threshold is the
rounding of `PL`, so none of the arguments below is about it. A floor on `GQ` stays open, and it is the one open question with a shipped precedent on each side. *Leaning: no floor in the
writer; annotate `GQ` and let the emission step own an opt-in threshold, defaulted off.* Three
reasons, and the third is the one that could bite this project specifically.

**The field is unanimous, and it is not for want of computing the number.** The margin between the
best genotype and the runner-up *is* `GQ`, and every caller surveyed computes it, writes it, and
then emits the argmax regardless. HipSTR is the sharpest case: it publishes `GLDIFF`, documented as
"Difference in likelihood between the reported and next best genotypes", and **nothing thresholds
it** — not HipSTR, not its own `filter_vcf.py`, not dumpSTR. GATK has exactly one margin rule and
it is a flatness test in disguise: the best genotype must be **hom-ref** *and* beat the runner-up by
under one Phred
([`GATKVariantContextUtils.java:351`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.java)).
A `GQ` 3 heterozygote is emitted by all of them. Where a floor exists at all it is downstream and
opt-in — GATK's `--genotype-filter-expression` with `--set-filtered-gt-to-nocall`, dumpSTR's
`--hipstr-min-call-Q` / `--gangstr-min-call-Q`, HipSTR's `--min-call-qual` — and **every one of
them defaults to off**.

**A floor destroys what it filters; an annotation does not.** A `GQ` written into the file can be
thresholded by anyone at any value afterwards. A sample no-called at `GQ` 14 by the writer cannot
be recovered, and the run must be repeated to change the number.

**And the loss would not be random, which is where it costs this project.** At equal depth a
heterozygote's `GQ` is systematically lower than a homozygote's — it has to be told apart from two
alternatives rather than one — so a floor removes heterozygous calls preferentially. That biases
the panel toward apparent homozygosity, in the same direction as inbreeding, at exactly the
three-reads-a-position corner the tomato cohort sits in. **The direction of that bias is structural;
its size is unmeasured**, and measuring it is what should settle this question rather than a
default chosen now.

**The one caller in this survey that does floor is ours** — the production repeat-tract path
no-calls below `GQ` 15 (`d9e7b076:src/ssr/cohort/vcf_out.rs`) — and it is worth
being precise about what that is: it sits inside a false-positive-suppression pass that also scales
`GQ` down for allele-imbalanced heterozygotes, so the floor is one term of an artifact filter rather
than a principled statement about when a genotype is unknown. **Settled by:** running the tomato
panel at about three reads a position and the GIAB trio with the floor at 0, 10, 15 and 20, and
reporting what each setting does to called-genotype accuracy, to the heterozygote share, and to
`AN`.

**Q3 — `DP` for a no-call sample: evidence or `.`?** Decided as *written when reads exist* (§7),
recorded because production's tract file answers the other way (all five fields `.`). The
argument: a no-called sample with 3 reads and one with 0 are different facts a filter can use, and
blanking both loses it. The cost is a reader that assumed `./.` ⟹ all-`.`; none is known.
**Reopens** only if Q1's survey finds such a reader.

---

## 15. How we know it works

1. **Round-trip under a strict parser.** Every fixture file parses under noodles *and* under
   `bcftools view` with no warning — both kinds of record, the anchor cases, the POS tie, the
   filtered tract locus, the no-call spellings. The tract file's conventions were never pushed
   through an external parser in anger; this is where interleaving would break first.
2. **The partition invariant on output:** over a whole-genome fixture run, no two records share a
   reference base, and the only POS ties are §5's generic-then-tract pairs. Checkable by a linear
   scan of the file alone. The same scan asserts the marker's consistency: every record carrying
   `STR` carries `RU` and `PERIOD`, and no record without it carries either.
3. **Differential against production, where semantics were kept.** On the same cohort, ng's
   generic records against production's file: `GT`, `AC`, `AN`, `AF` agree; `DP`/`AD` differ only
   at loci where selection dropped an allele (the §7 change, visible and countable). Tract
   records against the tract file: alleles and `GT` agree; `AD` differs by the §7 rule; the `N`
   anchor cases differ by the §5 rule; each divergence class counted, none absorbed.
4. **Byte-identity across worker counts** on a cohort fixture — the §11 rule, asserted the way
   [`run_streaming.md`](run_streaming.md) §12 asserts it for the run.
5. **`AN` honesty:** on a fixture with no-calls, `AN + 2×(no-call samples) = 2×samples` (diploid),
   and `AC ≤ AN` per allele — the §6 change, which a force-calling regression would break first.
6. **`DP − ΣAD` is the dropped-allele mass:** construct a locus where selection truncates a
   supported allele and assert the difference lands in every carrying sample's `DP` and no
   sample's `AD`.
