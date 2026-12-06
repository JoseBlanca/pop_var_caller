# A substitution in a soft clip, counted as a second variant read (2026-12-06)

Branch `softclip`, built on `candidate-main` (eca1d428). Code:
`src/locus_generation/pileup/clipped_snp_evidence.rs`; spec: `doc/devel/ng/spec/locus_generation_pileup.md`
§4.1. Starting point: `doc/devel/reports/dv_gap_snp_breakdown_10x_2026-12-06.md` §4.3, §5 and §6.

## 1. Answer

**Built, measured, and worth adopting at low and middle depth; recommended with one condition added to the
owner's rule.** At a one-base locus pvc now counts a read whose soft clip shows the substitution, read where the
clip's ungapped continuation puts it (nothing is moved or searched), when the rest of the clip matches the
reference, an aligned read of the same sample shows the same base, and no more clipped reads are counted than
aligned ones. **Added: an aligned read of the sample must also show the reference base**, because the cap alone
lets one aligned and one clipped read make a homozygous call (§5). Behind `PVC_SOFTCLIP` (`off` restores the walk
without it), no psp format change.

Changes against the same branch with `PVC_SOFTCLIP=off`, HG002 chromosome 20, single-base SNPs in GIAB's
benchmark regions, the default rule. The last column is missed SNPs with each run's QUAL swept, read where it
has as many false and wrong-genotype calls as the run without the rule:

| depth | parameters | true SNPs added | false SNPs added | wrong genotypes added | missed at equal false calls |
|---|---|---|---|---|---|
| 3x | fitted / defaults | 592 / 584 | 9 / 7 | −1 / +1 | 41,293 → 40,701 / 37,582 → 36,999 |
| 10x | fitted / defaults | 377 / 348 | 19 / 19 | +2 / +1 | 4,855 → 4,481 / 4,499 → 4,152 |
| 30x | fitted / defaults | 31 / 22 | 9 / 6 | −2 / 0 | 1,113 → 1,102 / 1,024 → 1,008 |

- **The owner's floor of five matching clipped bases would make the rule do nothing**: the mapper clips when the
  mismatch is within a few bases of the read's end, and 1 of 80 true sites it could recover had a clip that long. The
  built floor is one matching base besides the variant (§3).
- **Homozygous calls.** With the default rule, no new homozygous call on 1 to 3 variant reads and no reference
  read, at any depth (one at 3x with one reference read, at a true heterozygote).
  The owner's capped rule without the added condition adds, at 3x, 457 right homozygous calls and 160 at true
  heterozygotes or no variant (§5).
- **Tomato:** no new record, no new heterozygote, no new homozygous call on 1–3 variant reads, in one accession
  at 3x and the 63 at 3x and full depth. The minimap2 alignments almost never soft-clip a single mismatch, so
  the rule finds next to nothing there (§6).
- **Cost:** about 17% more CPU time for `generate-psps` at 30x, no memory change (§7).
- **Stop conditions:** neither is met. False calls added are at most a third of the true ones (30x defaults:
  6 for 22), and no placement is searched.
- **Recommendation:** adopt with the reference-read condition (the built default) for data aligned with BWA-MEM
  or any aligner that clips single near-end mismatches. At 30x it adds one false SNP for every three or four
  true ones, a weak trade; if that matters, restricting it to the read's 5′ end clips there (§4, 18 true for 2
  false with the capped rule) is the measured lever. Not merged: adoption is the owner's.

## 2. The problem and the rule

pvc builds a candidate allele only where one sample shows it in at least two reads. A read carrying a
substitution within a few bases of its end is often not aligned through it: the mapper stops the alignment
before the mismatch and soft-clips the rest. At 10x on HG002, about 7,100 true heterozygotes had one aligned
variant read, and in 14 of 16 sampled ones the second variant read had the base in its soft clip.

**The rule as built.** At a one-base locus where an aligned read of the sample shows a substitution at base
quality 20 or more, the walk holds the locus until every read whose soft clip could reach it has arrived
(the hold the medium-indel clip rule already uses). A read whose clip covers the locus then counts as one more
read showing the substitution when all of these hold:

| condition | owner's or added | what it does |
|---|---|---|
| the base is read in the clip's ungapped continuation of the alignment | owner's | no placement search: nothing is moved |
| every other clipped base matches the reference, and there is at least one | owner's (floor chosen in §3) | refuses junk; refuses a clip that is the variant alone |
| the clipped base has base quality 20 or more | owner's | the generic path's threshold |
| an aligned read of the sample shows the same base (base quality 20 or more) | owner's | a clipped read never creates evidence alone |
| at most as many clipped reads as aligned variant reads | owner's | clipped reads cannot outnumber aligned ones |
| an aligned read of the sample shows the reference base too | added (§5) | clipped reads complete heterozygotes, never homozygous calls on their own |
| the read's mate is not in the locus; the read cap set nothing aside | added | one read per fragment; no read the cap did not rank |

The counted read joins the locus as a complete observation, at the clipped base's quality and the read's
mapping quality, so candidate selection, the likelihoods and the artifact tests treat it as an aligned read.
**The psp format does not change.** The switch: `PVC_SOFTCLIP=off` restores the walk without the rule;
`PVC_SOFTCLIP=capped` drops the reference-read condition. Two variables exist only for measurement:
`PVC_SOFTCLIP_MIN_MATCH` (the floor) and `PVC_SOFTCLIP_ENDS=five` (only the clip at the read's 5′ end).

## 3. How much of the clip to check

The owner suggested a floor of about five matching clipped bases besides the variant. Measured first on the
reads alone, before pvc's prior and penalties: chr20:10–20 Mb at 10x (`tmp/dv_gap/.../chr20_10M.bam`), sites
with exactly one aligned variant read (MAPQ and base quality 20 or more) and a soft-clipped read showing the
same base at base quality 20 or more, every other clipped base matching the reference, inside GIAB v4.2.1's
benchmark regions. Sites by the number of matching clipped bases on the best clipped read:

| matching clipped bases besides the variant | true | false | near a truth variant |
|---|---|---|---|
| 0 (the clip is the variant base alone) | 16 | 8 | 3 |
| 1–2 | 38 | 7 | 4 |
| 3–4 | 25 | 5 | 0 |
| 5 or more | 1 | 0 | 0 |

The mapper (BWA-MEM here) clips when the mismatch is within a few bases of the read's end, so the clips that
carry real substitutions are short. **A floor of five would keep 1 site in 80**: the rule would do nothing.
Lengths 1 to 4 have the same ratio of true to false (about 5 to 1), so a higher floor loses true sites without
cleaning the rest. A floor of one removes the bin where nothing is checked, which has the worst ratio (2 to 1).

The read's end separates better than length. Of the same sites, those whose clip is at the read's 5′ end
(where sequencing starts) were 45 true and 1 false; at the 3′ end, 35 true and 19 false. After pvc's prior and
penalties the difference mostly disappears (below), so the built rule uses both ends.

**After pvc's prior and artifact penalties**, same 10 Mb, one run each (generate-psps, estimate-parameters on
the arm's own psps, call-from-psps), single-base SNPs scored with the genotype required to match. Changes
against the walk without the rule (capped form, no reference-read condition):

| clip used | floor | fitted: true / false SNPs / wrong genotype | built-in defaults: true / false / wrong genotype |
|---|---|---|---|
| 5′ end | 0 | +45 / 0 / 0 | +38 / 0 / +1 |
| 5′ end | 1 | +34 / 0 / 0 | +29 / 0 / +1 |
| 5′ end | 3 | +7 / 0 / 0 | +6 / 0 / 0 |
| 5′ end | 5 | 0 / 0 / 0 | 0 / 0 / 0 |
| both ends | 0 | +87 / +3 / 0 | +82 / +4 / +1 |
| **both ends** | **1** | **+67 / +1 / 0** | **+62 / +2 / +1** |

Both ends with a floor of one is the default.

## 4. HG002 chromosome 20 at 3x, 10x and 30x

Whole chromosome 20, single-base SNPs in GIAB's benchmark regions (71,333 truth SNPs), genotype required to
match. Each arm generated its own psps and fitted its own parameters; "defaults" is `--defaults` on the same
psps. Columns: the change each arm makes against the walk without the rule. **The default rule** is both clip
ends, a floor of one matching base, and the reference-read condition. "Capped" is the owner's rule as stated
(no reference-read condition); "5′ end" is the capped rule using only the clip at the read's 5′ end.

| depth | parameters | without the rule: true / false / wrong genotype | default rule: Δtrue / Δfalse / Δwrong genotype | capped | capped, 5′ end only |
|---|---|---|---|---|---|
| 3x | fitted | 30,040 / 434 / 7,611 | **+592 / +9 / −1** | +1,240 / +12 / −20 | +689 / +7 / −25 |
| 3x | defaults | 33,751 / 614 / 4,087 | **+584 / +7 / +1** | +1,049 / +10 / +162 | +566 / +5 / +93 |
| 10x | fitted | 66,478 / 430 / 487 | **+377 / +19 / +2** | +389 / +20 / +7 | +217 / +10 / +4 |
| 10x | defaults | 66,834 / 799 / 488 | **+348 / +19 / +1** | +359 / +21 / +5 | +201 / +7 / +3 |
| 30x | fitted | 70,220 / 215 / 35 | **+31 / +9 / −2** | +31 / +9 / −2 | +18 / +2 / −2 |
| 30x | defaults | 70,309 / 266 / 40 | **+22 / +6 / 0** | +22 / +6 / 0 | +16 / +5 / −1 |

**Missed SNPs at equal false calls.** Each arm's QUAL swept over its written calls, read at the false-plus-
wrong-genotype count of the walk without the rule (its full call set):

| depth | parameters | without the rule | default rule | capped | capped, 5′ end only |
|---|---|---|---|---|---|
| 3x | fitted | 41,293 | 40,701 | 40,053 | 40,604 |
| 3x | defaults | 37,582 | 36,999 | 36,696 | 37,098 |
| 10x | fitted | 4,855 | 4,481 | 4,472 | 4,641 |
| 10x | defaults | 4,499 | 4,152 | 4,141 | 4,298 |
| 30x | fitted | 1,113 | 1,102 | 1,102 | 1,095 |
| 30x | defaults | 1,024 | 1,008 | 1,008 | 1,012 |

What the tables say:

- **At 10x** the default rule gives 377 more true SNPs for 19 more false ones with the fitted parameters (20
  true for each false), and at equal false calls it misses 374 fewer SNPs (4,855 → 4,481). The capped rule is
  almost the same here: few sites at 10x lack a reference read.
- **At 3x** the default rule gives 584 to 592 more true calls for 7 to 9 false ones and no more wrong
  genotypes. The capped rule gives about 450 to 650 more true calls, nearly all homozygous, but with the
  built-in parameters also 162 more wrong genotypes (§5).
- **At 30x** the gain is small, 22 to 31 true calls for 6 to 9 false, one false for every three or four true.
  That is inside the owner's stop condition (false at most half the true) but the weakest corner. Most of the
  false ones come from 3′-end clips: using only the 5′ end, the capped rule adds 18 true for 2 false.
- **The stop conditions do not apply.** False calls added are at most 9 against 22 true or more at every depth,
  and nothing is searched or moved.
- **With the fitted parameters at 3x the whole call set moves** (lost and gained calls in the thousands, net
  change in the table), because each arm fits its own parameters on its own psps. The defaults rows isolate the
  rule.

The 10 Mb measured in the dv_gap report as 80 true and 20 false before pvc's prior and penalties gives, after
them, 67 true and 1 false with the capped rule (§3): the prior and the penalties remove most of the false
sites.

## 5. Homozygous calls: why the reference-read condition

**The cap alone does not stop clipped reads making homozygous calls.** At a site with one aligned variant
read, one clipped variant read and no reference read, the cap allows the clipped read (one clipped against one
aligned), and the site becomes a homozygous call on two reads. Homozygous SNP calls on few reads added by the
capped rule, HG002 chr20, built-in parameters, by the sample's reads for REF and ALT (AD):

| depth | REF / ALT reads | right | truth heterozygous | no truth variant |
|---|---|---|---|---|
| 3x | 0 / 2 | 457 | 157 | 3 |
| 3x | 1 / 2 or 1 / 3 | 0 | 3 | 0 |
| 10x | 0 / 2 | 11 | 4 | 0 |
| 30x | — | 0 | 0 | 0 |

**Are they worse than pvc's own two-read homozygous calls?** No. The walk without the rule, at 3x with the
built-in parameters, writes 8,412 homozygous calls on 0 REF and 2 ALT aligned reads: 6,001 right, 2,364 at true
heterozygotes, 44 at no variant, 71 in 100 right. The clipped-completed ones are 74 in 100 right (457 of 617).
A clipped base behaves like an aligned one.

**Proposed: the reference-read condition** — count clipped reads only where an aligned read of the sample
also shows the reference base. With it, the rule adds no homozygous call on 0 REF and 1 to 3 ALT reads at any
depth (one homozygous call at a true heterozygote with 1 REF and 2 ALT reads, at 3x), and keeps the heterozygotes it
completes: 584 true at 3x with the defaults, against 595 heterozygous true calls from the capped rule. It
gives up the 457 right homozygous calls to avoid the 160 wrong genotypes and 3 false calls. pvc's standing
preference, that no call beats a wrong call, decides it: each of the 160 is a wrong genotype where there was no
call, while each of the 457 was a missing call. The condition is the built default; `PVC_SOFTCLIP=capped` is the
owner's rule as stated, if the 3x homozygous calls are wanted after all.

At 10x and 30x the two forms differ by 11 true calls and at most 5 wrong genotypes or false calls (the first
table), so the choice matters only at low depth.

## 6. Tomato

No truth here, so the question is what changes, and above all whether clipped reads make new homozygous calls
on few reads. Measured with the capped rule (no reference-read condition), the more permissive form, so the
default rule changes at most this much.

| data | stored loci that change (inspect-psp, every sample) | records added | genotypes changed (built-in parameters) |
|---|---|---|---|
| SRR7279529 alone, about 3x | 0 | 0 | 0 (fitted and defaults) |
| 63 accessions thinned to about 3x | 10 loci in 9 samples | 0 | 1: a heterozygote becomes homozygous on 4 or more variant reads |
| 63 accessions, full depth | 38 observation rows in 19 samples | 0 | 0 |

**No new homozygous call on 1 to 3 variant reads, and no new heterozygote, in any tomato set.** The one
locus inspected (SL4.0ch05:54,382,497, one accession at 3x) gained a fourth T read where three aligned reads
already showed T and none showed C.

**Why almost nothing: the aligner.** The tomato reads were aligned with minimap2 `-x sr`, which extends an
alignment through a single mismatch near the read's end and soft-clips only where two or more mismatches
accumulate. In SL4.0ch01's first benchmark region at full depth every clip of six bases or fewer holds two or
more mismatches; over SRR7279529's 8 Mb no site has a clip with exactly one mismatch, a matching base besides
it, and an aligned read showing the same base (`clip_sites.py`). The HG002 reads were aligned with BWA-MEM,
which clips a single near-end mismatch. So the rule recovers reads the way BWA-MEM loses them; on minimap2
alignments there is little to recover, and the tomato runs cannot test its behaviour at low depth in a cohort.
That case is covered only by HG002 at 3x (§4, §5).

The cohort runs were called with `--defaults` only: their psps differ in at most 38 rows out of millions, so
a refit would move the parameters by nothing measurable.

## 7. Cost

`generate-psps`, HG002 chr20 at 30x, one sample, the committed build, run twice each way on the laptop while
other sessions were also running (so wall time is noisy; CPU time is steadier):

| | wall time | CPU time | peak memory |
|---|---|---|---|
| rule off | 233 s, 204 s | 258 s, 260 s | 420 MB, 422 MB |
| rule on | 235 s, 263 s | 296 s, 308 s | 422 MB, 420 MB |

**About 17% more CPU time for the walk at 30x (259 s → 302 s), no change in memory.** The build first measured
spent 21% more (251 s → 307 s); most of the difference was the walk scanning the whole queue of held loci at
every step, which the committed build replaces with a read of its front (the psps it writes are identical:
`inspect-psp` tables of the 10x psps match byte for byte). The rest is the hold itself: at 30x every column
where an aligned read shows a base-quality-20 mismatch waits 300 bases, and its release reads every active and
kept read. Not optimised further. At 3x and 10x the difference was within the run-to-run noise (3x: 30 s off
against 41 s on; 10x: 65 s against 58 s, one run each). The later steps, `estimate-parameters` and
`call-from-psps`, are unchanged within noise.

## 8. Method and files

- **Reads.** `tmp/inputs/chr20/HG002.30x.seed42.bam` (main checkout), thinned with `samtools view -s 42.333`
  (10x) and `-s 42.1` (3x). Whole chromosome 20.
- **Truth.** GIAB HG002 v4.2.1 (`benchmarks/giab/all_bench_regions/`), its benchmark regions without the
  inconsistent ones. Single-base SNPs only, genotype required to match: a wrong genotype counts as one false and
  one missed. A record with any filter but PASS counts as not written.
- **Runs.** Per arm: `generate-psps`, `estimate-parameters` on that arm's psps, `call-from-psps` with the fitted
  file and with `--defaults`, 4 threads, native macOS build of the branch.
- **Tomato.** The 63 accessions over tomato1's 80 regions (8 Mb) at full depth
  (`tmp/code_quality_oracle/in/tomato/*.bench.cram`), the same thinned to about 3x
  (`pop_var_caller-candidate/tmp/tom/in_x3`), and SRR7279529 alone (about 3x).
- **Scripts** (worktree `tmp/softclip/scripts/`, not committed): `clip_length.py` (§3 first table),
  `hg002.sh`, `hg002_all.sh`, `variants10.sh`, `tomato.sh`, `second.sh`, `fourth.sh`, `fifth.sh` (runs),
  `score.py` (§4), `homcheck.py` (§5), `tomcmp.py`, `clip_sites.py` (§6). Runs in `tmp/softclip/runs/`.
