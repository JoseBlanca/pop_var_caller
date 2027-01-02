# The base-quality multiplier's denominator, verified (2026-12-06)

> Copied on 2027-01-02 from branch `multiplier-check` (commit 8c4d0a28), which was not merged. The multiplier it examines is no longer fitted: since the base-quality recalibration, in `main` since 2027-01-02, calling uses 1 and a measured error for each stated quality ([`base_quality_recalibration.md`](../ng/spec/base_quality_recalibration.md) §3.4). See [`todo.md`](../todo.md), topics 2 and 9.

Branch `multiplier-check`, from `candidate-main` at `eca1d428`. Caller behaviour unchanged: this adds one
unit test, four analysis scripts and this report.

**The question.** pvc multiplies every read's reported error probability by one number per read group, the
*multiplier* (`scale` in the code), chosen so that the errors the model expects match the error rate the
parameter pre-pass measures for that read group. The code computes it as
`fitted error rate ÷ geometric mean of the reads' minted error` (`from_fitted_rate`,
`src/calling/likelihood/mod.rs`; `MintedReadErrors::mean_error_probability`,
`src/parameter_estimation/calibration.rs`). A later analysis said the denominator should be the
**arithmetic** mean. Which is right?

---

## 1. The answer

**The arithmetic mean is right and the geometric mean is wrong, and the gap is a factor of 5 to 12.** The
denominator should be the arithmetic mean of each read's **raw base-quality** error, `10^(−BQ/10)`, over the
same reads the fitted rate counts: every admitted read at every ordinary position, both mates of an
overlapping pair at their own quality, with no mapping-quality or misplacement term.

The decisive numbers:

| data | correct multiplier | pvc today (geometric) | arithmetic, raw base quality | how "correct" is known |
|---|---|---|---|---|
| synthetic reads, qualities exact by construction, no overlapping mates | **1** | **4.20** | 0.835 with pvc's fitted rate; **1.002** with the true rate | the reads were generated at those error rates |
| the same, plus 13% of read-positions in overlapping mates, 5% of pairs at mapping quality 25, 3% of pairs from a 1%-diverged copy | **1** | **3.02** | **1.012** | as above |
| HG002, 30×, chromosome 20, GIAB-confident positions away from any truth variant | **0.665** (mismatches seen ÷ errors claimed) | **6.04** | 0.522 with pvc's fitted rate; 0.665 with the rate measured against the truth | measured against GIAB v4.2.1 |

**But do not ship the corrected denominator on its own** (§9, added later the same day): on HG002 it
makes calls *worse* at 10× and 30× at equal false SNPs (296 and 225 more missed), because today's
overcharging stands in for repeated errors at a position, which the model does not otherwise handle.

So on HG002 at 30× pvc today charges every read about **9 times** the error the GIAB truth says it has
(6.04 against 0.665). Every quality bin is overcharged, by 3.5× at Phred 41 up to 14.6× at Phred 10 to 19
(§6.2).

**Two further findings, both smaller and both open:**

- **The fitted rate itself comes out low in two of three tests**: 0.834 of the true rate on the first
  synthetic sample, and 0.79 of the rate GIAB says on HG002 (1.886 against 2.400 errors per thousand bases).
  It was within 1.6% on the second synthetic sample. That is a property of the fit, not of the
  denominator, and it is why "arithmetic with pvc's fitted rate" (0.522) sits below the measured 0.665 on
  HG002 (§6.3).
- **One multiplier cannot calibrate every quality bin**, because the reads' qualities are wrong by
  different factors at different qualities: on HG002 Phred 35 bases are wrong 0.43 times as often as they
  claim and Phred 41 bases 1.75 times. The arithmetic multiplier makes the total right; it then charges Phred
  41 bases 0.30 of their real error (§6.2).

---

## 2. What the fitted rate measures, and what the model charges

### 2.1 The numerator: a count of wrong reads over reads

The SNP/indel pre-pass fits, per read group, the probability that a read over a reference copy at an
ordinary position shows some other base (`parameter_prepass_generic.md` §2; `ordinary_error_rate` in the
parameters file; `sequencing_error_rates` in `src/parameter_estimation/joint/fit.rs`). Its data are the
census: at each selected single-base position, each read group's depth and its counts of non-reference
reads (`add_generic`, `src/parameter_estimation/joint/census/writer.rs`). **Every admitted read counts, at
its own base**: both mates of an overlapping pair are in the depth and in the allele counts, whatever the
mate-overlap rule later does to their qualities, and so is a read with a poor mapping quality. Base quality
is not in the census at all.

A second class of site, *mismapped*, takes positions whose non-reference counts are too high for one rate
(`parameter_prepass_generic.md` §2.1). The multiplier uses the ordinary-class rate.

Within the ordinary class the reads are independent and each is wrong with its own probability `p_i`, so the
maximum-likelihood rate is the share of read-positions that are wrong, whose expectation is

```text
fitted rate  ≈  (1/N) Σ p_i          — the arithmetic mean of the reads' true error probabilities
```

This was checked, not assumed: on the second synthetic sample the fit returned 1.169 per thousand against
1.151 per thousand generated, and assigned the diverged copy's reads (at 36 per thousand) to the mismapped
class.

### 2.2 What the model charges a read

The SNP/indel likelihood charges each read `ε = min(scale × ε_minted, ½)` for being wrong and `1 − ε` for
being right (`read_likelihoods.md` §3.3, amended 2026-10-31). Reads that showed the same allele in the same
read group are pooled into one observation, and the observation carries `q_sum = Σ ln ε_minted` over its
`n` reads; the model charges each of them `exp(q_sum / n)`.

**For the reads the genotype calls errors, that pooling is exact**: `n · ln(scale · exp(q_sum/n)) =
Σ ln(scale · ε_i)`, the product of each read's own scaled error. So the model charges every read its own
error times the multiplier. The geometric mean inside one observation is a compression, not a different
charge.

### 2.3 The scale that makes the model calibrated

"Calibrated" means: over a read group's reads at positions with no variant, the number of reads the model
expects to be wrong equals the number that are. Expected wrong reads under the model are
`Σ scale · ε_i`, which is linear in each read's `ε`, so

```text
scale · Σ ε_i  =  Σ p_i      ⇒      scale  =  fitted rate ÷ arithmetic mean of ε
```

over the reads the fitted rate counted. The likelihood says the same: the scale that maximises the model's
own per-read likelihood `Π (scale·ε_i)^wrong (1 − scale·ε_i)^right` satisfies the same equation to first
order. On the reads measured here the two agree to within 1.3% (0.665 against 0.673 on HG002; 1.002
against 1.003 on the first synthetic sample).

The geometric mean gives `fitted rate ÷ geometric mean = scale_true × (arithmetic mean ÷ geometric mean)`.
The geometric mean is below the arithmetic one whenever qualities vary at all, so the geometric scale
**always overcharges, by exactly the ratio of the two means**: 5.16 on the synthetic mix, 12.4 on HG002's
raw qualities.

## 3. Where the 2026-08-24 argument goes wrong

`read_likelihoods.md` §3.2 (the 2026-08-24 amendment), the module documentation of `calibration.rs` and
`ng_prereq_closeout_two_averages_2026-08-24.md` give two reasons for the geometric mean.

**Reason 1, "the model charges an observation `exp(q_sum / num_obs)`, so a scale built from an arithmetic
mean and applied to a geometric one would not make the calibrated property hold."** The step that fails is
treating the read group's geometric mean as something the model charges. It is not: no observation is ever
charged the read-group-wide geometric mean. Each observation is charged the geometric mean of *its own*
reads, and §2.2 shows that this equals charging each read its own error. The property "scale × geometric
mean of the read group = fitted rate" is therefore not a statement about any number of wrong reads,
expected or observed. The quantity that is — expected wrong reads — is a sum of per-read probabilities, and
its per-read average is the arithmetic mean.

The amendment also says the arithmetic mean "was not a choice at all, because nowhere in the model does a
per-read `ε` survive to be averaged that way." That is a statement about where the sum can be collected, not
about which sum is right. The walk mints each read's error one read at a time
(`minted_ln_read_error`, `src/locus_generation/pileup/open_record.rs`), so the arithmetic sum can be
collected where the logarithmic one is. It costs an accumulation; it does not change the answer.

**Reason 2, "the arithmetic mean is mostly a measurement of how often mates overlap."** The measurement is
right and this report repeats it: on HG002 at 30×, the 1.1% of read-positions that the mate-overlap rule sets
to Phred 0 (error probability exactly one) are **75%** of the arithmetic sum of the minted errors (73% at
300× in the 2026-08-24 report). But that is a reason to leave those reads out of the denominator — or, as
§4 recommends, to use the qualities the reads arrived with — not a reason to switch to the geometric mean.
The geometric mean does not handle them either: a silenced read adds zero to the log sum and one to the
count, so it moves the denominator by an amount that depends on the library's insert size.

## 4. Which reads belong in the denominator

The rule is: **the same reads, at the same qualities, that generated the errors the fitted rate counts.**

- **Overlapping mates.** The census counts both mates, each at its own base. The mate-overlap rule then
  rewrites the qualities for calling: on agreement one mate gets the sum of the two qualities and the other
  Phred 0; on disagreement the better one keeps 0.8 of its quality and the other Phred 0
  (`resolve_mate_overlap_at_pos`, `src/locus_generation/pileup/genome_walk.rs`). Neither rewritten number
  is the probability that generated the base the census counted; the raw quality is. **So both mates go in,
  at their raw quality.** On the second synthetic sample, where 13% of read-positions are in overlaps, this
  gives 1.012; leaving the silenced mates out but keeping the rewritten qualities of the rest gives 1.089;
  keeping everything at its minted value gives 0.016.
- **Reads whose minted error is set by mapping quality or by misplacement.** A read's minted error is the
  larger of its base error and its *placement* error: mapping quality, or the misplacement probability the
  read look-ahead computes from the read's unexplained mismatches (`src/read/misplacement.rs`, merged with
  the DV-gap fixes). A placement error is the chance the read came from another copy, and **a misplaced
  read does not show a mismatch at a given position unless the two copies differ there** — with 3 in 100
  divergence (the model's own `X`), a read misplaced with probability `m` shows a mismatch with probability
  about `0.03 m`, not `m`. The pre-pass also puts positions where such reads pile up into its mismapped
  class. So the placement term does not belong in a denominator that is calibrated against the
  ordinary-class rate, and including it biases the scale down: by 4% in HG002's confident regions (minted
  arithmetic mean 3.800 against 3.647 per thousand without placement-dominated reads), by 28% over all of
  chromosome 20's non-repeat ground (4.857 against 3.807), and by a factor of 4.8 on the second synthetic
  sample (0.202 against 0.962).

  The misplacement term also makes leaving such reads *out* wrong, because it is computed from the read's
  mismatches: a read with two sequencing errors gets a misplacement of about one in a thousand. Dropping
  reads on that basis drops reads selected for having errors, which pulled the first synthetic sample to
  0.971 instead of 1.000. **Using the base-quality term alone, for every read, avoids both biases.**
- **Reads below the admission thresholds** (mapping quality under 20, duplicates, and the other filters of
  `read_filtering.md` §3) are in neither the census nor the denominator, which is right as long as both use
  the same filter — they do, because both run off the walk.
- **Repeat tracts and partial reads** stay out, as now: the census's generic rate is fitted at ordinary
  positions from complete observations.

**This makes the denominator independent of the library's insert size and of the misplacement model**,
both of which move today's geometric denominator. It stays well defined at one sample and at a thousand
(it is per read group), and at three reads a position as at three hundred (it is a sum over read-positions;
the census's depth cap at 124 re-weights deep positions, which the 2026-08-24 report measured at 2.7% for
the geometric mean at 300×; the arithmetic mean has not been measured there).

## 5. The synthetic test

### 5.1 What was built

`scripts/multiplier_check/simulate_known_quality_reads.py` writes a random 3 Mb genome with a heterozygous
SNP at one position in 2,000, and 300,000 read pairs of 2 × 150 bases at 30×. Every base's quality is drawn
from a fixed mix — Phred 20 one time in ten, Phred 35 three times, Phred 40 six times — and the base is then
misread, to one of the three other bases, with exactly the probability its quality claims. **So the
qualities are exact and the correct multiplier is 1.** The generated truth confirms it: 104,064 misread
bases among 89,954,822 read-positions away from the SNPs, a rate of 1.1568 per thousand against a claimed
arithmetic mean of 1.1546 per thousand.

The BAM went through pvc's own pre-pass, unchanged: `pvc repeat-catalog`, `pvc generate-psps`,
`pvc estimate-parameters`, built from this branch. The multiplier is read from the parameters file pvc
wrote.

Two samples:

- **A**: inserts of 500 ± 50 bases (no overlapping mates), every read at mapping quality 60.
- **B**: inserts of 300 ± 50 bases, so 13.2% of read-positions lie in an overlap (6.6% kept, 6.6% silenced);
  5% of pairs placed correctly but given mapping quality 25; 3% of pairs drawn from a copy of the genome
  differing at 1% of positions and placed at the original locus with mapping quality 25.

### 5.2 Result

Each candidate denominator's multiplier, using the rate pvc fitted:

| denominator | A | B |
|---|---|---|
| **geometric mean of the minted error — pvc today** | **4.197** | **3.022** |
| arithmetic mean of the minted error, every read | 0.800 | 0.016 |
| arithmetic, minted error, silenced mates left out | 0.800 | 0.202 |
| arithmetic, minted error, silenced and placement-dominated reads left out | 0.827 | 0.962 |
| **arithmetic mean of the raw base-quality error, every admitted read** | **0.835** | **1.012** |
| *the same with the true rate instead of the fitted one* | *1.002* | — |

pvc's fitted rates: A 0.9645 per thousand (true 1.1568; the fit's own standard error is 3.4 per thousand,
so it reports the rate as not determined, and it gave 38% of positions to a mismapped class at 1.46 per
thousand), B 1.1689 per thousand (true 1.151 for ordinary reads; mismapped class at 36 per thousand).

**On A the geometric denominator gives 4.2 where the answer is 1; on B 3.0.** The raw-quality arithmetic
denominator gives 1.012 on B and 1.002 on A once the fit's 17% shortfall on A is taken out. B's lower
geometric figure is not B being closer: its silenced mates and its mapping-quality-25 reads raise the
geometric mean, which lowers the scale by an amount that has nothing to do with chemistry.

### 5.3 The analysis reproduces pvc's own denominator

The per-read numbers above come from `hg002_claimed_vs_observed.py`, which reimplements pvc's read filter,
mate-overlap rule and misplacement model in Python, because pvc pools reads before any per-read error is
visible. It reproduces pvc's denominator: on sample A, over the same 83,481,049 read-positions, its
geometric mean is 2.299 × 10⁻⁴ against pvc's 2.2980 × 10⁻⁴ (from `pvc dev inspect-psp`, summing `q_sum`
and `num_obs`); on B 3.859 × 10⁻⁴ against 3.869 × 10⁻⁴. On HG002 it gives 3.128 × 10⁻⁴ against pvc's
3.122 × 10⁻⁴ (pvc's position set is slightly different).

Without the misplacement term the reimplementation was 2.7% off on A and 11% off on B. That is how the
misplacement term's presence in the mint was found: pvc's per-position `q_sum` differed from the raw
qualities by single reads charged Phred 30 instead of 40 — reads carrying two sequencing errors elsewhere.

### 5.4 The unit test

`accurate_base_qualities_need_a_scale_of_one_and_the_geometric_denominator_gives_five`
(`src/calling/likelihood/mod.rs`) states the core of this in a second: 4,000,000 reads from the same quality
mix, wrong exactly as often as their qualities claim. It asserts that the model's own per-read likelihood
is highest within 4 in 100 of a multiplier of one, that fitted rate ÷ arithmetic mean lands within 0.004 of
that best value and charges exactly as many wrong reads as there are, and that `from_fitted_rate` returns
between 4.5 and 6 — the ratio of the two means. It pins the defect rather than endorsing it: the last
range is the assertion to flip when the denominator changes.

## 6. HG002: claimed against observed error

### 6.1 What was measured

`HG002.30x.seed42.bam`, chromosome 20, all 64.4 Mb (Illumina HiSeq 2500, Novoalign, qualities from 2 to
41). Counted: every aligned base of every read pvc admits, inside the GIAB v4.2.1 confident regions
(`HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed`), more than 10 bases from any truth record and
from any STR segment of the repeat catalog. A base differing from the reference there is taken as a read
error. That is **1,403,381,205 read-positions and 3,368,419 mismatches, 2.400 per thousand**.

pvc's pre-pass on the same BAM and chromosome (this branch) fitted an ordinary-class rate of **1.8855 per
thousand** and a multiplier of **6.039**, so its geometric denominator is 3.122 × 10⁻⁴.

### 6.2 By quality

Over every admitted read at its raw quality (the recommended denominator's reads):

| raw base quality | share of bases | share of claimed error | share of mismatches | observed ÷ claimed | charged ÷ observed at 6.04 (today) | charged ÷ observed at 0.522 (arithmetic) |
|---|---|---|---|---|---|---|
| 2 to 9 | 1.2% | 66.8% | 77.0% | 0.77 | 7.9 | 0.68 |
| 10 to 19 | 1.9% | 21.6% | 13.4% | 0.42 | 14.6 | 1.26 |
| 20 to 29 | 5.8% | 5.0% | 3.3% | 0.44 | 13.7 | 1.18 |
| 30 to 34 | 17.5% | 2.7% | 1.8% | 0.44 | 13.7 | 1.18 |
| 35 | 26.5% | 2.3% | 1.5% | 0.43 | 13.9 | 1.20 |
| 36 to 37 | 12.3% | 0.8% | 0.8% | 0.69 | 8.7 | 0.75 |
| 38 to 40 | 16.9% | 0.6% | 1.1% | 1.30 | 4.7 | 0.40 |
| 41 | 18.0% | 0.4% | 1.0% | 1.75 | 3.5 | 0.30 |
| **all** | 100% | 100% | 100% | **0.665** | | |

(Arithmetic mean claimed 3.609 per thousand; geometric 0.2906 per thousand; ratio 12.4.)

**Read the last two columns as "how many times its real error each bin is charged".** Today every bin is
charged 3.5 to 14.6 times its real error. With the arithmetic multiplier from pvc's fitted rate, the bins
below Phred 36 are within 0.68 to 1.26 of their real error, and Phred 38 to 41 — 35% of the bases — are
charged 0.30 to 0.40 of it. A single multiplier cannot do better: the qualities are miscalibrated by a
factor that rises with quality, and the arithmetic mean is set mostly by the 1.2% of bases below Phred 10,
which carry two thirds of the claimed error.

**The earlier figures, checked independently.** The 10× analysis (`dv_gap_snp_breakdown_10x_2026-12-06.md`
§4.4, chromosome 20 at 12 to 14 Mb, mapping quality 50 or more, 5 bases from truth) found errors 0.69 of
what the qualities claim, Phred 35 2.4 times better than claimed and Phred 41 1.5 times worse. Here, over
the comparable reads — outside any mate overlap and with base quality setting the minted error — the
figures are 0.657 overall, Phred 35 2.6 times better (0.383) and Phred 41 1.46 times worse. **Confirmed**,
within 5%.

### 6.3 The multiplier each denominator gives

| denominator, over HG002's confident positions | arithmetic mean | geometric mean | with pvc's rate (1.886 per thousand) | observed ÷ claimed |
|---|---|---|---|---|
| minted error, every admitted read (what pvc sums today) | 14.96 per thousand | 0.302 per thousand | 0.126 (arith.) / **6.25 (geom.)** | 0.160 |
| minted error, silenced mates left out | 3.800 | 0.275 | 0.496 / 6.85 | 0.631 |
| minted error, silenced and placement-dominated reads left out | 3.647 | 0.290 | 0.517 / 6.50 | 0.657 |
| **raw base-quality error, every admitted read** | **3.609** | 0.291 | **0.522** / 6.49 | **0.665** |

Every arithmetic choice that leaves out the silenced mates lands between 0.50 and 0.52 with pvc's rate and
between 0.63 and 0.67 against the truth. Every geometric choice lands between 6.2 and 7.1. With the
likelihood's cap at one half applied and the scale chosen to maximise the per-read likelihood instead, the
raw-quality figure is 0.673.

**Why 0.522 and not 0.665.** pvc's fitted rate, 1.886 per thousand, is 0.79 of the mismatch rate at
GIAB-confident positions, 2.400. The census positions are pvc's own selection, not GIAB's, and the fit gives
some positions to its mismapped class; mismatches below Phred 10 — 77% of all mismatches — cluster in
particular sequence contexts, which is the kind of excess that class absorbs. On synthetic sample A, where
nothing clusters, the fit was 0.834 of the truth; on B it was 1.016. **So part of the 0.79 is the fit and
not the data, and it is not resolved here**; it is a question about the numerator, separate from this
report's.

## 7. What changes, and what it would take

**The defect is in the denominator, and the correction is to divide the fitted rate by the arithmetic mean
of `10^(−BQ/10)` over every admitted read at every ordinary position, at the quality the read arrived
with.** On HG002 at 30× that moves the multiplier from 6.04 to 0.52; on the synthetic samples from 4.2 and
3.0 to 0.84 and 1.01.

The cheapest exact way to collect it, and one that keeps the determinism the current fixed-point sum was
built for: **a per-read-group histogram of raw base qualities**, 94 integer counters (Phred 0 to 93), filled
in the walk where each read's base is minted, before the mate-overlap rule rewrites it. Integer counts add
exactly in any order, the arithmetic mean is `Σ count_q · 10^(−q/10) / Σ count_q`, and the geometric one
can still be read off it. Where in the walk to count, and the psp census format change it implies, are
implementation questions for the owner.

**Measured afterwards (§9): the correction alone makes calls worse at 10× and 30×**, and it needs the
fit's second class of site in calling, or an equivalent, to ship.

**Not done here, and each has a size above:**

- The fitted rate is low by 17% on one synthetic sample and possibly 21% on HG002 (§6.3).
- One multiplier undercharges the best bases about threefold on HG002 (§6.2). Fixing that needs either a
  per-quality calibration — which `parameter_prepass_generic.md` §2 rejected for the fit, for reasons that
  still hold — or a second parameter.
- The calling-side effect of the corrected multiplier was not measured here. The 10× analysis measured
  multipliers of 2.0, 1.0 and 0.69 on 10 Mb of HG002 at a matched false-call count and found the difference
  small (§5 of that report).

## 8. How to reproduce

Scripts are in `scripts/multiplier_check/`; scratch went to the worktree's `tmp/`.

```bash
# synthetic sample (A: defaults; B: insert_mean=300 low_mapq_fraction=0.05 paralog_fraction=0.03 seed=2)
uv run --no-project --with numpy python -I scripts/multiplier_check/simulate_known_quality_reads.py tmp/synthA/sim seed=1
samtools sort -o tmp/synthA/sim.bam tmp/synthA/sim.sam && samtools index tmp/synthA/sim.bam && samtools faidx tmp/synthA/sim.fa
scripts/dev.sh target-container/release/pvc repeat-catalog --reference $PWD/tmp/synthA/sim.fa
scripts/dev.sh target-container/release/pvc generate-psps --reference $PWD/tmp/synthA/sim.fa \
    --alignment $PWD/tmp/synthA/sim.bam --output-dir $PWD/tmp/synthA/psps
scripts/dev.sh target-container/release/pvc estimate-parameters --reference $PWD/tmp/synthA/sim.fa \
    --psp $PWD/tmp/synthA/psps --output $PWD/tmp/synthA/params.toml
uv run --no-project --with numpy python -I scripts/multiplier_check/synthetic_truth_files.py tmp/synthA/sim
bgzip tmp/synthA/sim.truth.vcf && tabix tmp/synthA/sim.truth.vcf.gz
uv run --no-project --with pysam --with pyarrow --with numpy python -I scripts/multiplier_check/hg002_claimed_vs_observed.py \
    tmp/synthA/sim.bam tmp/synthA/sim.fa tmp/synthA/sim.truth.vcf.gz tmp/synthA/sim.bed \
    tmp/synthA/sim.fa.repeats.parquet sim 1 3000000 tmp/synthA/tally.npz
uv run --no-project --with numpy python -I scripts/multiplier_check/summarise_claimed_vs_observed.py \
    tmp/synthA/tally.npz --fitted-rate <ordinary_error_rate from params.toml> --pvc-gm <rate ÷ multiplier>

# HG002: the same tally script on HG002.30x.seed42.bam, the GRCh38 analysis set from $HOME/genomes,
# HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz, ..._benchmark_noinconsistent.bed and the GRCh38 repeat
# catalog, run as four chunks of chromosome 20 (1-16200000, 16200001-32400000, 32400001-48600000,
# 48600001-64444167), then the summary over the four outputs with --fitted-rate 1.8855434057146723e-3.
```

The unit test: `cargo test --lib calling::likelihood::tests::accurate_base_qualities`.

---

## 9. What per-quality recalibration could gain: an upper bound from the truth

*Added later on 2026-12-06, same branch.* The owner likes per-quality recalibration;
`parameter_prepass_generic.md` §2 rejected a quality axis in the fit. Before designing around that, this
measures the size of the prize, using the GIAB truth to build qualities that are as accurate as a
recalibration could make them.

### 9.1 The answer

**Perfectly recalibrated qualities gain little over raw qualities at the same multiplier: at most 76 of
about 4,500 missed SNPs at 10×, and nothing that holds up at 3× or 30×. Indels gain about 50 of 1,500
missed at 10× and about 55 of 6,800 at 3×, and nothing at 30×.** In my view that is not worth the design
cost now (§9.6).

Missed calls when each arm is held to the same number of false calls (the smallest false count any arm
reaches at its default threshold, read off vcfeval's quality curve). The comparison asked for is **c
against b**: raw qualities at the arithmetic multiplier, against perfectly recalibrated qualities at a
multiplier of one.

| depth | SNPs missed, b → c | SNPs missed, with the fit's second class of site, b → c | indels missed, b → c | indels, with the second class, b → c |
|---|---|---|---|---|
| 3× | 37,811 → 37,803 (−8) | 37,728 → 37,729 (+1) | 6,838 → 6,781 (−57) | 6,839 → 6,781 (−58) |
| 10× | 4,828 → 4,786 (−42) | 4,540 → 4,464 (−76) | 1,563 → 1,508 (−55) | 1,531 → 1,494 (−37) |
| 30× | 783 → 718 (−65) | 638 → 645 (+7) | 207 → 215 (+8) | 203 → 209 (+6) |

(Out of 71,333 truth SNPs and 11,256 truth indels on chromosome 20's confident regions.)

**A larger finding, and a correction to §1 and §7: the arithmetic multiplier on its own makes calls
worse at 10× and 30×.** At equal false SNPs, pvc as it is today (arm a, multiplier about 6) misses
4,532 SNPs at 10× and 558 at 30×. With the arithmetic multiplier (b, about 0.5) it misses 4,828 and 783:
296 and 225 more. At 3× it misses 114 fewer. The overcharging the geometric multiplier does is standing
in for something the model lacks — errors that repeat at the same position, §9.5 — and taking it away
without replacing it costs calls. **So the denominator correction should not ship alone.** With the
fit's second class of site added (b with the second class), 10× recovers to 4,540 (8 more than a), 30×
to 638 (80 more than a), and 3× improves to 37,728 (197 fewer than a).

### 9.2 What was built

**The table.** Observed mismatch rate per reported base quality, measured with this report's tally rules
(§6.1: admitted reads, raw qualities, every overlap role, GIAB-confident positions more than 10 bases
from any truth record and from STR segments). It was measured on **other chromosomes from the same
source**: `HG002_reads_selected_100_rg.cram`, HG002 at 300× over the 100 benchmark regions — 94 on
chromosome 1, 6 on chromosome 2 — from the same Novoalign 300× alignment that the chromosome 20 BAM was
sampled from. That is 136,708,406 read-positions and 321,461 mismatches. A quality with fewer than 100
mismatches would have been pooled with its neighbours; none needed it. The recalibrated quality is
`round(−10 log10(observed rate))`, capped at 60 (`recal_table.py`).

The table transfers to chromosome 20: its observed rates match chromosome 20's own to within about a
third in every bin, and to within 15% at Phred 33 and above, where most bases are (Phred 35: 1.27 against 1.37 per 10,000; Phred 41: 1.25 against 1.39), and
after rewriting, chromosome 20's confident positions show 0.959 of the error the new qualities claim. In
effect the table spreads the low qualities out and compresses the high ones: Phred 10 becomes 14,
Phred 20 becomes 25, Phred 30 becomes 33, and Phred 34 to 41 all become 37 to 39.

**The reads.** Every base quality of `HG002.30x.seed42.bam` (chromosome 20) rewritten through the table
(`recalibrate_bam.py`), then thinned to 10× and 3× with `samtools view -s 7.3333` and `-s 7.1`. The raw
BAM was thinned with the same seeds, and the two thinned sets hold identical reads (checksums of name,
flag and position match).

**The arms.** Built from `candidate-main` as on this branch. For each depth and each set of qualities:
`generate-psps` over chromosome 20, `estimate-parameters` (4 threads), then `call-from-psps` with
`--min-site-quality 0 --hidden-dup-tag` so the quality threshold can be swept. Each arm's multiplier is
set by editing a copy of the fitted parameters file (`set_multiplier.py`), which the caller reads as it
reads any parameters file. That replaces the environment switch the request suggested: it needs no code
change, and the caller's default behaviour cannot be affected.

- **a**: raw qualities, the multiplier as fitted (geometric denominator): 4.41 / 5.98 / 6.04 at
  3× / 10× / 30×.
- **b**: raw qualities, fitted rate ÷ 3.737 per thousand, the arithmetic mean of raw base-quality error
  over chromosome 20's ordinary ground (§6): 0.374 / 0.500 / 0.505.
- **c**: recalibrated qualities, multiplier 1.
- **d**: recalibrated qualities, the multiplier as fitted: 6.32 / 8.56 / 8.65.
- **b and c with the second class of site**: the prototype `PVC_MIX=w,R` from the model-layer1 worktree
  (commits 3b7801f7, 93b14c1a, 70793642). Its three patches to `generic.rs` applied cleanly to this
  branch and were built into a separate target directory, **not committed**. `w` is the arm's own fitted
  mismapped share and `R` its mismapped rate over its ordinary rate: 0.0375 and 22.9 at 3×, 0.0126 and
  30.7 at 10×, 0.0122 and 32.4 at 30×.

The fit reads no base qualities, so the raw and recalibrated psps give identical fitted rates at each
depth (1.396 / 1.868 / 1.886 per thousand). Only the multiplier differs.

**Scoring.** `rtg vcfeval` 3.13 against GIAB v4.2.1 on chromosome 20's confident regions, scored on QUAL,
with records filtered `hiddenDup` left out as a default run drops them. A wrong genotype counts as a miss
and a false call, as vcfeval counts it. The "default" point is QUAL ≥ 1, call-from-psps's default.

### 9.3 Every arm, every depth

SNPs (71,333 in the truth). Missed and false at the default threshold, then missed at equal false calls:

| arm | 3× default | 3× equal false (4,686) | 10× default | 10× equal false (826) | 30× default | 30× equal false (141) |
|---|---|---|---|---|---|---|
| a raw, as fitted | 37,925 / 4,686 | 37,925 | 4,532 / 826 | 4,532 | 559 / 141 | 558 |
| b raw, arithmetic | 37,630 / 5,943 | 37,811 | 4,006 / 3,516 | 4,828 | 434 / 514 | 783 |
| c recalibrated, 1 | 37,632 / 5,438 | 37,803 | 4,015 / 2,928 | 4,786 | 440 / 451 | 718 |
| d recalibrated, as fitted | 37,894 / 4,730 | 37,928 | 4,430 / 830 | 4,433 | 544 / 141 | 542 |
| b + second class | 37,669 / 4,839 | 37,728 | 4,157 / 1,266 | 4,540 | 583 / 184 | 638 |
| c + second class | 37,715 / 4,714 | 37,729 | 4,216 / 1,126 | 4,464 | 609 / 151 | 645 |

Indels and other non-SNP records (11,256 in the truth):

| arm | 3× default | 3× equal false (916) | 10× default | 10× equal false (537) | 30× default | 30× equal false (87) |
|---|---|---|---|---|---|---|
| a | 6,820 / 921 | 6,845 | 1,518 / 540 | 1,554 | 200 / 87 | 200 |
| b | 6,814 / 920 | 6,838 | 1,505 / 546 | 1,563 | 195 / 94 | 207 |
| c | 6,782 / 916 | 6,781 | 1,486 / 542 | 1,508 | 195 / 94 | 215 |
| d | 6,783 / 917 | 6,793 | 1,493 / 539 | 1,505 | 200 / 89 | 202 |
| b + second class | 6,815 / 920 | 6,839 | 1,513 / 539 | 1,531 | 201 / 89 | 203 |
| c + second class | 6,782 / 916 | 6,781 | 1,494 / 537 | 1,494 | 205 / 91 | 209 |

Arm a's default numbers at 3× (37,925 / 4,686 SNPs) and 30× indels (200 / 87) agree with the
model-layer1 report's "as built" runs on the same reads, which checks the setup.

**What to read off it.**

- **Recalibration at today's multiplier (d against a) is the largest single gain from recalibration**:
  99 fewer SNPs missed at 10× (4,433 against 4,532), 16 at 30×, 3 more at 3×; indels 52 fewer at 3× and
  49 fewer at 10×. This is also the cheapest form, because the multiplier machinery stays as it is.
- **The indel gain is consistent at low depth in every pairing** (c or d against a or b: 45 to 64 fewer
  at 3×, 46 to 58 fewer at 10×). Indel errors are charged at the minted error with no multiplier
  (`read_likelihoods.md` §3.5), so better qualities reach them directly.
- **At the default threshold, the calibrated multipliers (b, c) write far more false SNPs**: 3,516 and
  2,928 at 10× against a's 826. They are not usable as defaults without the second class of site or a
  retuned threshold.

### 9.4 What limits the gain

A single multiplier already gets the total right. What per-quality recalibration adds is the *ranking*
between bases, and on these reads it changes little where it matters. The bases that carry calls are
Phred 30 to 41 (91% of bases), and recalibration maps all of them into Phred 33 to 39: they were
miscalibrated by factors of 0.43 to 1.75 (§6.2), and a genotype call rests on several of them at once.
The bins that move most, Phred 2 to 19, are 3% of bases and are mostly outvoted.

### 9.5 Why the fitted rate is low (0.79 of the truth)

Not resolved; this is what was found cheaply.

- **Errors repeat at the same positions far more than one rate allows.** On chromosome 20 at 10 to
  20 Mb, GIAB-confident positions more than 10 bases from a truth record (9,477,471 positions, 30×, raw
  pileup at mapping quality 20 or more): 11,638 positions show three or more non-reference reads, where
  one rate at the observed 2.03 per thousand predicts 398; 5,075 show four or more, against 7. The fit's
  mismapped class takes such positions: 1.2% of positions at 61 per thousand on HG002. Its mixture mean,
  0.988 × 1.886 + 0.012 × 61.1 = 2.61 per thousand, is above the GIAB-measured 2.40. **So the ordinary
  rate is the error rate at positions without repeated errors, and the 21% gap is roughly the share of
  errors that land at a small set of positions.** By this reading the low rate is not a bias; the
  question is which rate the multiplier should be calibrated against.
- **The fit can split a uniform rate.** On synthetic sample A (§5), where no errors cluster, it still put
  38% of positions in the mismapped class (at 1.46 against 0.96 per thousand) and said the split was not
  determined (standard error 3.4 per thousand). One sample with no real duplications seems unable to
  identify the second class, and the ordinary rate then lands low by the same mechanism.
- **Untested hypotheses**: the census's own position selection differs from GIAB's confident regions,
  and the low-quality tail (77% of mismatches below Phred 10) clusters in sequence contexts, which would
  feed the first point.

The repeated errors are also the most likely reason the overcharging multiplier (arms a and d) ranks
calls better than the calibrated one: a multiplier of 6 makes two or three wrong reads at one position
cheap to explain, which is what the second class of site does properly. The second-class arms recover
most of the difference at 3× and 10×, not at 30×.

### 9.6 Is per-quality recalibration worth the design cost?

**Not now.** The upper bound, with qualities recalibrated against the truth, is about 100 SNPs (2% of
those missed) and 50 indels (3%) at 10×, under 70 of either at 30×, and indels only at 3×. A real
recalibration estimated without truth would get less.

**The spec's objection is weaker than it looks, so if this is revisited it is cheaper than feared.** A
recalibration table can be applied to each read's qualities when the read is prepared, before minting. The
fit reads no qualities, so its sufficient statistic is untouched, and `q_sum` pooling then carries
recalibrated qualities with no change. The open part is *estimating* the table without the truth. That
needs per-quality mismatch counts at positions the fit calls homozygous reference, which is one more
per-read-group histogram in the census.

**The bigger levers on these numbers** are repeated errors at a position (the second class of site in
calling) and the multiplier's interaction with them: between them, a, b and the second-class arms differ
by up to 296 SNPs at 10× and 225 at 30×, three to four times what recalibration offers.

### 9.7 How to reproduce

```bash
S=scripts/multiplier_check
# the table (one tally per benchmark region of the 300x CRAM, then pooled)
uv run ... $S/hg002_claimed_vs_observed.py HG002_reads_selected_100_rg.cram REF TRUTH BED CATALOG chr1 START END rN.npz
uv run --no-project --with numpy python -I $S/recal_table.py tmp/recal_table/table.tsv tmp/recal_table/r*.npz \
    --compare tmp/hg002_chr20_part*.npz
# the reads
uv run --no-project --with pysam --with numpy python -I $S/recalibrate_bam.py tmp/recal_table/table.tsv \
    HG002.30x.seed42.bam tmp/arms/bams/recal30.bam
samtools view -b -s 7.3333 ...  # 10x; -s 7.1 for 3x, the same seeds on the raw BAM
# the arms (a = fitted, b = arith on raw; c = one, d = fitted on recalibrated)
$S/run_arms.sh raw10 tmp/arms/bams/raw10.bam fitted arith
$S/run_arms.sh recal10 tmp/arms/bams/recal10.bam one fitted
$S/run_mix_arm.sh raw10 arith     # needs the PVC_MIX build in target-mix
$S/score_arms.sh tmp/arms/raw10/fitted ...
uv run --no-project python -I $S/summarise_arms.py a=tmp/arms/raw10/fitted b=tmp/arms/raw10/arith ...
```
