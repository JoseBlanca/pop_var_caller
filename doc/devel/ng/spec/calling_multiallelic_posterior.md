# Calling a site with three or more alleles: the major allele against the rest

**At an ordinary site with three or more candidate alleles, each sample's genotype probabilities
come from one leave-one-out integral over a single frequency, with no iteration.** The minor
alleles are taken together as one allele for that integral, and their shares of it come from the
other samples' expected copies. This replaces the frequency loop of `calling_em_loop.md` at those
sites. The two-allele exact posterior (`calling_exact_posterior.md`) does the integral; this spec
adds the step that turns a site with more alleles into its input, and the step that turns its
output back into a prior over every genotype.

Status: specified 2026-12-12 on the owner's decision after the prototype comparison (§7); share
rule for split cohorts settled the same day (§3.4, §7.2). Not built. Branch `multiallelic-exact`, prototype `benchmarks/multiallelic_exact/proto.py`.

## 1. What this replaces, and why

The frequency loop still calls every ordinary site with more than two alleles: in the code-quality
oracle's tomato63 run, 178 of 5,081 ordinary-site records. It has the *echo* the two-allele exact
posterior removed (`calling_exact_posterior.md` §1): a sample's reads reach its own prior a second
time through the other samples' expected copies.

A fully exact computation is affordable only at three alleles. With `K` alleles the frequencies
are `K − 1` numbers, and an integral over them costs (points per dimension)^(K − 1) evaluations
of every sample: about 2,500 at three alleles, 125,000 at four.

**The owner's proposal** (2026-12-12): at most such sites one allele is common and the others are
rare, so treat the rare ones as a single allele for the frequency, and share that frequency out
among them. The prototype measured three versions against the exact integral and the truth (§7):

| version | errors against the truth, 300 samples at 10 reads |
|---|---|
| exact integral over both frequencies | 196 |
| **the minor alleles together, shares from the other samples' copies** (this spec) | 198 |
| calling's frequency loop | 199 |
| the minor alleles together, frequency split equally | 249 |

The equal split is ruled out: it raises the prior of an allele carried by nobody (an allele made by
sequencing errors) to that of a real one. The proportional version is as accurate as the loop or
better at every cohort size and depth measured, has no iteration, and reuses the two-allele
integral and its genetic groups. The owner's criterion (2026-12-12): take it if its error rate is
like the loop's; coverage below about 5 reads is left to refinement and imputation.

## 2. The idea

Call the allele with the most expected copies in the cohort the **major allele**, and every other
candidate a **minor allele**. Two numbers describe the site's frequencies:

- `u`, the **total frequency of the minor alleles** (so the major allele's is `1 − u`);
- `s_b`, **minor allele `b`'s share of `u`**, so allele `b`'s frequency is `u · s_b` and the shares
  sum to one.

The seed prior over the frequencies is a Dirichlet (`calling_priors.md` §2.3): concentration
`α_ref` for the reference and `α_alt_total / (K − 1)` for each alternative allele
(`seed_generic.rs`). **Under a Dirichlet, `u` and the shares are independent**: `u` is a
Beta(sum of the minor alleles' concentrations, the major allele's concentration), and the shares
are a Dirichlet over the minor alleles' concentrations. That is exact, and it is what makes the
split clean.

The data couple them, so the method makes two approximations, each in one place:

1. **For the integral over `u`, every sample's reads are read at fixed shares** `s̄`, the cohort's
   best estimate. That turns each sample's genotype likelihoods into the three numbers (at ploidy
   two) the two-allele computation takes: "no minor copy", "one", "two". The integral itself is
   the two-allele one, with its points, its leave-one-out subtraction and, in a split cohort, its
   genetic groups, unchanged.
2. **For sample `i`'s own prior, the shares are a Dirichlet built from the other samples' expected
   copies**, independent of `u`. So `i`'s prior uses `u`'s leave-one-out moments from the integral
   times the shares' leave-one-out moments, which have a closed form.

**A sample's own reads reach its own prior by one path only, and a weak one.** `u`'s integral leaves
the sample out, as at two alleles, and its own shares leave its copies out. But the fixed shares
`s̄` of step 1 count every sample's copies, the sample's own included, and the other samples'
collapsed evidence is read at those shares. So a sample's reads move the weights the others' reads
get among the minor alleles, and through them, a little, the moments of `u` it is called with. The
prototype's errors (§7) include this effect; it was not measured on its own.

## 3. The steps

### 3.1 The preliminary copies

Every sample's expected copies of every allele, from a plug-in posterior over all samples:

```text
p ← α / Σα
repeat 5 times:
    post_j(g) ∝ L_j(g) · P(g | p, F_j)          for every sample j
    c_j(a)    = Σ_g post_j(g) · copies_a(g)      sample j's expected copies of allele a
    p         ← (α + Σ_j c_j) / (Σα + Σ_j Σ_a c_j(a))
```

`P(g | p, F)` is the random-mating genotype probability with identity by descent, as in
`calling_priors.md` §3.2. A sample whose reads said nothing contributes no copies, as in the loop
(`calling_em_loop.md` §7). Five passes is what the prototype measured; the copies only rank the
alleles and set the shares, and need not converge.

- **The major allele** is the allele with the most copies, `Σ_j c_j(a)`. On a tie, the lower allele
  index: the reference before any alternative.
- **The fixed shares**, `s̄_b = (α_b + C_b) / Σ_minor (α + C)`, with `C_b = Σ_j c_j(b)`.

### 3.2 Each sample's evidence, collapsed

At ploidy `m`, the genotypes with `k` minor copies collapse to one entry. Sample `j`'s collapsed
likelihood of "`k` minor copies", under random mating at the fixed shares:

```text
L̃_j(k) = Σ_{g with k minor copies}  [ C(m; counts of g) / C(m, k) ] · Π_b s̄_b^{c_b(g)} · L_j(g)
```

`C(m; counts)` is the genotype's multinomial coefficient (`GenotypeTable::log_multinomial_coeffs`),
`C(m, k)` the binomial one, `c_b(g)` the copies of minor allele `b` in `g`. At ploidy two:

```text
L̃(0) = L(M/M)
L̃(1) = Σ_b s̄_b L(M/b)
L̃(2) = Σ_b s̄_b² L(b/b)  +  Σ_{b<c} 2 s̄_b s̄_c L(b/c)
```

**Identity by descent needs one more entry.** An inbred sample's two copies are one draw, so its
"all minor" probability is `Σ_b s̄_b L(b^m)`, not `L̃(m)`. So the collapsed row carries
`L̃_IBD = Σ_b s̄_b · L_j(b^m)` beside `L̃(0..m)`, and sample `j`'s probability of its reads at
minor frequency `u` is

```text
m_j(u) = (1 − F_j) Σ_k C(m, k) u^k (1 − u)^(m−k) L̃_j(k)  +  F_j [ (1 − u) L̃_j(0) + u L̃_IBD ]
```

At two alleles `L̃_IBD = L̃(m)`, and this is the two-allele `m_j(p)` exactly.

### 3.3 The integral over `u`

The two-allele computation, unchanged except that a row may carry its own `L̃_IBD`:

- **one group**: `ExactPosteriorScratch` (`calling_exact_posterior.md` §2–3), seed
  `Beta(Σ_minor α, α_major)`;
- **a split cohort**: `GroupedExactPosteriorScratch` (`calling_exact_posterior_groups.md`), the
  same seed as the ancestral prior.

Both already compute, for every sample, its leave-one-out distribution over the frequency. They
must now **return its moments** as well as the posterior row:

```text
M_i(k) = E_{−i}[ u^k (1 − u)^(m − k) ]   for k = 0 … m        (random mating)
E_i    = E_{−i}[ u ]                                          (identity by descent)
```

where `E_{−i}` is over `u` given every sample but `i`. For a sample with shares in several genetic
groups the grouped computation already has `E[π]` and `E[π²]`; at ploidy two
`M(0) = 1 − 2E[π] + E[π²]`, `M(1) = E[π] − E[π²]`, `M(2) = E[π²]`, `E = E[π]`.

### 3.4 Each sample's shares, leaving it out

Sample `i`'s shares are a Dirichlet over the minor alleles with concentrations

```text
β_i(b) = α_b + C_b − c_i(b)
```

- the seed's own concentration for `b`, plus every other sample's preliminary copies of `b`.

In a **split cohort**, for a sample wholly in one group `g` (share at least 0.999, as in
`calling_exact_posterior_groups.md` §4.1), `C_b` is the group's own count,
`C_g(b) = Σ_j Q_jg · c_j(b)`: every sample's copies weighted by its share `Q_jg` in the group, so
an admixed sample counts in each of its groups in proportion. A sample with shares in several groups
uses the cohort's `C_b`. The fixed shares `s̄` of §3.2 follow the same rule: group `g`'s for the
samples wholly in it, the cohort's for the others.

**Why per group** (owner, 2026-12-12): two groups can carry different minor alleles, as
*S. pimpinellifolium* and *S. lycopersicum* can. Cohort-wide shares split the minor frequency the
same way in both, so a sample gets half the prior its own allele deserves and real prior for an
allele only the other group carries. Measured in §7.2: at sites where each group has its own minor
allele, cohort-wide shares make 1.7 times as many wrong calls in the smaller group as per-group
shares, as many as ignoring the groups altogether.

The moments the prior needs are the Dirichlet-multinomial's, which pvc already computes for the
loop (`dirichlet_multinomial.rs`): for minor copies `c = (c_b)` summing to `k`,

```text
D_i(c) = E[ Π_b s_b^{c_b} ] = Γ(B_i) / Γ(B_i + k) · Π_b Γ(β_i(b) + c_b) / Γ(β_i(b)),     B_i = Σ_b β_i(b)
```

### 3.5 Sample `i`'s prior and posterior

For a genotype `g` with `k` minor copies, `c_b` of each:

```text
prior_i(g) = (1 − F_i) · C(m; counts of g) · M_i(k) · D_i(c)
           + F_i · [g homozygous]  ·  ( 1 − E_i                 if g = M^m
                                        E_i · β_i(b) / B_i       if g = b^m )

P(g | every read) ∝ L_i(g) · prior_i(g)
```

At ploidy two, the moments in words: the probability of `M/b` is `2(1 − F)·E[u(1 − u)]·E[s_b]`, of
`b/c` is `2(1 − F)·E[u²]·E[s_b s_c]`, of `b/b` is `(1 − F)·E[u²]·E[s_b²] + F·E[u]·E[s_b]`.

**At one sample this is the loop's prior exactly.** There are no other samples, so `M_1(k)` and
`E_1` are the Beta's own moments and `β_1 = α`; a Beta for `u` times an independent Dirichlet for
the shares is the original Dirichlet, so the product is the Dirichlet-multinomial the loop uses.

**A sample whose reads said nothing** has a collapsed row that is the same at every `u`, so it
changes nothing in the integral; it contributes no preliminary copies, so it changes no share.
Its own posterior is its prior.

## 4. What leaves the locus

As at two alleles (`calling_exact_posterior.md` §4):

- **the posterior row**, over every genotype of the table in its order, for the final pass;
- **each sample's expected copies of every allele**, from that row, zero for a sample whose reads
  said nothing; their sum is the cohort row that emission and site filtering read;
- **`passes` is 1 and `converged` is true**;
- **site quality is unchanged**: it reads the likelihood table and the seed, never the posterior.

`CallingScratch::load_exact_posterior_row` takes `K` copies a row, from this computation where the
locus has three or more alleles.

## 5. Where it applies

A locus is called this way when all of these hold, the two-allele exact posterior's conditions with
the allele count changed:

- an ordinary site (the generic path);
- **three or more** candidate alleles;
- no reassembly (`calling_exact_posterior.md` §5);
- in a split cohort, ploidy two, as for the grouped two-allele computation.

Repeat tracts keep the loop: their alleles are often several common lengths, with no single major
one (§8).

**The switch.** `CallingLoopConfig::exact_posterior_at_two_allele_sites` keeps its meaning. A
second one, `minor_alleles_together_at_multi_allele_sites` (on by default), turns this method off
so the loop's tests and the comparison can run. Its doc comment, and the first switch's, say which
loci each covers; the first switch's comment is out of date today (it still lists genetic groups
among the loci it leaves to the loop).

## 6. Cost

Per site: 5 preliminary passes over the samples' genotype rows (as many as a short loop run), one
pass to collapse the rows, the two-allele integral (about 44 evaluations of every sample's `m_j`),
and one prior row per sample with `K − 1` `lgamma` pairs for its shares. The loop costs a
Dirichlet-multinomial row per sample per pass, for typically 3 to 5 passes. So the two should cost
about the same; measured on the oracle's timing pass after the build.

## 7. Measured so far

### 7.1 One group

Prototype `benchmarks/multiallelic_exact/proto.py` (commits dbc05842, 2e37c17a), three-allele sites
only, the cohort as one group. Seed `α_ref = 4.75`, `α_alt = 0.0054` per allele (tomato16's fit,
split as pvc splits it). Half the samples at `F = 0.99`, half at 0. Four kinds of site, 25 each per
row:

- a common minor allele (5–40%) and a rare one (0.2–3%);
- two rare minor alleles (0.5–5%);
- two common minor alleles (10–35%);
- a common minor allele and a third "allele" that only sequencing errors produce (1% of reads).

In one site in five an alternative allele is the major one.

**The exact reference** is a product grid over `u` and allele 1's share, refined where the
posterior sits. Against the closed form (Dirichlet moments of the expanded polynomial) for 1 to 5
samples: within 8 in 10 million (`check_exact.py`). Doubling either resolution at 50 and 300
samples moves no genotype probability by more than 1 in a million.

Errors against the truth, and in brackets the wrong calls that carry an allele the sample does
not have:

| samples | reads | exact | this spec | frequency loop | equal split |
|---|---|---|---|---|---|
| 1 | 10 | 2 (0) | 2 (0) | 2 (0) | 2 (0) |
| 10 | 10 | 13 (5) | 13 (5) | 13 (5) | 16 (10) |
| 50 | 10 | 24 (6) | 25 (7) | 26 (8) | 29 (11) |
| 300 | 10 | 196 (70) | 198 (72) | 199 (72) | 249 (117) |
| 300 | 30 | 1 (0) | 1 (0) | 1 (0) | 3 (2) |
| 50 | 3 | 340 (105) | 343 (117) | 346 (119) | 350 (154) |
| 300 | 3 | 1,667 (525) | 1,674 (543) | 1,689 (546) | 1,813 (755) |

Calls that differ from the exact integral: at 10 reads and above at most 2 in 30,000; at 3 reads
13 in 960 (10 samples), 29 in 4,760 (50), 35 in 28,535 (300).

**Real records** (code-quality oracle outputs, three-allele ordinary sites, every sample at
`F = 0.99`), calls that differ from the exact integral: tomato63, 2 of 9,333 genotypes with reads
(153 sites); tomato315 (about 3 reads a sample), 12 of 9,439 (36 sites). The equal split: 33 and
52.

**Sites with no real variant**, where sequencing errors alone make both minor alleles (1% of reads
turned into one of them), 40 sites a row. False-allele calls, exact / this spec / loop:

| samples | reads | false-allele calls | calls differing from exact: this spec / loop |
|---|---|---|---|
| 10 | 5 | 2 / 2 / 3 | 0 / 1 |
| 50 | 5 | 2 / 2 / 3 | 0 / 3 |
| 300 | 5 | 3 / 3 / 7 | 0 / 4 |
| 300 | 10 | 2 / 2 / 3 | 0 / 1 |

At 30 reads every count is 0.

### 7.2 A split cohort

`benchmarks/multiallelic_exact/proto_groups.py` (1179caa4): groups of 24, 16 and 10 samples, half
of each at `F = 0.99`, and three outbred samples admixed half and half between each pair of groups;
each group's frequencies drawn around the site's ancestral ones (Balding–Nichols with three
alleles). Five kinds of site, the four of §7.1 and the no-variant one, 40 each. Judged against the
truth only: an exact grouped integral over two frequencies per group is not affordable. Wrong calls
of about 10,600 genotypes, false-allele calls in brackets:

| F_ST | reads | loop with groups (pvc today) | per-group shares | cohort-wide shares | groups ignored |
|---|---|---|---|---|---|
| 0.05 | 5 | 292 (80) | 289 (76) | 288 (78) | 306 (94) |
| 0.05 | 10 | 55 (21) | 58 (23) | 56 (21) | 56 (22) |
| 0.3 | 5 | 233 (88) | 224 (74) | 225 (77) | 269 (121) |
| 0.3 | 10 | 55 (22) | 55 (20) | 51 (21) | 56 (27) |
| 0.79 | 5 | 106 (53) | 98 (32) | 104 (39) | 191 (138) |
| 0.79 | 10 | 20 (13) | 12 (5) | 11 (3) | 32 (25) |

At 30 reads every arm makes 0 or 1. The three admixed samples come out the same under every arm,
within one call.

**Each group with its own minor allele** (`private_minors.py`): 40 samples at A 70%, b 30%, and 10
at A 70%, c 30%, half of each inbred, F_ST 0.79 in the integral, 100 sites. Wrong calls in the
group of 10, false-allele calls over both groups in brackets:

| reads | loop with groups | per-group shares | cohort-wide shares | groups ignored |
|---|---|---|---|---|
| 3 | 81 (103) | 84 (96) | 93 (125) | 85 (133) |
| 5 | 37 (63) | 32 (52) | 55 (80) | 52 (82) |
| 10 | 9 (9) | 9 (9) | 15 (16) | 15 (17) |

The group of 40 changes by at most 9 wrong calls between arms.

## 8. Not settled

- **A very small group.** Group `g`'s fixed shares `s̄` come from its own copies, so a group of 2
  samples (tomato16's second) sets them from 4 chromosomes. The Dirichlet of §3.4 carries that
  uncertainty into the sample's own prior; the fixed shares that read the other samples' evidence
  do not. The simulated groups had 10 samples or more. To be read in the oracle's tomato16 calls.
- **Four or more alleles.** The formulas hold at any `K`; only three were measured (the exact
  reference is affordable only there). 25 of 5,081 tomato63 records have four or more alleles.
- **Ploidy above two.** The formulas hold; only diploid was measured.
- **Repeat tracts.** Several common allele lengths, no single major allele: the premise does not
  hold. They keep the loop.

- **Doubt that a minor allele exists.** The fixed shares take every minor allele the
  preliminary pass finds as present; only the unconverged pass keeps a weakly supported one's
  share small (§9, step 4). A share drawn from its own leave-one-out posterior, with mass at zero
  as the exact posterior has, would carry the doubt by design.

## 9. Build plan

1. **Prototype, groups**: done (§7.2); per-group shares chosen.
2. **The mathematics**, in `src/calling/inference/exact_posterior/minor_alleles.rs`: the
   preliminary copies, the collapsed rows, the moments the two-allele computations return, the
   shares and the prior. Tests:
   - at two alleles, the same posteriors as `ExactPosteriorScratch` to 1e-11;
   - at one sample, the loop's Dirichlet-multinomial prior to 1e-7 (measured 5e-9: the
     quadrature's accuracy, since the integral runs even at one sample);
   - a sample whose reads said nothing changes no other sample's posterior;
   - relabelling the minor alleles relabels the output and changes nothing else;
   - an alternative allele as the major one;
   - against fixed numbers from the prototype at three and four alleles, and in a split cohort
     with an admixed sample, to 1e-4 (`benchmarks/multiallelic_exact/fixtures.py`).

   Done.

3. **Wiring**: the branch in `summarise_condition.rs`, the scratch's `K`-wide rows, the second
   switch, the integration test of `tests/ng_calling_loop_calls_genotypes.rs` at a three-allele
   site.

   Done. A split cohort that is not diploid is refused under either switch. The library tests
   that measure the loop's own passes and costs at three-allele loci ask for the loop by name.
   The integration test's fixture, at three reads a sample, has one sample showing only `T` and
   one only `C`; **both methods call them heterozygous with the major allele**, with genotype
   qualities within 0.3 of each other.

4. **The oracle**: which calls move on tomato16, tomato63, tomato315, and that the one-sample cases
   (hg002, tomato3x) do not move.

   Done 2026-12-12 (one pass, `--identity`, against the baseline recorded on 3c5f959b). **With the
   switch off, every output is byte-identical to the baseline**, so every change below comes from
   sites with three or more candidates. With it on, hg002, tomato3x, tomato1, every psp, both
   parameters files and both catalogs are unchanged, and each cohort's two calling routes still
   write the same VCF. Called genotypes that moved:

   | output | moved | of | records |
   |---|---:|---:|---|
   | tomato16, from psps | 7 | 27,846 | 1,780, unchanged |
   | tomato63, from alignments | 5 | 319,270 | 5,214 → 5,212 |
   | tomato315, from psps | 57 | 204,295 | 769 → 767 |
   | tomato16, refined | 1 | 28,341 | unchanged |
   | tomato315, refined | 873 | 240,454 | 769 → 767 |

   The two records tomato63 loses had QUAL 4.0 and 1.7. Most of tomato315's moves are the rarer
   minor allele's heterozygotes called homozygous for the major allele, at one or two reads a
   sample. At the largest, `SL4.0ch01:3426878` (13 `G/T` → `G/G`), **the prototype's exact
   three-allele posterior on the same likelihoods also calls none of the 13 `G/T`**; the loop
   called them through its echo. Refinement moves more because it draws from the posteriors.

   **The five preliminary passes from the seed do work the method depends on.** At that site,
   under the default seed (`α` 0.0005 an alternative), they leave `T` 0.14 of the minor
   frequency; converged, it is 0.36. Given the converged share (equal starting frequencies, or
   200 passes), the method calls all 13 `G/T`, as the loop did, and the exact posterior none.
   The reason: **a fixed share cannot say that a minor allele may not exist.** The exact posterior
   weighs that, and with a seed that makes a second alternative rare a priori and thirteen
   single reads that look like errors, it decides `T` is probably noise. The unconverged share
   happens to carry that doubt.

   Over every three-allele record of the baseline VCFs, calls that differ from the exact
   three-allele posterior (prototype, default seed, `F` 0, over the samples whose reads said
   something):

   | cohort | sites | calls | built (5 passes from the seed) | converged shares | loop |
   |---|---:|---:|---:|---:|---:|
   | tomato315 | 36 | 9,439 | 23 | 48 | 38 |
   | tomato63 | 153 | 9,333 | 42 | 46 | 45 |

   The built method is the closest of the three on both. **Do not "fix" the preliminary pass to
   converge without measuring again**: it would make the method worse than the loop on
   tomato315. A method that carried the doubt on purpose (the shares' uncertainty, including
   that a minor allele is absent) is listed in §8.
5. **Accuracy on rick**, with the owner's go-ahead: inbreeding_sim and giab_trio.
