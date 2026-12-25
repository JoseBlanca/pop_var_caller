# ng — a sample's inbreeding coefficient along its genome

*Design spec, 2026-12-06. **On by default since 2026-12-13** (owner: on by
default in principled, decided again if it worsens the calls): `estimate-parameters` estimates
the segments and `call-from-psps` calls with them wherever the run has a parameters
file and ploidy 2 (§6); `call-from-psps --no-inbreeding-segments` calls without them, with one
coefficient per sample, as [`calling_priors.md`](calling_priors.md) §7 describes. Measured in
`doc/devel/reports/windowed_inbreeding_2026-12-06.md` and `windowed_priors_2026-12-13.md`. The owner set the
shape on 2026-12-06: a hidden Markov model over sites rather than fixed windows, marginalised over
the state path, run on the psps after the parameter fits and before calling.*

*Revised 2026-12-24 (owner's decision): **`estimate-parameters` estimates the segments, at the
end of its run, and `call-from-psps` only reads them** (§2, §6). Until then `call-from-psps` ran
the first pass and the fit before it called. A calling command then wrote into its own input,
the parameters file; it held a lock against a second job estimating with the same file; and a
cohort called by one job per chromosome needed an extra job and an option
(`--inbreeding-segments estimate|use|estimate-and-call|off`) to say which job estimated. The
segments depend on the cohort and on the fitted parameters exactly as the parameters file does,
and `estimate-parameters` is the step that runs once per cohort over the whole genome. The
calculation itself did not change: for a cohort called in one run the segments file, the
`[autozygosity]` rows and the calls are the same bytes (§6).*

*Revised 2026-12-07 (owner's decisions; report §12): the first pass is a dedicated walk over
the psps' two-allele SNP sites (§2); the not-inbred state is two independent copies, coefficient 0,
with nothing fitted (§3.2); contamination comes from the parameters file's fit, not from constants
(§3.2); and each sample is judged in two steps — inbred anywhere, then trustworthy — with no
fallback to a single coefficient (§3.6).*

*Revised 2026-12-13 (owner's decision; report `windowed_priors_2026-12-13.md` §4b): a sample the
decision finds **not inbred** is called at its fitted genome-wide coefficient, as when the step is
not run, instead of at 0. Called at 0, the accuracy suite's simulated cohort whose inbreeding acts
site by site, with no runs (F 0.25 to 0.75), was judged not inbred throughout and lost what the
fitted coefficient held: at 3x, homozygotes called heterozygous 1,659 → 8,917. Excess homozygosity
without runs is real in a structured cohort scored against the whole cohort's frequencies (the
Wahlund effect). Inside a `segments` sample the non-autozygous state stays at 0.*

*Revised 2026-12-14 (owner's decisions; report `windowed_priors_2026-12-13.md` §4d): a sample
whose segments cannot be trusted (`untrustworthy`, §3.6) is **called at its fitted genome-wide
coefficient and named in the log**, instead of stopping the run. The same simulated cohort's F 0.5
and 0.75 samples, all 20 of them, were untrustworthy, so the run stopped before calling anything.
**The comparison with the sample's genetic groups' frequency (`PVC_AUTOZYGOSITY_FREQUENCIES=groups`)
is dropped**: on the structured cohort it changed nothing (report §4). The first pass always
compares each sample with the cohort as one group.*

*Reads on: [`calling_priors.md`](calling_priors.md) §3.2 (the inbreeding branch of the genotype
prior) and §7 (where the coefficient comes from); [`parameter_prepass_generic.md`](parameter_prepass_generic.md)
§6.1, the runs-of-homozygosity model this replaces at calling time;
`doc/devel/reports/local_inbreeding_2026-12-06.md`, which measured what one coefficient per genome
costs on tomato.*

## 1. What this does

A selfed tomato line is homozygous almost everywhere, but where it carries a stretch bred in from
a wild relative on one chromosome copy it is heterozygous over that stretch. A hybrid between two
lines is heterozygous where the parents differ and homozygous where they share a haplotype. One
inbreeding coefficient per genome cannot describe either: on 63 tomato1 accessions the genome-wide
value of a line with 600 kb of heterozygous block in 8 Mb was 0.815, while its blocks measured 0.005
and the rest of its genome 0.988; four tomato2 hybrids were fitted at 0.00 to 0.11 although 38 to 62
of their 160 windows measured 0.9 or more (the research report above, §3).

This step gives each sample a coefficient at every position. It reads the sample's own genotype
likelihoods along each chromosome and asks, at each site, how probable it is that the sample's two
copies there descend from one ancestral copy. That probability decides the coefficient the genotype
prior uses at that site.

**The states.** At any position a sample is in one of three states:

- **autozygous** — its two copies are one ancestral copy (identical by descent). A heterozygote
  arises only by mutation, error or a misplaced read. The prior uses the capped coefficient,
  `F_az = 0.99` (`FITTED_INBREEDING_CAP`, [`calling_priors.md`](calling_priors.md) §7).
- **non-autozygous** — two independent copies: its genotype is drawn from the population's allele
  frequency in Hardy–Weinberg proportions, coefficient 0. Nothing is fitted for this state
  (owner, 2026-12-07): a heterozygote shortfall that population structure causes is the
  allele-frequency prior's problem, and a fitted coefficient here only absorbed it.
- **a heterozygous cluster inside autozygous genome** — a stretch of at most 5 kb whose sites look
  non-autozygous: a collapsed paralog, a pile of misplaced reads. It is reached only from the
  autozygous state and returns to it, and **the prior treats it as autozygous** (`F_az`), because
  the genome around it is. Without it, the model read such clusters as non-autozygous stretches and
  called them at a coefficient far below the autozygous genome around them (§3.3).

A sample switches between them along the chromosome, at any point between two sites. The state is
never observed; the model infers it from the data and, at each site, keeps the probability of each
state instead of choosing one.

**The coefficient at a site** is the mixture of the two coefficients, weighted by the state
probabilities (the cluster state counting as autozygous):

```text
F(i) = P(autozygous at i | data elsewhere) · F_az
```

The prior is linear in `F` (`calling_priors.md` §3.2), so a mixed coefficient is exactly the
mixture of the two states' priors. Near a boundary the prior is a mixture rather than a switch.
Where the data say little — low depth, few variable sites — the probabilities stay near the
sample's overall share of autozygous genome and the coefficient falls back towards the sample's
genome-wide average.

**It replaces the sample's genome-wide coefficient; it is never applied on top of it.** At each
site the genotype prior is `Σ_s P(s | other sites) · P(genotype | s)`, the autozygous state with
its own capped coefficient and the non-autozygous state at 0. The coefficient `estimate-parameters`
fits per sample is not read for a sample with segments. It stays the prior for a sample the step
finds not inbred (§3.6, revised 2026-12-13) and when calling does not use the segments
(`call-from-psps --no-inbreeding-segments`, no parameters file, a parameters file that says none
were estimated, or ploidy other than 2), and is still used by the hidden-duplication filter and the refinement decision (§5). A
sample whose coefficient the user declared (`estimate-parameters --inbreeding`) keeps the declared
value: no decision is taken for it and no segment is written (§3.6).

**"Data elsewhere" excludes the site's own reads.** The site's genotype likelihoods enter calling
through the likelihood. If they also decided the prior, the same reads would count twice, and a
heterozygote seen on two reads would be judged more probable for having been seen. So the
probability at site `i` is computed from every site except `i` (§3.4).

## 2. Where it runs

```text
generate-psps → estimate-parameters [its fits → first pass over the psps → model fit] → calling over the psps
```

**Inside `estimate-parameters`, after its fits** (since 2026-12-24; inside `call-from-psps`,
before it called, until then). The step needs the fitted error model and each sample's
genome-wide coefficient, so it comes last: the fits build the parameters file in memory, the
first pass walks the psps under that file, the model is fitted, and then the segments file and
the parameters file are written, the parameters file with what the step adds to it (§4.3). The
walk binds the parameters file from its text, as a calling run binds it from the disk, so it
scores with exactly the numbers calling will read.

**The first pass** (dedicated since 2026-12-07). One extra streaming read of the cohort's psps,
through calling's merge and candidate selection, that stops at every locus that is not a two-allele
SNP: repeat tracts and loci wider than one base are passed over before their reads are shaped, and
a one-base locus whose candidates are not exactly two single bases after candidate selection is
passed over too. At each two-allele SNP locus it computes, for every sample, the likelihood of the
sample's reads under the three genotypes, with calling's read model and the run's fitted error
model (calibration, misread charges and, where fitted, contamination — §3.2), then the cohort's
allele frequency with calling's frequency loop at every coefficient 0. It calls no genotype,
scores no quality and builds no record; the numbers it writes are the ones calling's final pass
would read at `F = 0`, to the bit (test
`the_first_pass_reads_calling_s_likelihoods_and_frequency_at_random_mating`). A site enters the
emission file only where the loop puts at least half an expected copy of the alternative allele in
the cohort: below that no sample is likely to carry it, both states predict the reference
homozygote, and calling would not write it. The hidden-duplication filter does not run in this
pass.

- **Not the alignment files.** Reading them twice is ruled out (owner, 2026-12-06).
- **Not the cohort in memory.** The emissions go to disk; the fit then reads them one batch of
  samples at a time (§4).
- **Chromosomes stay whole per worker**, as calling's do: the pass uses calling's own sharding,
  which never cuts a segment.
- **Every calling option is at its built-in value**: the depth ceiling (`--max-depth`), the reads
  kept a position, the alleles a locus is called over (`--max-generic-alleles`), the widest locus
  (`--max-locus-span`) and the low-base-quality weight. `estimate-parameters` takes none of
  them. The read-end rule is the psps' own, as in calling. A calling run that changes one of
  these options calls with segments estimated at the built-in value (§7).
- **The samples are walked in sample-name order**, as the fits take them, so the segments file
  and the parameters file do not depend on the order the psps were named in.

**The fit** reads the file, fits each sample's model, and turns each sample's per-site coefficients
into piecewise-constant segments (§4.2), which calling reads.

**Calling** reads the psps as today. Wherever a sample's coefficient is read — the frequency loop
and the final pass's leave-one-out prior — it takes the segment's value at the locus instead of the
sample's genome-wide one. Every locus gets a value: STR loci, indels and multi-allelic sites read
the segment they fall in, though they do not feed the model.

`call-from-alignments` has no psps on disk and no `estimate-parameters` run of its own. **It
calls without segments**, also when it is given a parameters file that has them.

> **Amended 2026-12-13 ([`read_stray.md`](read_stray.md) §3.3): the first pass also gathers the
> misplacement table's evidence.** At each two-allele SNP site it keeps each sample's reads by
> read group and read class (the cohort as one group: `read_stray.md` §3.3, amendment of 2026-12-20).
> After the pass the table is fitted per read group and written into the parameters file's
> `[misplacement]` section, beside the rows the census fit wrote. At any other ploidy every table is absent.
>
> *Corrected 2026-12-20 to what the code does (review `windowed_inbreeding_2026-12-20.md`), and
> again 2026-12-24 for the move into `estimate-parameters`.* The pass runs only where the step
> runs: with `PVC_AUTOZYGOSITY=off` (§6) `estimate-parameters` makes no first pass, so the
> shallow samples' tables are not fitted. `call-from-psps --no-inbreeding-segments` reads the
> file as it is, with every table in it. **The pass's own likelihoods score the deep samples with
> the tables the census fit wrote, and the shallow samples with none** (commit be986714), so the
> segments are fitted under the same tables the deep samples are called with.

## 3. The model

### 3.1 Sites

**Two-allele SNP loci of the first pass, and nothing else** — as `bcftools roh` reads. STR loci,
indels and multi-allelic sites are left out, because their likelihoods carry stutter and alignment
uncertainty that would read as heterozygosity. No site filter applies: the pass scores no site
quality. (Until 2026-12-07 the sites were the `PASS` records of a calling pass at `F = 0`; the
segments the two give agree at 99.2 to 99.9 sites in 100, report §12.)

Sites are candidate loci the merge built, so they are the cohort's candidate variant sites: every
site where some sample's reads showed a non-reference base strongly enough to become a candidate.
A monomorphic position says nothing about the state (both states predict the reference
homozygote), so leaving those positions out loses nothing.

### 3.2 Emissions: what a site says about the state

At site `i`, with `L_i(g)` the likelihood of the sample's reads under genotype `g` (0, 1 or 2
copies of the alternative allele) and `p_i` the allele frequency:

```text
P(reads at i | state s) = (1 − r) · Σ_g L_i(g) · P(g | s, p_i)  +  r · L_i(0/1)

P(g | s, p) = Hardy–Weinberg proportions mixed with the inbred branch at coefficient F_s:
    g = 0:  (1−p)²·(1−F_s) + (1−p)·F_s
    g = 1:  2p(1−p)·(1−F_s)
    g = 2:  p²·(1−F_s) + p·F_s
with F_s = F_az = 0.99 in the autozygous state and F_s = 0 in the other.
```

**`r` is the false-heterozygote rate**: the probability that a site shows a heterozygote whatever
the state — a misplaced read, a collapsed paralog. It is fitted per sample and is the same in every
state, so a uniform floor of false heterozygotes lifts both and does not move a site between them
(`parameter_prepass_generic.md` §6.1 makes the same argument for its fitted inside-run
heterozygote share). **It is capped at 0.01.** On the tomato2 inbred samples it fits 2 × 10⁻⁵ to
10⁻³; left free to 0.2 it reached 0.15 on a hybrid, where it let the autozygous state explain
stretches heterozygous at one site in seven — stretches calling would then have called at
`F = 0.99`.

**Genotype likelihoods, never calls.** At 3x a heterozygote shows both alleles only three times in
four, and a site seen on one read cannot tell a heterozygote from a homozygote at all. A site with
few reads therefore has nearly equal likelihoods and pulls the state probabilities little. That is
how the model avoids reading missed heterozygotes as autozygosity: a hard call of `0/0` at a site
read once would count as strong evidence of autozygosity, and a likelihood does not.

**Contamination comes from the parameters file's fit** (2026-12-07). A homozygote's reads that show
the other allele are, in tomato, mostly reads from another plant, visible only where the
contaminant differs from the sample. Calling's read model already scores them: each read group's
fitted contamination fraction mixes into every read's likelihood the batch's own frequency of the
allele the read shows, with the scored sample left out of its batch
([`read_likelihoods.md`](read_likelihoods.md) §3.6). The first pass uses that model, so the
emissions carry the same mixture, at the frequencies the loop settles on. A read group the fit
found no contamination in, and every run whose parameters file has no `[contamination]` section
(`estimate-parameters` without `--sequencing-batches`), gets none. *Replaced:* a constant
stray-read allowance measured once on tomato1 (0.0018 a read, plus 1.2 sites in 100 at 13 in 100 of
their reads; report §11), applied to the emissions only.

**The allele frequency, and why it is not calling's.** Calling's frequency fit uses the inbreeding
prior. A model whose input came from that fit would be fed the coefficient it is meant to estimate.
The first pass runs calling's frequency loop with every coefficient set to 0, so `p_i` is the
cohort's frequency under random mating, fitted from all samples' likelihoods. **It runs the loop
whatever calling itself runs** (2026-12-12): on `principled` calling settles an ordinary site by the
exact leave-one-out posterior ([`calling_exact_posterior.md`](calling_exact_posterior.md)) rather
than the loop, but the model needs one point frequency per site at coefficient 0, which is what the
loop gives, and it is cheaper. So the first pass's likelihoods are calling's to the bit and its
frequency is the loop's, not the exact posterior's (test
`the_first_pass_reads_calling_s_likelihoods_and_frequency_at_random_mating`). The loop runs over
the cohort as one group, whatever genetic groups the parameters file holds. **The sample's own
contribution is removed** before its emission is computed:

```text
p_i, without sample j  =  (2N·p_i − E_j) / (2N − 2)
```

where `N` is the number of samples the loop scored and `E_j` is sample `j`'s expected count of the
alternative allele under `p_i` and `F = 0`. It is held inside `[1/(4N), 1 − 1/(4N)]`, so a variant
only this sample carries still has a heterozygote the model can explain.

The genotype likelihoods do not depend on any prior, so they carry no circularity. The error model
inside them is the one `estimate-parameters` fitted.

**With fewer than 5 samples there is no cohort frequency worth the name**, and the frequency would
be mostly the sample's own data. The non-autozygous state then uses the sample's own genotype
frequencies at the candidate sites, `(π0, π1, π2)`, fitted by the model, and the autozygous state
draws one allele from them:

```text
non-autozygous:  P(g) = π_g
autozygous:      P(g) = F_az · (π0 + π1/2,  0,  π2 + π1/2)  +  (1 − F_az) · π_g
```

At one sample the model reads only the sample's own density of heterozygous evidence along its
chromosomes, as the spec's runs-of-homozygosity model did (`parameter_prepass_generic.md` §6.1).
In this mode the decision of §3.6 always finds the sample not inbred: without a cohort there is no
expected heterozygosity to measure a deficit against, which is what calling does today at one
sample.

### 3.3 Transitions: how far a state lasts

Each state has an **expected segment length**, `ℓ_az` and `ℓ_naz` in bases. Between two sites `d`
bases apart, a sample in state `s` leaves it with probability

```text
P(switch | s, d) = 1 − exp(−d / ℓ_s)
```

so a long gap between sites makes a switch likely and two adjacent sites almost never switch. The
chain starts each chromosome in the autozygous state with probability `ℓ_az / (ℓ_az + ℓ_naz)`, its
long-run share. Each chromosome is a separate chain.

**Both lengths are held between 50 kb and 1 Gb.** Left free down to 1 kb, an outbred simulated
sample (a site a kilobase, 10 reads) fitted autozygous segments of 4.8 kb and put a chance run of
ten homozygous sites at an autozygous probability of 0.92. Autozygosity that short is old enough
that the population's allele frequencies already carry it; the segments this model is for —
introgressed blocks and the stretches two parental lines share — are hundreds of kilobases long
(median 400 kb among the owner's heterozygous tomato blocks). **The floor binds on real data**:
on tomato2 (59 samples, about 5x) the non-autozygous length sits at 50 kb for most samples, and
lowered to 20 kb it sits at 20 kb. The data ask for short non-autozygous stretches inside
autozygous genome, which are clustered heterozygous-looking sites — the false-heterozygote rate,
being per site, cannot absorb a cluster.

**What that cost, and the third state that answers it.** With two states, tomato1's inbred
accessions (63 runs at full depth, genome-wide `F` 0.99) came out 3 to 4 % non-autozygous at the
50 kb floor with a non-autozygous coefficient of 0, so 3 to 4 % of each genome was called at `F = 0` instead of 0.99; the
owner's homozygous blocks gained heterozygous calls, 14,178 to 17,497. The cluster state gives
those stretches a home that calling treats as autozygous. From the autozygous state the chain asks
across each gap first whether the autozygous segment ends (`1 − exp(−d/ℓ_az)`), and if not whether
a cluster starts (`1 − exp(−d/g)`, `g` the expected gap between clusters); a cluster ends with
`1 − exp(−d/ℓ_c)`. `ℓ_c` is held between 100 bases and 5 kb, and `g` between 500 kb and 1 Gb: a
collapsed paralog or a pile of misplaced reads spans one to a few read lengths, and is rare.
Allowed 20 kb and 50 kb, a tomato2 hybrid (SRS1839250) fitted clusters of 18.6 kb every 68 kb —
a fifth of its autozygous genome — which stood in for heterozygous stretches and were called as
autozygous: its heterozygous calls inside the owner's heterozygous blocks fell from 16,485 to
14,753 (with the shipped bounds, to 15,281). **A cluster's emission is the non-autozygous one at `F = 0`** (with the false-heterozygote rate). The
cluster and the non-autozygous state then differ only in length and in what calling does with them:
a short heterozygous stretch inside autozygous genome is cheaper as a cluster, and a long block is
cheaper as one non-autozygous segment than as a chain of clusters, each of which costs a start.

*Rejected: a cluster whose heterozygotes come at a fitted rate of their own, whatever the allele
frequency.* It fixed tomato1 at full depth, but at about 3x it explained the 10 runs' heterozygous
introgressed blocks as chains of clusters — introgressed alleles are rare in the cohort, so
Hardy–Weinberg proportions penalise their heterozygotes and a frequency-blind rate does not — and
calling then treated the blocks as autozygous: their true heterozygotes found fell from 16,438 to
15,325.

**Still needed with the not-inbred state at 0** (measured 2026-12-07, report §12.8). Without the
cluster state the tomato samples' segments break up at every such stretch: the median sample's
expected switches go from 1.3 to 7.9 a megabase (tomato1, about 3x) and from 1.6 to 24.8 (full
depth), and the decision of §3.6 would stop the run on 46 and 59 of tomato1's 63 runs, and on 20 of
tomato2's 59 samples, against 1, 1 and 2 with it. `PVC_AUTOZYGOSITY_CLUSTERS=off` leaves it out, for
measurement only.

Because the three ways out of a state are asked one after another, each length still has its own
one-dimensional update.

**How this differs from `bcftools roh`** ([`bcftools/vcfroh.c`](../../../../bcftools/vcfroh.c),
lines 452–499), whose hidden Markov model is the precedent:

| | `bcftools roh` | here |
|---|---|---|
| autozygous emission | `(1−f)·P(D\|RR) + f·P(D\|AA)`: `F = 1` exactly | `F_az = 0.99`, plus the false-heterozygote rate |
| non-autozygous emission | Hardy–Weinberg at `f` | Hardy–Weinberg at the cohort's frequency without the sample, plus the false-heterozygote rate |
| frequency | per site, from a tag or the samples | per site, the first pass's frequency under `F = 0` with the sample left out |
| states | two | three: a short heterozygous-cluster state inside autozygous genome, called as autozygous |
| transitions | `P(AZ\|HW)·c_i`, `c_i` the genetic distance (or bases × a rate), capped at 1 | `1 − exp(−d/ℓ)` per way out of a state |
| parameters | fixed (`6.7e-8`, `5e-9`), or Viterbi training | `ℓ_az`, `ℓ_naz`, `ℓ_c`, `g`, `r` by Baum–Welch from six starts |
| output | Viterbi path and per-site posterior | per-site probability **without the site's own emission**, as segments |
| one sample | needs a frequency from somewhere | the sample's own genotype frequencies (§3.2) |

### 3.4 Fitting, and the probability at each site

**Fitted per sample by expectation-maximisation (Baum–Welch)**: `ℓ_az`, `ℓ_naz`, `ℓ_c`, `g`, `r`
(and, below 5 samples, `π0, π1, π2`). Nothing is fitted for the non-autozygous state's coefficient,
which is 0 (until 2026-12-07 a fitted `F_naz`). Each iteration runs the
forward-backward algorithm over every chromosome, then:

- each length maximises the expected log-probability of its way out of its state, a
  one-dimensional search on `log ℓ` within the bounds of §3.3;
- `r` maximises the expected log-probability of every state's sites;
- `π` is the non-autozygous sites' expected genotype counts.

**Several starting points**, because expectation-maximisation climbs to the nearest stationary point
([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §6.5 records how a single start
returned 0 with full confidence): autozygous share 0.1, 0.5 and 0.9, each with segments of 300 kb
and 3 Mb. The start with the highest likelihood is kept. Each start stops when an iteration raises
the log-likelihood by less than 0.01, or after 60 iterations.

The false-heterozygote rate is updated by maximising the expected log-probability of every site's
data over `[0, 0.01]`, and starts at 0.001. The starting lengths are clamped to the bounds above:
a start below the floor scored best on one tomato2 sample and was kept without ever being fitted.

Clusters start 2 kb long, a megabase apart.

**The probability used at site `i`** is the forward probability up to site `i − 1`, carried across
the gap to `i`, times the backward probability from site `i + 1`:

```text
P(s_i = s | every site but i)  ∝  [ Σ_s' α_{i−1}(s') · T(s' → s; d_i) ] · β_i(s)
```

where `α_{i−1}` is the probability of the data up to site `i − 1` and the state there, and `β_i(s)`
the probability of the data after site `i` given state `s` at `i`. Both are the forward-backward's own
quantities; leaving out the emission at `i` is the only change from the usual posterior.

### 3.5 What happens at the two ends of the range

| | what the model does |
|---|---|
| one sample (fewer than 5) | the sample's own genotype frequencies replace the cohort's (§3.2), and the decision (§3.6) finds the sample **not inbred**: called at its genome-wide coefficient, as today. The model is still fitted, and the sample's `[autozygosity]` row records the fitted values with `outcome = "not_inbred"`; no segment is written, as for any sample found not inbred. **Why**: HG002 alone comes out about a quarter autozygous with 0.19 a site of evidence, inside the simulated inbred lines' range, because against frequencies that are the same along the whole genome any stretch where both copies carry the population's common haplotype looks inbred (report §12) |
| thousands of samples | each sample's model is fitted alone; the first pass writes three bytes a sample a site, and the fit reads them in batches sized to a memory budget (§4) |
| about 3 reads a position | likelihoods, not calls (§3.2); state probabilities stay uncertain where sites are thin, and the coefficient falls back towards the sample's mixture |
| hundreds of reads | likelihoods are sharp; a misplaced read pile that looks heterozygous inside an autozygous segment is taken by the cluster state when it is short (§3.3), and costs the autozygous state a factor of about 100 per site otherwise |
| a window with no sites | no emission; the transitions carry the probability across the gap. **Not towards the long-run share** (corrected 2026-12-20): a state is left at most once per gap, with probability `1 − exp(−d/ℓ)`, so across a gap longer than both lengths leaving is near certain from either state and the chain swaps state instead of forgetting it (§7) |

### 3.6 What each sample gets: inbred anywhere, then trustworthy

*Rewritten 2026-12-07 (owner). Replaces a rule that sent an unreliable sample back to a single
genome-wide coefficient; there is no such fallback now.*

**The user chooses first.** A sample whose coefficient the user declared
(`estimate-parameters --inbreeding`, recorded `supplied`) keeps the declared value;
`--inbreeding 0` is how the module is turned off for a cohort. What is left out for such a sample
is the decision and the segments: its outcome is `declared` and its block in the segments file
holds no segment. The model is still fitted for it, and its `[autozygosity]` row holds the fitted
values beside that outcome (corrected 2026-12-25; this section said "is not evaluated"). Every
other sample is evaluated, in two steps, from its own fit alone.

**Step one: is the sample inbred anywhere?** In a cohort some samples may have no inbreeding at
all, and that is a normal result. The step compares the segment model with the model in which no
region is inbred — every site two independent copies, the false-heterozygote rate refitted — by
the Bayesian information criterion: twice the log-likelihood gain, less `ln(sites)` for each extra
parameter the segment model fits (the two segment lengths and the cluster's length and spacing).
That difference, **divided by the sites the model read, must exceed 0.02**
(`model::LEAST_EVIDENCE_OF_INBREEDING_PER_SITE`). Below it the sample is **not inbred**: no
segments, called at its fitted genome-wide coefficient everywhere (revised 2026-12-13; at 0 before),
and the run goes on.

- *Per site*, because what lifts a sample with no inbred region above zero grows with the genome:
  in a structured cohort an outbred sample is pulled towards the inbred state inside every block
  other samples carry. In the simulation (report §12) the outbred samples reach at most 0.013 a
  site, the hybrids with the least autozygous genome at least 0.034, the inbred lines 0.28 to
  0.68.
- *Without a cohort* (fewer than 5 samples) the answer is always not inbred. Against the sample's
  own genotype frequencies, which are the same along the whole genome, a stretch where both copies
  carry the population's common haplotype looks inbred: HG002 alone (chromosome 20) shows 0.19 a
  site, inside the simulated inbred lines' range. That is what today's caller does at one sample.

**Step two, for an inbred sample: can its segments be trusted?** Both of:

| measure | at most / at least | in the simulation's inbred samples |
|---|---|---|
| `expected_switches_per_mb`: expected moves between autozygous and non-autozygous genome per megabase, across gaps of at most 100 kb | at most 5 (`MOST_SWITCHES_PER_MB`) | at most 4.2 |
| `decided_share`: the share of sites whose leave-one-out probability of autozygous genome is at most 0.1 or at least 0.9 | at least 0.75 (`LEAST_DECIDED_SHARE`) | at least 0.79 |

Five switches a megabase is segments of 200 kb on average, against the hundreds of kilobases to
megabases that autozygous segments last in the plants this is for. Under 0.85 decided, simulated
states are right at 83 sites in 100 (report §3.4).

**A sample that fails step two is called at its genome-wide coefficient** (`[inbreeding]`), as a
`not_inbred` sample is (revised 2026-12-14; until then it stopped the run). Two logs name every such
sample with its two numbers: `estimate-parameters`' after the fit, and each `call-from-psps` run's
when it reads the segments.

**What the output says.** Each sample's block in the segments file and its `[autozygosity]` row
carry `outcome`: `segments`, `not_inbred`, `untrustworthy` or `declared`. The row also carries
`evidence_of_inbreeding` (the criterion's difference, not divided), `decided_share`,
`expected_switches_per_mb`, `likelihood_gain_per_site` (over the not-inbred model) and
`sites_per_mb`. For measurement only: `PVC_AUTOZYGOSITY_PRIOR=segments` or `=not_inbred` forces one
outcome on every sample but a declared one, which stays `declared`.

## 4. Storage and memory

### 4.1 The emission file

One file per run, beside the parameters file and removed after the fit, written by the first pass in
genome order, in chunks of 4,096 sites. Each chunk holds the sites' positions and allele frequencies
once, compressed, then each sample's likelihoods as three bytes a site — `L(g)` on the Phred scale
relative to the most likely genotype, capped at 255 (a likelihood ratio of 10^25.5, past which
nothing in the model changes) — **each sample's slice compressed on its own**, behind a table of
the slices' lengths. The fit reads one batch of samples at a time, sized so the batch's likelihoods
fit in 2 GB, and seeks past the other samples' slices: a batch costs its own bytes, and the whole
file is read once over all batches, however many there are.

**What the owner's sketch asked for and what is stored instead.** The sketch was two numbers a site
a sample, the log-likelihood under each state. Those depend on `r` and `π`, which the fit
changes at every iteration, so the file holds the genotype likelihoods they are computed from: three
bytes instead of two numbers of two or four bytes.

### 4.2 Segments handed to calling

Each sample's per-site coefficient is cut into pieces of constant value. **A site starts a new
segment only where the prior would change materially**: where its coefficient differs from the
segment's by 0.05 or more, or its heterozygote penalty `−ln(1 − F)` by 0.25 or more (a factor of
1.28 on the heterozygote's prior, about 1 Phred). The first bounds the homozygote terms of the
prior, which move with `F`; the second the heterozygote term, which moves with `1 − F` and is what
changes near `F = 0.99`. A segment holds the coefficient of its first site, and starts halfway
between the last site of the previous segment and its own first site. Before a chromosome's first
site and after its last, the nearest segment's value holds. A chromosome with no site at all takes
the sample's genome-wide mixture.

*Two cuts measured and dropped.* Cut at every change of the autozygous probability's level on the
log-odds scale (steps of 0.5), tomato2's samples (59, 8 sites a kilobase) held 15,000 to 85,000
segments each. With a new segment only at two levels' difference, 2,400 to 10,600 — and the
simulation's 10-sample cohort at 3x 24,507 over 12 Mb, most where an outbred sample's probability
wandered between 0.001 and 0.05, which moves the coefficient by under 0.05.

Calling looks a locus up by binary search in the sample's segments for that chromosome.

### 4.3 Where the segments and the fitted values are kept

**Not in the psps** (owner, 2026-12-06). A psp holds only what one sample's alignments say, which is
why it never needs regenerating; the segments depend on the cohort's allele frequencies and on the
fitted error model.

**The segments file** sits beside the parameters file, named after it with
`.autozygosity_segments.tsv` appended. It is text, one block a sample, so per-sample fits can write
their blocks independently and be concatenated:

```text
##pvc-autozygosity-segments=3
##parameters-digest=<16 hex digits>
##psp-set-digest=<16 hex digits>
sample<TAB><name><TAB><genome-wide mixture><TAB><segment count><TAB><outcome>
<contig name><TAB><first position><TAB><coefficient>        one line a segment
```

- **`parameters-digest`** is a 64-bit xxh3 of the parameters file as this build writes it, without
  its `[autozygosity]` section, without the `[misplacement]` rows the first pass fitted (those
  the census fit wrote, marked `fitted_by = "estimate_parameters"`, stay in), and at this build's
  format version. **It leaves out everything the step itself writes**, so the parameters file
  `estimate-parameters` ends with matches the segments estimated under the file as its fits left
  it; and raising a format-12 file to 13 does not change the digest.
- **`psp-set-digest`** is a 64-bit xxh3 of each psp's sample name and footer (block-index and trailer
  offsets and lengths, block count, block-index checksum), the psps sorted by those bytes — by
  sample name first — so that the same psps named in another order are the same set. (Until
  2026-12-24 they were hashed in the run's order; a segments file of two or more samples written
  before then matches only if its psps were named in sample-name order.)
- **The genome-wide mixture** is the coefficient at the sample's realised autozygous share, used on a
  contig where the sample has no segment; 0 for a sample with no segments.
- **`outcome`** is §3.6's: only a `segments` sample has segment lines. A `not_inbred` or `declared`
  sample is called at its `[inbreeding]` value everywhere.

**Calling refuses**, naming the file and the cause, a segments file that is missing, carries either
digest other than the run's, lacks a block for one of the run's samples, names a contig the
reference does not have, or holds a coefficient outside `[0, 1)` (design principle 3). It does not
fall back to the genome-wide coefficients. An `untrustworthy` sample in the file is not a refusal:
it is called at its genome-wide coefficient and named in the log (§3.6).

**A parameters file edited by hand is one of these refusals** (review of 2026-12-25). The user
guide tells the user to change a value by editing the file (`doc/user/parameters.md`, "Changing
a value"); any change of a value outside `[autozygosity]` and the first pass's `[misplacement]` rows changes
the `parameters-digest`, and the segments were estimated under the numbers the file held before
it. The digest is taken of the file as `pvc` writes it again after reading it, so an edit that
reads back to the same values (spacing, a comment) does not change it. The refusal says so and names `--no-inbreeding-segments`, which calls with the edited
numbers and each sample's genome-wide coefficient. Running `estimate-parameters` again is not a
way to keep the edit: it fits every number anew. Until 2026-12-24 an edited file was called
with segments, because the calling run estimated them itself under whatever file it was given;
whether that is wanted back is open (§7).

**The fitted values** go into the parameters file, as the `[autozygosity]` section with one
row a sample: `autozygous_segment_bp`, `non_autozygous_segment_bp`, `autozygous_share`,
`false_heterozygote_rate`, `cluster_share`, `genotype_frequencies` (`cohort_frequency` or
`own_genotype_frequencies`), `sites`, `segments`, and §3.6's `outcome` and measures. No genotype prior is
read from it: `call-from-psps` reads whether the section has rows (the table below), and each
untrustworthy sample's `expected_switches_per_mb` and `decided_share` for the warning that names
it (§3.6). **The
section is format 13** (2026-12-12, when the step was merged onto `principled`, whose files were
format 12): a file stamped 12 that carries it is refused, naming the section, and a format-12 build
refuses any format-13 file.

**The section is also how the parameters file says whether the step ran** (2026-12-24), which
is what lets calling tell a missing segments file from a cohort that has none:

| `[autozygosity]` in the parameters file | written by | what `call-from-psps` does at ploidy 2 |
|---|---|---|
| one row a sample | `estimate-parameters`, the step run | calls with the segments file beside the parameters file; refuses a missing or mismatched one, saying to run `estimate-parameters` again |
| the section with `by_sample = []` | `estimate-parameters`, the step left out (`PVC_AUTOZYGOSITY=off`, §6) | calls with each sample's genome-wide coefficient, and says so in the log |
| no section | a pvc older than 2026-12-24, or a calling run's own record of its numbers | refuses, naming `estimate-parameters` and `--no-inbreeding-segments` |

A cohort has one sample or more, so a step that ran wrote one row or more, and a section with no
row cannot be mistaken for it. The empty section needs no new key, so the format number did not
change and the bytes of a file whose step ran are the ones `call-from-psps` used to leave.
*Considered: an explicit key (`estimated = true`).* It reads more plainly in the file, and costs a
format number, which changes the `parameters-digest` of every segments file and the recorded
checksums of the test suite; the section's own comment says in words what an empty one means.

**The order the two files are written in.** The segments file first, then the parameters file,
each through a temporary file renamed into place. A parameters file that says its segments were
estimated is therefore never on disk without them. A run stopped between the two leaves a new
segments file beside the earlier parameters file, or beside none, and a calling run with the
earlier parameters file refuses the pair by the digest.

### 4.4 The fit's cost at genome scale

The fit runs six starts of up to 60 forward-backward passes per sample. **Above 300,000 sites a
sample the parameters are fitted on every k-th site** (k the smallest that brings the count under
300,000), and one more pass over all sites gives every site its probability. The parameters are
averages over the genome — the lengths and the false-heterozygote rate — so a thinned fit estimates them;
what thinning cannot do is place a segment, and the final pass over all sites is what places
them. No input measured so far reaches the threshold (the largest, tomato2, has about 258,000 sites
a sample), so its effect on placement is not yet measured.

## 5. What it does not do

- **It does not replace `estimate-parameters`' coefficient**: that one is still fitted, written to
  the parameters file and used by the hidden-duplication filter and the refinement decision. Only
  the genotype prior reads the per-site value.
- **It does not refit the allele frequencies** of calling's own loop; calling fits them as before,
  under the new prior.
- **`F_az` is not fitted.** It is the cap; fitting it would reopen the 53-Phred penalty the cap was
  restored to prevent (`calling_priors.md` §7).
- **Ploidy above two** is not handled: the model is written for diploids, and a run at another
  ploidy keeps the genome-wide coefficient.

## 6. How it is run

```text
pvc estimate-parameters --reference genome.fa --psp psps/ --output cohort.parameters.toml
pvc call-from-psps --reference genome.fa --psp psps/ --parameters cohort.parameters.toml \
    --output calls.vcf.gz
```

| command | what it does about the segments |
|---|---|
| `estimate-parameters` | after its fits: the first pass, the fit, the segments file beside `--output`, and the `[autozygosity]` section and the first pass's `[misplacement]` rows in `--output`. It fits ploidy 2 only, so the step always applies |
| `call-from-psps --parameters` at ploidy 2 | calls with the segments file beside `--parameters`, as the parameters file says (§4.3). It estimates nothing and writes nothing beside the parameters file |
| `call-from-psps --no-inbreeding-segments` | calls with each sample's genome-wide coefficient, whatever the parameters file says |
| `call-from-psps --defaults`, or at another ploidy | calls with each sample's genome-wide coefficient: there are no segments |

**Estimating and calling are two tasks with two commands** (owner, 2026-12-24). Until then
`call-from-psps` did both, and the option `--inbreeding-segments
estimate|use|estimate-and-call|off`, added that morning, said which a run did: jobs that share a
parameters file, one per chromosome on a cluster, cannot each estimate, because the segments
have to come from everything. With the estimate in `estimate-parameters`, which already runs
once per cohort over the whole genome, no calling run estimates and none needs to be told. The
option, the modes, and the lock a run that estimated held on `<parameters>.autozygosity.lock`
are gone. A cohort called in several runs needs no extra job and no option; the runs can start
together, because they only read (test `per_chromosome_runs_started_together_call_what_one_run_calls`).

**What is left at the command line is one flag, `call-from-psps --no-inbreeding-segments`.** A
flag and not `--inbreeding-segments off`, because the choice left is yes or no, and an option
whose only word is `off` asks what the other words are. It is for comparing the calls with and
without the segments under one parameters file.

**`estimate-parameters` has no option to leave the step out.** A user who knows the samples'
breeding states it with `--inbreeding`, and no decision is taken and no segment written for those samples (§3.6). For
measurement only, `PVC_AUTOZYGOSITY=off` makes `estimate-parameters` skip the first pass and the
fit; the parameters file then says that no segments were estimated (§4.3), holds no first-pass
`[misplacement]` row, and is called with each sample's genome-wide coefficient. The comparison
scripts use it for runs that must match `call-from-alignments`, which has no segments
(`scripts/run_invariance_oracle.sh`, `scripts/code_quality_oracle.sh`). The words the variable
took while it chose what `call-from-psps` did (`estimate`, `use`, `estimate-and-call`) are
refused when a command starts.

**`PVC_AUTOZYGOSITY=off` on a calling run is refused where the run would call with segments**:
`call-from-psps` without `--no-inbreeding-segments`, given a parameters file whose
`[autozygosity]` section has rows. Until 2026-12-24 the variable made such a run call without
them, and calling with them without a word would hand back other genotypes under the old
setting. The refusal names the flag. Where the run calls without segments anyway (the flag, or a
file that says none were estimated) the variable changes nothing and is not refused.

**The same bytes as before the move, for a cohort called in one run.** The first pass is the
same walk with the same settings, the fit is the same code, and the parameters file is carried
between the steps as text, as it was when each step read it back from the disk. Checked on the
code-quality gate's cohorts when the step moved (16 and 63 tomato accessions, HG002 alone, one
tomato sample at about 3 reads a position): the segments file and the final parameters file are
byte-identical, and so is the VCF but for the header line recording the command. None of those
cohorts has a shallow sample whose `[misplacement]` table the first pass fits, so those rows
were compared by the unit tests only. The one thing that can differ is
the order of the samples in the walk: by name now, as typed on the `call-from-psps` command line
before.

**What the regions do.** `estimate-parameters` takes no `--regions`: it walks everything the
psps cover, so the segments are estimated over all of it whichever part a calling run then
calls. **This changes one kind of run**: a single `call-from-psps --regions` run over part of
what the psps cover used to estimate the segments from that part alone, and now calls with
segments estimated from all of it. A calling run over one chromosome reads the same segments file as a run over everything
and looks up the segments of the loci it calls. The fingerprint leaves the regions out (§7), and
that is now harmless in the ordinary sequence, where the estimate always covers every region a
calling run can name. What is left: a contig on which a sample has no site in the first pass has
no segment for that sample, and the sample is called there at its genome-wide mixture (§4.2),
whatever the run.

**The segments are the run's, not the process's**: `RunParameters` holds them and hands them to
calling through `FrozenParameters::local_inbreeding`, so two runs in one process (the test suite)
cannot read each other's. The `[autozygosity]` rows are in sample-name order, so the file, and
the md5 the VCF header records of it, does not depend on the order the psps were named in.
`PVC_AUTOZYGOSITY_KEEP_EMISSIONS`, set to any value, keeps the first pass's emission file for
diagnosis (`examples/autozygosity_probe.rs` reads it). The value is not read: `0` keeps the file,
and so does the variable set to nothing, where `PVC_AUTOZYGOSITY`, `PVC_AUTOZYGOSITY_PRIOR` and
`PVC_AUTOZYGOSITY_CLUSTERS` set to nothing count as unset. `PVC_AUTOZYGOSITY_PRIOR` and
`PVC_AUTOZYGOSITY_CLUSTERS` are read by `estimate-parameters`, which now runs the fit.

**The logs.** The step's lines go into `estimate-parameters`' log (`--log`, or
`pvc_call_parameters.log` beside the output): the first pass's counts and times, the fit's, the
samples by outcome, and a warning naming each untrustworthy sample. Each `call-from-psps` run
says how many samples it calls with their segments and how many segments that is, lists those
samples in its log file, and repeats the warning about the untrustworthy ones.

**What the step adds to `estimate-parameters`.** One more streaming read of the psps' records and
the per-sample fits, on top of the fits from the censuses. On the cohorts it was checked on
(laptop, 4 threads) that is little beside the fits: 0.2 s of 47 s on 16 tomato accessions over
100 kb, 2.3 s of about 6 minutes on 63 accessions over 200 kb, 0.5 s of 16 s on HG002 alone over
317 kb. Those are small regions, where the fits' fixed cost dominates; over a genome the step
costs about what it cost `call-from-psps`, one pass of calling without the records. Peak memory
becomes the first pass's where that is the larger: 37 MB to 101 MB on the 16 accessions, 77 MB
to 271 MB on the 63, about what the calling run over the same psps takes (§4.1, §7).

## 7. Open

- **Clusters inside non-autozygous genome** are not modelled: there a cluster's heterozygotes are
  what the state predicts anyway.
- **The first pass still decodes every psp record the merge builds a locus from**, repeat tracts
  included: it passes them over only after the merge has built them. Skipping them inside the merge
  is what would cut the pass's cost further (report §12.2).
- **A single sample is never judged inbred** (§3.6). Telling its autozygosity from the population's
  haplotype structure needs per-site frequencies: a cohort, or a reference panel's.
- **The step-one threshold rests on one simulated block divergence and block length**: the outbred
  samples' highest evidence, 0.013 a site, and the least-autozygous hybrids' lowest, 0.034, are a
  factor of 1.5 and 1.7 from it.
- **`call-from-alignments`** calls without segments (§2).
- *From the review of 2026-12-20 (`windowed_inbreeding_2026-12-20.md`), for the owner:*
  - **Across a gap longer than both segment lengths the chain swaps state** (§3.5): with both at
    300 kb, P(autozygous → autozygous) across 5 Mb is 6 in 100 million, not the long-run share. A
    two-state continuous-time chain gives `P(stay) = π + (1 − π)·exp(−d·(1/ℓ_az + 1/ℓ_naz))`, but
    its M-step for the lengths loses the one-dimensional form; restarting at the long-run share
    across every gap over 100 kb is cheap but throws away what a 200 kb gap keeps. Matters at the
    megabase gaps between a region-restricted run's regions. Needs a decision and an accuracy run.
  - ~~**The large-cohort recipe** (`doc/user/recipes.md`, one `call-from-psps` per chromosome
    sharing one `--parameters`) is refused at the second job with the step on (§6).~~ Done
    2026-12-24: `estimate-parameters` estimates the segments, and the recipe's calling jobs take
    no option.
  - **Below five samples every sample is `not_inbred`**, yet `estimate-parameters` still runs the
    first pass and the six-start fit, and records the fits in `[autozygosity]` (HG002 chr20
    alone: 14 s → 29 s of calling when the step ran there, report of 2026-12-06 §8.1; that time
    is now spent in `estimate-parameters`). Under the
    read-stray model the pass is still needed for a shallow sample's table; the fit is not, and
    skipping it below five samples would leave the rows out of the file. For the owner.
  - ~~**`--inbreeding-segments off` fits no first-pass misplacement table** (§2): should it still
    run the pass for them?~~ Settled by the move (2026-12-24): the tables are fitted by
    `estimate-parameters` and are in the file whatever a calling run does about the segments.
    Only `PVC_AUTOZYGOSITY=off`, a measurement switch, leaves them out.
  - **The fit's memory grows with threads × sites**: about 73 bytes a site for each sample being
    fitted, one per thread (110 before 2026-12-20), outside the 2 GB batch budget; 7 million sites
    on 48 threads is about 25 GB. Bounding it means fitting fewer samples at once.
  - **The first pass runs at the built-in value of the calling options that shape it**
    (`--max-depth`, the reads-per-position cap, `--max-generic-alleles`, `--max-locus-span`, the
    low-base-quality weight), and the fingerprint does not record them. A calling run that
    changes one calls with segments whose likelihoods were computed under the built-in value.
    Until 2026-12-24 the estimate ran inside the calling command and took that command's values.
    If that matters, `estimate-parameters` needs the same options, or the segments file has to
    record the values and calling refuse others.
  - **Segments for a parameters file the user edited** (review of 2026-12-25, §4.3). There is
    no way to estimate them: `estimate-parameters` refits every number, and `call-from-psps` no
    longer estimates. The choices are to leave it so (an edited file is called without
    segments), or to give `estimate-parameters` a way to run only the step under a file it is
    handed. For the owner.
  - **The fingerprint leaves the regions out.** Harmless since 2026-12-24 where
    `estimate-parameters` walks everything the psps cover (§6).
  - **Thousands of samples**: the first pass and the fit now add their time and memory to
    `estimate-parameters`, not to the first calling run. Not measured past 63 samples in the new
    place; the pass costs about what a calling pass over the same psps costs without the
    records (§2), and the fit's memory is the item above.
