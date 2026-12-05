# Fix application report: reads/regions/CLI and fits reviews of 2026-12-05

**Date:** 2026-12-05
**Source reviews:** `doc/devel/reports/reviews/code_review_reads_regions_cli_2026-12-05.md`,
`doc/devel/reports/reviews/code_review_fits_2026-12-05.md` (both written against fa13b81c; `src/`
is the same at main 874dfdba)
**Branch:** `review-fixes-2026-12-05`, from main 874dfdba
**Scope set by the coordinator:** the findings listed below as applied. Three findings await the
owner and were not touched: fits finding 1 (a small batch's contamination frequency includes the
sample itself), reads finding 2 (requested bases in an STR's flank window go uncalled), reads
finding 4 (the shift check caps true SNPs on a read's last bases). Two others were not in the
requested set: fits finding 2 (the likelihood-ratio bar per library) and reads finding 5 (the
census's second walk over CRAM).

**Rule for every fix: no VCF, psp or parameters-file byte may change.** Results of the
byte-identity gate are in §3.

## 1. Findings

| Review | Finding | Status | Commit |
|---|---|---|---|
| reads | 1 Major: std `powf`/`log10` in the shift check's quality cap | Applied | 366af962 |
| reads | (suggested with 1) `clippy::disallowed_methods` an error | Applied | 8369a84c, 4a008cb4 |
| reads | 2 Major: flank-window bases dropped at region edges | Not touched (owner) | — |
| reads | 3 Minor: read-order test cannot fail for the phase defect | Applied with adaptation (doc corrected, phased-genotype check added) | 4774c8b2 |
| reads | 4 Minor: shift check caps SNPs at read ends | Not touched (owner) | — |
| reads | 5 Minor: census flank walk on CRAM | Not in scope | — |
| reads | 6 Nit: refusal names `samtools index` (a `.bai`) | Applied with adaptation (BAM gets `-c`, CRAM keeps plain) | cf97049a |
| reads | 7 Nit: stray doc comments, `preflight_…` test name | Applied | cf97049a |
| reads | 8 Nit: `ssr_bundle_bp` counts the flank window | Applied | e330ec93 |
| reads | 9 Nit: unused read-ahead in the locus iterator | Applied | 06892c6c |
| fits | 1 Blocker: batch frequency includes the sample | Not touched (owner) | — |
| fits | 2 Minor: likelihood-ratio bar per library | Not in scope | — |
| fits | 3 Minor: posterior lists shorter than the positions | Applied | 68e5a685 |
| fits | 4 Minor: walk bytes a record do not follow alleles | Applied with adaptation (limit documented, not scaled) | cb393325 |
| fits | nit: refine.rs rounds doc, `Phasing::new` doc | Applied | 7ccdedbb |
| fits | nit: indented `#` line in the batches file | Applied | 177584ab |
| fits | nit: comment on the second test's null | Applied | 7ccdedbb |

## 2. Notes on each fix

**reads 1.** The cap is now `10 · float::log10(1 + float::powf(10, −x))`. The cross-platform
digests (`cargo test --lib cli::cross_platform_digests`, 5 tests) pass unchanged, as expected
since the cap is rounded to an integer; nothing was re-recorded.

**`disallowed_methods` deny.** Set in `Cargo.toml`'s `[lints.clippy]`, so it reaches every target.
After the fix above, `cargo clippy --all-targets` reports no hit: the examples and `src/float.rs`'s
tests already allow the lint by name. Running `scripts/check_float_ban.sh` showed the canary was
broken on main: it runs clippy with `-D warnings`, and the library's one clippy warning
(`too_many_arguments` on `cap_shift_explained_bases`, new in fa13b81c) stopped the canary
compiling. That function now carries the crate's usual `#[allow]` with a reason, and the canary
reports all 52 entries refusing their method.

**reads 3.** Making the test fail for the defect needs a fixture with reads that disagree with
their haplotype, built and checked against 70a20d5e^; that is not cheap, so the doc was corrected
instead. It now says the test guards the calls, names the walker unit test that catches the phase
defect, and the deep fixture is checked to write at least one phased (`|`) genotype.

**reads 6.** `samtools index -c` on a CRAM still writes a `.crai` (htslib ignores the CSI shift for
CRAM), but naming `-c` there would suggest a limit a `.crai` does not have. The message is chosen
by the file's extension: BAM `samtools index -c <path>`, CRAM `samtools index <path>`. A new test
pins the CRAM message.

**reads 8.** Both counters (the reference walk's `charge_region` and the catalog reader's) charge
the members' hull, smallest start to largest end, through `bundle_hull_len`. This is a diagnostic
in the typing tally and the `typed-regions` log line; it changes no region.

**reads 9.** The iterator now reads the next region when the current one drains. Regions, their
order and where a stream failure is reported are unchanged.

**fits 3.** `fit_contamination_over` asserts, after the one-sample refusal, that each of the two
posterior lists is empty or holds one value a position.

**fits 4.** Not scaled: the one calibration point that can be trusted is tomato25, whose mean
alleles a record was not measured, so a fixed part and a part an allele cannot be fitted. The
constant's doc says so, and the memory warning now says the figure was measured on 2,176 tomato
samples and that records with more alleles hold more. **The estimate sets no default budget**: it
only decides whether a run logs a warning (`refinement_memory_checked` returns the decision with
only its memory watch filled; `check_the_windows_memory` only warns).

## 3. Validation

Native cargo on the laptop (macOS arm64, Rust 1.98.0), `CARGO_BUILD_JOBS=3`, at 7ccdedbb:

- `cargo test --lib --tests` → exit 0: 5,453 passed, 0 failed, 10 ignored.
- `cargo clippy --lib --tests` → exit 0; the only warnings are two dead-code warnings in the
  vendored `noodles-cram`. `cargo clippy --all-targets` reports no error either.
- `scripts/check_float_ban.sh` → all 52 entries in `clippy.toml` refuse their method.
- `cargo test --lib cli::cross_platform_digests` → 5 passed, unchanged digests.
- `scripts/code_quality_oracle.sh --identity` → exit 0, **all 66 checksums match the baseline**
  (catalogs, psps, parameters files, VCFs, window coverage). Run while other agents were
  building; identity mode compares no timing.
- `rustfmt --check` on every touched file → clean.

Not run: `cargo doc`, `cargo audit`, the criterion benches (no fix touches a hot path except the
shift check's cap, which changes one expression to the equivalent portable call).

`PROJECT_STATUS.md` was not updated: it has no December entries and no block for these features.
