//! Floating-point functions that return the same bits on every platform.
//!
//! Rust's `f64::ln`, `exp`, `powf` and the other transcendental methods hand their work to the
//! operating system's maths library — glibc on Linux, Apple's libm on macOS — and IEEE 754 does not
//! require those to round alike. For `exp` they differ in the last binary place on between one
//! argument in 540 and one in 2,700, and a one-unit difference is enough to flip a tie: on 2026-09-13
//! one did, and a repeat tract measured a base longer on macOS than on Linux. A caller whose output
//! depends on the machine cannot be checked on one machine for another.
//!
//! Every function here computes in Rust instead — through the [`libm`] crate, for `exp` by a
//! table-driven algorithm written here, or for `powi` as plain multiplication — so the same argument
//! gives the same bits wherever the binary runs. On aarch64
//! and x86_64, libm's only processor-specific code is `sqrt`, `fma` and (on aarch64) `rint`, which
//! IEEE 754 requires to be rounded exactly; `pow` calls `sqrt`, and none of the functions this module
//! uses calls `fma`. The pinned bits in the tests were recorded on aarch64 macOS and aarch64 Linux; x86_64
//! is covered by the source, not yet by a run. The measurements behind this module — speed, and how
//! often each function's bits differ from each platform's library — are in
//! `doc/devel/reports/implementations/portable_float_A2_libm_vs_std_2026-09-14.md`.
//!
//! **What stays on std.** `+ − × ÷`, `sqrt`, `abs`, `floor` and the comparisons are rounded exactly
//! by IEEE 754 or involve no rounding, so std's are already portable. `ln Γ` is
//! [`genetics::lgamma`](crate::genetics::lgamma), which has always called libm.
//!
//! **What it costs.** libm's `ln` takes 0.5 to 1.5 ns a call more than the platform's, and `exp` up
//! to 3.3 ns more, on an Apple M5 Pro and in an arm64 Linux VM. That made the parameter fit about 30%
//! slower and the calling commands at most 3% slower (report
//! `portable_float_A3_caller_baseline_2026-09-14.md`), which is why `exp` was later replaced by the
//! table-driven version (`doc/devel/implementation_plans/portable_float.md`, Milestone D).
//!
//! **Nothing else may call std's versions.** `clippy.toml` refuses `f64::ln`, `exp`, `powf`, `powi`
//! and the other transcendental methods, and their `f32` twins, in every target, each with a message
//! pointing here. Two places allow them on purpose: this module's tests, which compare against
//! std, and the examples, which are research tools outside the guarantee.
//! `scripts/check_float_ban.sh` proves every entry still refuses its method.

mod table_exp;

/// The natural logarithm, `ln x`.
#[inline]
pub fn ln(x: f64) -> f64 {
    libm::log(x)
}

/// **[`ln`] of every value of an array**, with the same bits, several values an instruction.
///
/// The steps of `libm`'s `log` for a positive normal number, which have no branch, so the compiler
/// can take them for two or four values at once. A value they do not hold for — zero, subnormal,
/// negative, infinite or NaN — goes through [`ln`] itself.
#[inline]
pub fn ln_each<const N: usize>(values: [f64; N]) -> [f64; N] {
    // libm's own constants (`log.rs`), by their bits.
    const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
    const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
    const LG1: f64 = f64::from_bits(0x3fe5_5555_5555_5593);
    const LG2: f64 = f64::from_bits(0x3fd9_9999_9997_fa04);
    const LG3: f64 = f64::from_bits(0x3fd2_4924_9422_9359);
    const LG4: f64 = f64::from_bits(0x3fcc_71c5_1d8e_78af);
    const LG5: f64 = f64::from_bits(0x3fc7_4664_96cb_03de);
    const LG6: f64 = f64::from_bits(0x3fc3_9a09_d078_c69f);
    const LG7: f64 = f64::from_bits(0x3fc2_f112_df3e_5244);
    /// The high word of `√2/2`: a value is scaled by a power of two into `[√2/2, √2]`.
    const SQRT_HALF_HIGH: u64 = 0x3fe6_a09e;
    /// `2⁵²`: a whole number below it, written in this number's low bits, is that number added.
    const TWO_TO_52: f64 = f64::from_bits(0x4330_0000_0000_0000);

    let mut logs = [0.0; N];
    for (log, value) in logs.iter_mut().zip(values) {
        let bits = value.to_bits();
        let high = (bits >> 32).wrapping_add(0x3ff0_0000 - SQRT_HALF_HIGH);
        // The exponent, as a double without an integer conversion, which SSE2 cannot do in lanes.
        let exponent =
            f64::from_bits(TWO_TO_52.to_bits() | ((high >> 20) & 0xfff)) - (TWO_TO_52 + 1023.0);
        let scaled = (((high & 0x000f_ffff) + SQRT_HALF_HIGH) << 32) | (bits & 0xffff_ffff);
        let f = f64::from_bits(scaled) - 1.0;
        let half_square = 0.5 * f * f;
        let s = f / (2.0 + f);
        let z = s * s;
        let w = z * z;
        let even = w * (LG2 + w * (LG4 + w * LG6));
        let odd = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
        *log = s * (half_square + (odd + even)) + exponent * LN2_LO - half_square
            + f
            + exponent * LN2_HI;
    }
    for (log, value) in logs.iter_mut().zip(values) {
        if !(value.is_normal() && value > 0.0) {
            *log = ln(value);
        }
    }
    logs
}

/// `e` raised to `x`.
///
/// **Computed by table lookup, not by `libm::exp`**: the algorithm glibc and musl use, written in
/// Rust in [`table_exp`]. `libm`'s rational-function `exp` takes 1.3 to 2.1 times as long a call as
/// glibc's outside underflow, and `exp` took about a fifth of the parameter fit's CPU time. Plain
/// Rust arithmetic, so the same argument gives the same bits on every platform.
#[inline]
pub fn exp(x: f64) -> f64 {
    table_exp::exp(x)
}

/// `base` raised to the real power `exponent`.
#[inline]
pub fn powf(base: f64, exponent: f64) -> f64 {
    libm::pow(base, exponent)
}

/// `base` raised to the integer power `exponent`, by repeated squaring.
///
/// **Written out rather than calling `f64::powi`.** At run time std's `powi` executes this same
/// square-and-multiply loop, and the two agreed on every argument measured, on both platforms. But
/// when both operands are known while building, the compiler computes std's `powi` itself, with the
/// build machine's `pow` — and that came out different from the run-time value in 15 of 20 cases, by
/// up to 26 units in the last place. Which calls get computed early depends on inlining, so the same
/// source line could give different bits in two builds. This loop is ordinary multiplication, which
/// the compiler can only evaluate exactly.
#[inline]
pub fn powi(base: f64, exponent: i32) -> f64 {
    let mut square = base;
    let mut remaining = exponent.unsigned_abs();
    let mut product = 1.0;
    loop {
        if remaining & 1 == 1 {
            product *= square;
        }
        remaining >>= 1;
        if remaining == 0 {
            break;
        }
        square *= square;
    }
    if exponent < 0 { 1.0 / product } else { product }
}

/// The base-10 logarithm, `log₁₀ x`.
#[inline]
pub fn log10(x: f64) -> f64 {
    libm::log10(x)
}

/// `ln(1 + x)`, accurate when `x` is near zero.
#[inline]
pub fn ln_1p(x: f64) -> f64 {
    libm::log1p(x)
}

/// `ln Σ exp(v)` over a slice, in two passes: the largest entry, then the sum of every entry's
/// exponential relative to it. `−∞` where every entry is impossible (or the slice is empty).
///
/// **One copy for the whole crate**: the SNP/indel fit, the contamination fit and the site quality
/// each had this function, token for token. Not to be merged with
/// `paralog::locus_score::log_add_exp`, which replaces `ln_1p` with a cubic series for speed and so
/// differs in the last bits.
#[inline]
pub fn ln_sum_exp(values: &[f64]) -> f64 {
    let largest = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if largest == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    largest + ln(values.iter().map(|v| exp(v - largest)).sum::<f64>())
}

/// `ln(e^a + e^b)`, shifted by the larger so neither exponential overflows.
///
/// **The two `−∞` short-circuits are a saving and a floor — not a correctness guard on any row
/// the genotype prior can produce.** An earlier version of this comment claimed otherwise and was
/// wrong; it is recorded here because the claim reads as load-bearing and is cheap to believe.
/// Measured: delete either short-circuit, or both, and every entry of every fixture in
/// `calling::genotype_prior::dirichlet_multinomial` is bit-identical. The general path already
/// returns the finite argument exactly when the other is `−∞`, because `a.max(b)` picks the finite
/// one and `ln(1 + 0)` is `0`.
///
/// What they do buy is two things:
///
/// - **A saving on the ordinary case, and it is the second guard that provides it.** At `F = 0` the
///   prior's identical-by-descent branch is `−∞` on every homozygous genotype, so the guard on `b`
///   fires and skips two `exp` and a `ln` per homozygote. **This is why the mixture floors `1 − F`
///   and not `F`**: flooring both would put every outbred sample down the general path to move
///   nothing.
/// - **A pair of `−∞` arguments returns `−∞` rather than `NaN`.** `−∞ − −∞` is the only route to a
///   `NaN` here. Since the mixture floors `1 − F`, argument `a` is now never `−∞`, so the first
///   guard cannot fire from any coefficient and the pair needs a concentration entry of zero, which
///   [`Concentration::new`](crate::calling::genotype_prior::Concentration) refuses. The guard stays
///   because this is a shared helper and the next caller may not floor.
///
/// Ported from the same engine as the mixture, whose own comment gives the saving as the reason.
///
/// **Two callers**: the genotype prior's mixture of its two branches, and the site quality's
/// collapse step, which folds a row over genotypes into a row over non-reference copy counts
/// (`doc/devel/ng/spec/calling_quality.md` §5.2). A second spelling of this would let them
/// disagree about `−∞` without anything saying so, and the `−∞` guards are exactly what the
/// collapse needs: an entry no genotype reached stays impossible rather than becoming a `NaN`.
#[inline]
pub fn log_sum_exp_2(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let larger = a.max(b);
    larger + ln(exp(a - larger) + exp(b - larger))
}

/// `eˣ − 1`, accurate when `x` is near zero.
#[inline]
pub fn exp_m1(x: f64) -> f64 {
    libm::expm1(x)
}

#[cfg(any(test, feature = "bench-fixtures"))]
/// The sine of `x` radians.
#[inline]
pub fn sin(x: f64) -> f64 {
    libm::sin(x)
}

#[cfg(any(test, feature = "bench-fixtures"))]
/// The cosine of `x` radians.
#[inline]
pub fn cos(x: f64) -> f64 {
    libm::cos(x)
}

#[cfg(test)]
#[allow(
    clippy::disallowed_methods,
    reason = "these tests compare crate::float with std's methods on purpose"
)]
mod tests {
    use super::*;
    use std::hint::black_box;

    /// Outputs pinned as bits. They were produced by this module and were the same on both
    /// platforms recorded, so a change here means libm, the table-driven `exp`, or the function a
    /// name delegates to, changed.
    #[test]
    fn outputs_are_pinned_to_the_bit() {
        let pinned: [(&str, f64, u64); 16] = [
            ("ln(0.3)", ln(black_box(0.3)), PINNED[0]),
            ("ln(1e-300)", ln(black_box(1e-300)), PINNED[1]),
            ("ln(12345.678)", ln(black_box(12_345.678)), PINNED[2]),
            ("exp(-0.7)", exp(black_box(-0.7)), PINNED[3]),
            ("exp(-700.25)", exp(black_box(-700.25)), PINNED[4]),
            ("exp(13.5)", exp(black_box(13.5)), PINNED[5]),
            (
                "powf(10, -2.7)",
                powf(black_box(10.0), black_box(-2.7)),
                PINNED[6],
            ),
            (
                "powf(0.999, 150.5)",
                powf(black_box(0.999), black_box(150.5)),
                PINNED[7],
            ),
            (
                "powi(0.999, 299)",
                powi(black_box(0.999), black_box(299)),
                PINNED[8],
            ),
            (
                "powi(0.7, -9)",
                powi(black_box(0.7), black_box(-9)),
                PINNED[9],
            ),
            ("log10(3e-7)", log10(black_box(3e-7)), PINNED[10]),
            ("ln_1p(1.4e-4)", ln_1p(black_box(1.4e-4)), PINNED[11]),
            ("ln_1p(-0.3)", ln_1p(black_box(-0.3)), PINNED[12]),
            ("exp_m1(-1e-9)", exp_m1(black_box(-1e-9)), PINNED[13]),
            ("sin(0.77)", sin(black_box(0.77)), PINNED[14]),
            ("cos(1.2)", cos(black_box(1.2)), PINNED[15]),
        ];
        let moved: Vec<String> = pinned
            .iter()
            .filter(|(_, value, bits)| value.to_bits() != *bits)
            .map(|(name, value, bits)| {
                format!(
                    "{name} = {value:e}: bits {:#018x}, pinned {bits:#018x}",
                    value.to_bits()
                )
            })
            .collect();
        assert!(moved.is_empty(), "outputs moved:\n{}", moved.join("\n"));
    }

    /// [`ln_each`] gives [`ln`]'s bits: over every exponent, around 1 and the two ends of the
    /// range its values are scaled to, and on the values that go through [`ln`] itself.
    #[test]
    fn ln_each_gives_the_bits_of_ln() {
        let mut values = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE / 8.0,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ];
        for centre in [1.0_f64, 0.5_f64.sqrt(), 2.0_f64.sqrt(), 2.0] {
            values.extend((0..2_000).map(|i| f64::from_bits(centre.to_bits() - 1_000 + i)));
        }
        let mut state = 7_u64;
        for exponent in 1..2047_u64 {
            for _ in 0..200 {
                state = crate::splitmix::splitmix64(state);
                values.push(f64::from_bits((exponent << 52) | (state >> 12)));
            }
        }
        for chunk in values.chunks_exact(8) {
            let chunk: [f64; 8] = black_box(chunk.try_into().expect("eight values"));
            for (value, log) in chunk.into_iter().zip(ln_each(chunk)) {
                let one = ln(value);
                assert!(
                    log.to_bits() == one.to_bits() || (log.is_nan() && one.is_nan()),
                    "ln({value:e}) = {log:e} for {one:e}"
                );
            }
        }
    }

    /// Recorded on 2026-09-14 on macOS (aarch64) and in the Linux container (aarch64, glibc); both
    /// gave these bits. `exp(13.5)` was re-recorded on 2026-09-15 for the table-driven `exp`; the
    /// other two `exp` values did not move.
    const PINNED: [u64; 16] = [
        0xbff3_4378_fcbd_a721,
        0xc085_9634_47f8_7fb5,
        0x4022_d795_5979_1e31,
        0x3fdf_c80d_b9dd_5542,
        0x00ca_f5fe_9a48_5c8e,
        // exp(13.5): the table-driven `exp` gives the correctly rounded bits (0.44 of a step from
        // the true value, computed at 200 bits); libm's `exp` gave the next double up, `…ad8c`.
        0x4126_4290_bd5c_ad8b,
        0x3f60_585e_4c78_b079,
        0x3feb_86dd_50c8_818a,
        0x3fe7_b9f2_2a00_1e23,
        0x4038_c7eb_2c93_fcc8,
        0xc01a_176d_869b_02a0,
        0x3f22_594a_ab5c_4c32,
        0xbfd6_d3c3_24e1_3f4e,
        0xbe11_2e0b_e801_f1d9,
        0x3fe6_46bd_686f_ecc6,
        0x3fd7_30de_943b_79d4,
    ];

    /// Each function computes what its name says: within a few units in the last place of std's,
    /// which is the platform's library. Catches a name wired to the wrong libm function, which the
    /// pinned bits alone would only report as "changed".
    #[test]
    fn each_function_agrees_with_std_to_within_a_few_units_in_the_last_place() {
        /// Equal, or of one sign and at most four representable numbers apart. Counting steps
        /// rather than a relative tolerance keeps the slack at subnormal results, where
        /// `ε · |value|` rounds to zero. `+0.0 == −0.0` counts as equal.
        fn close(ours: f64, platform: f64) -> bool {
            if ours.to_bits() == platform.to_bits() || ours == platform {
                return true;
            }
            ours.is_sign_negative() == platform.is_sign_negative()
                && (ours.to_bits() as i64 - platform.to_bits() as i64).abs() <= 4
        }
        let x_values = black_box([
            1e-300, 1e-12, 0.001, 0.3, 0.999_999, 1.0, 2.0, 12_345.678, 1e12,
        ]);
        for x in x_values {
            assert!(close(ln(x), x.ln()), "ln({x})");
            assert!(close(log10(x), x.log10()), "log10({x})");
        }
        for x in black_box([-745.0, -700.25, -20.0, -1e-9, 0.0, 0.7, 13.5, 700.0]) {
            assert!(close(exp(x), x.exp()), "exp({x})");
            assert!(close(exp_m1(x), x.exp_m1()), "exp_m1({x})");
        }
        for x in black_box([-0.999, -0.3, -1e-12, 0.0, 1.4e-4, 1.0, 1e6]) {
            assert!(close(ln_1p(x), x.ln_1p()), "ln_1p({x})");
        }
        for x in black_box([0.0, 1e-3, 0.77, 1.2, std::f64::consts::FRAC_PI_2, 3.0, -2.5]) {
            assert!(close(sin(x), x.sin()), "sin({x})");
            assert!(close(cos(x), x.cos()), "cos({x})");
        }
        for (base, exponent) in black_box([
            (10.0, -2.7),
            (0.999, 150.5),
            (2.0, 0.5),
            (1e-30, 0.1),
            (7.0, 3.0),
        ]) {
            assert!(
                close(powf(base, exponent), base.powf(exponent)),
                "powf({base}, {exponent})"
            );
        }
    }

    /// The written-out `powi` gives std's run-time bits — the property that made writing it out
    /// change nothing at a call whose operands are not known while building.
    #[test]
    fn powi_matches_std_at_run_time_on_every_base_and_exponent_tried() {
        for base_index in 0..200 {
            let base = black_box(1e-6 + f64::from(base_index) * 0.012_345);
            for exponent in -40..=300 {
                let exponent = black_box(exponent);
                assert_eq!(
                    powi(base, exponent).to_bits(),
                    base.powi(exponent).to_bits(),
                    "powi({base}, {exponent})"
                );
            }
        }
    }

    /// The edges, against std at run time as well as against constants: extreme exponents, negative
    /// and signed-zero bases, infinities, NaN, and results that overflow before the reciprocal.
    #[test]
    fn powi_matches_std_at_run_time_on_its_edges() {
        let bases = [
            0.0,
            -0.0,
            -1.0,
            -0.5,
            -2.0,
            1.0,
            2.0,
            1e-200,
            1e200,
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        let exponents = [
            i32::MIN,
            i32::MIN + 1,
            -1025,
            -2,
            -1,
            0,
            1,
            2,
            3,
            1024,
            i32::MAX,
        ];
        for base in bases {
            for exponent in exponents {
                let ours = powi(black_box(base), black_box(exponent));
                let platform = black_box(base).powi(black_box(exponent));
                assert!(
                    ours.to_bits() == platform.to_bits() || (ours.is_nan() && platform.is_nan()),
                    "powi({base}, {exponent}): {ours:e} against std's {platform:e}"
                );
            }
        }
    }

    #[test]
    fn powi_handles_its_edges() {
        assert_eq!(powi(0.37, 0), 1.0);
        assert_eq!(powi(0.0, 0), 1.0);
        assert_eq!(powi(2.0, 10), 1024.0);
        assert_eq!(powi(2.0, -2), 0.25);
        assert_eq!(powi(-2.0, 3), -8.0);
        assert_eq!(powi(0.0, -1), f64::INFINITY);
        assert_eq!(powi(2.0, i32::MIN), 0.0);
        assert!(powi(f64::NAN, 3).is_nan());
    }

    /// **The `−∞` guards, pinned directly**, because no row fixture can fail on them.
    ///
    /// Measured: delete either guard, or both, and every entry of every genotype-prior row is
    /// bit-identical — the unguarded path computes `a + ln(1 + 0)`, which is `a` exactly. What the
    /// guards genuinely decide is the both-`−∞` pair, which without them is `−∞ − −∞` and so a
    /// `NaN`. That pair means both branches of the prior's mixture are impossible, and the answer
    /// to it is an impossible genotype, not a missing number.
    #[test]
    fn log_sum_exp_2_returns_the_finite_argument_when_the_other_is_impossible() {
        assert_eq!(log_sum_exp_2(f64::NEG_INFINITY, -3.5), -3.5);
        assert_eq!(log_sum_exp_2(-3.5, f64::NEG_INFINITY), -3.5);
        assert_eq!(
            log_sum_exp_2(f64::NEG_INFINITY, f64::NEG_INFINITY),
            f64::NEG_INFINITY,
            "two impossible branches make an impossible genotype, not a NaN"
        );
        // The ordinary case is still the log-sum-exp: ln(e^0 + e^0) = ln 2.
        assert!((log_sum_exp_2(0.0, 0.0) - std::f64::consts::LN_2).abs() < 1e-15);
        // And the shift by the larger argument is what keeps it finite when one side is far away:
        // without it `exp(-800)` underflows to zero and `exp(800)` overflows to infinity.
        assert!((log_sum_exp_2(-800.0, -800.0) - (-800.0 + std::f64::consts::LN_2)).abs() < 1e-12);
    }

    #[test]
    fn ln_sum_exp_is_impossible_only_when_every_entry_is() {
        assert_eq!(ln_sum_exp(&[]), f64::NEG_INFINITY);
        assert_eq!(
            ln_sum_exp(&[f64::NEG_INFINITY, f64::NEG_INFINITY]),
            f64::NEG_INFINITY
        );
        assert_eq!(ln_sum_exp(&[f64::NEG_INFINITY, -3.5]), -3.5);
        let three = ln_sum_exp(&[-800.0, -800.0, -800.0]);
        assert!((three - (-800.0 + 3.0_f64.ln())).abs() < 1e-12);
    }

    #[test]
    fn the_logarithms_and_exponentials_keep_their_limits() {
        assert_eq!(ln(0.0), f64::NEG_INFINITY);
        assert!(ln(-1.0).is_nan());
        assert_eq!(ln(1.0), 0.0);
        assert_eq!(exp(0.0), 1.0);
        assert_eq!(exp(f64::NEG_INFINITY), 0.0);
        assert_eq!(exp(710.0), f64::INFINITY);
        assert_eq!(ln_1p(-1.0), f64::NEG_INFINITY);
        assert_eq!(exp_m1(0.0), 0.0);
        assert_eq!(log10(1000.0), 3.0);
        assert_eq!(powf(2.0, 10.0), 1024.0);
    }
}
