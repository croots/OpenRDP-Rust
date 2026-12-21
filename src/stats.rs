//! Statistical routines matching the SciPy semantics used by the Python
//! reference implementation.
//!
//! The Python code relies on `scipy.stats.chi2_contingency`, `scipy.stats.chi2.sf`,
//! `scipy.stats.norm.ppf/sf`, `scipy.stats.pearsonr`, `scipy.stats.binom.logsf`
//! and `scipy.ndimage.gaussian_filter1d`.  This module reproduces the numerical
//! behaviour of those routines closely enough that downstream discrete choices
//! (peak selection, thresholding) agree.

use std::f64::consts::PI;

/// Natural logarithm of the gamma function (Lanczos approximation).
pub fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];

    if x < 0.5 {
        // Reflection formula.
        (PI / (PI * x).sin()).ln() - ln_gamma(1.0 - x)
    } else {
        let x = x - 1.0;
        let mut a = C[0];
        let t = x + G + 0.5;
        for (i, &c) in C.iter().enumerate().skip(1) {
            a += c / (x + i as f64);
        }
        0.5 * (2.0 * PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
    }
}

/// Regularized upper incomplete gamma function `Q(a, x)`.
pub fn gammainc_q(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return 1.0;
    }

    const EPS: f64 = 1e-16;
    const FPMIN: f64 = 1e-300;
    const MAXIT: usize = 2000;

    if x < a + 1.0 {
        // Series representation for P(a, x).
        let mut ap = a;
        let mut del = 1.0 / a;
        let mut sum = del;
        for _ in 0..MAXIT {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * EPS {
                break;
            }
        }
        let p = sum * (-x + a * x.ln() - ln_gamma(a)).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Continued fraction representation for Q(a, x).
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..MAXIT {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < EPS {
                break;
            }
        }
        let q = h * (-x + a * x.ln() - ln_gamma(a)).exp();
        q.clamp(0.0, 1.0)
    }
}

/// Survival function of the chi-squared distribution.
pub fn chi2_sf(x: f64, df: f64) -> f64 {
    if x < 0.0 {
        return 1.0;
    }
    if x == 0.0 {
        return 1.0;
    }
    gammainc_q(df / 2.0, x / 2.0)
}

/// Continued fraction for the regularized incomplete beta function.
fn betacf(a: f64, b: f64, x: f64) -> f64 {
    const MAXIT: usize = 2000;
    const EPS: f64 = 3e-16;
    const FPMIN: f64 = 1e-300;

    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;

    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;

    for m in 1..=MAXIT {
        let m = m as f64;
        let m2 = 2.0 * m;

        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;

        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;

        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

/// Regularized incomplete beta function `I_x(a, b)`.
pub fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    }
}

/// log survival function of the binomial distribution: `log(P(X > k))`.
pub fn binom_logsf(k: f64, n: f64, p: f64) -> f64 {
    if k < 0.0 {
        return 0.0;
    }
    if k >= n {
        return f64::NEG_INFINITY;
    }
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return 0.0;
    }
    // P(X > k) = I_p(k + 1, n - k)
    betai(k + 1.0, n - k, p).ln()
}

/// Standard normal cumulative distribution function.
pub fn norm_cdf(x: f64) -> f64 {
    0.5 * libm::erfc(-x / std::f64::consts::SQRT_2)
}

/// Standard normal survival function.
pub fn norm_sf(x: f64) -> f64 {
    0.5 * libm::erfc(x / std::f64::consts::SQRT_2)
}

/// Inverse standard normal CDF (Acklam's algorithm with Halley refinement).
pub fn norm_ppf(p: f64) -> f64 {
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }

    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;

    let mut x = if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };

    // Two Halley refinement steps.
    for _ in 0..2 {
        let e = norm_cdf(x) - p;
        let u = e * (2.0 * PI).sqrt() * (x * x / 2.0).exp();
        x -= u / (1.0 + x * u / 2.0);
    }
    x
}

/// Pearson correlation coefficient, matching `scipy.stats.pearsonr`: the result
/// is clipped to [-1, 1], and for two points (the only case used, via
/// `identify_recombinant`) it is rounded to exactly -1 or 1. Without this,
/// rounding error such as -1.0000000000000002 broke ties in
/// `identify_recombinant`'s argmin differently from Python, so the wrong
/// sequence of a triplet was sometimes labelled the recombinant.
pub fn pearson_r(x: &[f64], y: &[f64]) -> f64 {
    let r = pearson_r_raw(x, y).clamp(-1.0, 1.0); // clamp keeps NaN
    if x.len() == 2 {
        r.round()
    } else {
        r
    }
}

fn pearson_r_raw(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for (a, b) in x.iter().zip(y.iter()) {
        let dx = a - mx;
        let dy = b - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    sxy / (sxx.sqrt() * syy.sqrt())
}

/// Chi-squared test of independence on a contingency table, matching
/// `scipy.stats.chi2_contingency`.
///
/// Returns `(chi2, p_value, dof)`.
pub fn chi2_contingency(table: &[Vec<f64>], correction: bool) -> (f64, f64, usize) {
    let nrows = table.len();
    let ncols = if nrows > 0 { table[0].len() } else { 0 };
    let total: f64 = table.iter().flat_map(|r| r.iter()).sum();

    let row_sums: Vec<f64> = table.iter().map(|r| r.iter().sum()).collect();
    let mut col_sums = vec![0.0; ncols];
    for row in table {
        for (j, v) in row.iter().enumerate() {
            col_sums[j] += v;
        }
    }

    let mut expected = vec![vec![0.0; ncols]; nrows];
    for i in 0..nrows {
        for j in 0..ncols {
            expected[i][j] = row_sums[i] * col_sums[j] / total;
        }
    }

    let dof = nrows * ncols - nrows - ncols + 1;
    if dof == 0 {
        return (0.0, 1.0, 0);
    }

    // Copy observed so Yates' correction can adjust it.
    let mut observed: Vec<Vec<f64>> = table.to_vec();
    if dof == 1 && correction {
        for i in 0..nrows {
            for j in 0..ncols {
                let diff = expected[i][j] - observed[i][j];
                let direction = diff.signum();
                let magnitude = 0.5_f64.min(diff.abs());
                observed[i][j] += magnitude * direction;
            }
        }
    }

    let mut chi2 = 0.0;
    for i in 0..nrows {
        for j in 0..ncols {
            if expected[i][j] > 0.0 {
                let d = observed[i][j] - expected[i][j];
                chi2 += d * d / expected[i][j];
            }
        }
    }
    let p = chi2_sf(chi2, dof as f64);
    (chi2, p, dof)
}

/// Sum an array of floats exactly as `numpy.sum` does (pairwise summation).
pub fn numpy_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n == 0 {
        return 0.0;
    }
    if n < 8 {
        let mut r = 0.0;
        for &v in a {
            r += v;
        }
        return r;
    }
    if n <= 128 {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        let stop = n - (n % 8);
        while i < stop {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        return res;
    }
    let mut n2 = n / 2;
    n2 -= n2 % 8;
    numpy_sum(&a[..n2]) + numpy_sum(&a[n2..])
}

/// One-dimensional Gaussian filter matching `scipy.ndimage.gaussian_filter1d`
/// with the default `mode="reflect"` and `truncate=4.0`.
pub fn gaussian_filter1d(data: &[f64], sigma: f64) -> Vec<f64> {
    let n = data.len();
    if n == 0 {
        return Vec::new();
    }
    let radius = (4.0 * sigma + 0.5) as isize;
    let mut weights = Vec::with_capacity((2 * radius + 1) as usize);
    let mut sum = 0.0;
    for k in -radius..=radius {
        let w = (-0.5 * (k as f64 / sigma).powi(2)).exp();
        weights.push(w);
        sum += w;
    }
    for w in weights.iter_mut() {
        *w /= sum;
    }

    let mut out = vec![0.0; n];
    for (i, o) in out.iter_mut().enumerate() {
        let mut acc = 0.0;
        for (ki, &w) in weights.iter().enumerate() {
            let idx = i as isize + ki as isize - radius;
            acc += w * data[reflect_index(idx, n as isize)];
        }
        *o = acc;
    }
    out
}

/// Reflect an index symmetrically about the ends of a length-`n` axis
/// (`scipy.ndimage` "reflect" / numpy "symmetric" extension).
fn reflect_index(mut i: isize, n: isize) -> usize {
    if n == 1 {
        return 0;
    }
    let period = 2 * (n - 1);
    i %= period;
    if i < 0 {
        i += period;
    }
    if i >= n {
        i = period - i;
    }
    i as usize
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn chi2_matches_scipy_example() {
        // From the scipy chi2_contingency docstring.
        let table = vec![vec![10.0, 10.0, 20.0], vec![20.0, 20.0, 20.0]];
        let (chi2, p, dof) = chi2_contingency(&table, false);
        assert_relative_eq!(chi2, 2.7777777777777777, epsilon = 1e-12);
        assert_relative_eq!(p, 0.24935220877729619, epsilon = 1e-12);
        assert_eq!(dof, 2);
    }

    #[test]
    fn chi2_matches_project_example() {
        // tests/test_common.py::test_calculate_chi2
        let table = vec![
            vec![338.0, 363.0, 701.0],
            vec![125.0, 156.0, 281.0],
            vec![463.0, 519.0, 982.0],
        ];
        let (chi2, p, _) = chi2_contingency(&table, true);
        assert_eq!(1.12, (chi2 * 100.0).round() / 100.0);
        assert_eq!(0.891, (p * 1000.0).round() / 1000.0);
    }

    #[test]
    fn chi2_sf_known_values() {
        assert_relative_eq!(chi2_sf(1.0, 1.0), 0.31731050786291415, epsilon = 1e-12);
        assert_relative_eq!(chi2_sf(3.841458820694124, 1.0), 0.05, epsilon = 1e-12);
        assert_relative_eq!(chi2_sf(9.487729036781154, 4.0), 0.05, epsilon = 1e-12);
    }

    #[test]
    fn norm_ppf_known_values() {
        assert_relative_eq!(norm_ppf(0.975), 1.959963984540054, epsilon = 1e-9);
        assert_relative_eq!(norm_ppf(0.5), 0.0, epsilon = 1e-12);
        assert!(norm_ppf(0.0).is_infinite() && norm_ppf(0.0) < 0.0);
    }

    #[test]
    fn norm_sf_known_values() {
        assert_relative_eq!(norm_sf(1.959963984540054), 0.025, epsilon = 1e-12);
    }

    #[test]
    fn pearson_r_two_points() {
        assert_relative_eq!(pearson_r(&[1.0, 2.0], &[2.0, 4.0]), 1.0, epsilon = 1e-12);
        assert_relative_eq!(pearson_r(&[1.0, 2.0], &[4.0, 2.0]), -1.0, epsilon = 1e-12);
    }

    #[test]
    fn pearson_r_two_points_is_exact_like_scipy() {
        // The plain formula gives -1.0000000000000002 here; scipy returns -1.0.
        let (x, y) = ([0.148631, 0.134847], [0.195478, 0.236617]);
        assert_ne!(pearson_r_raw(&x, &y), -1.0);
        assert_eq!(pearson_r(&x, &y), -1.0);
        assert!(pearson_r(&[1.0, 1.0], &[2.0, 3.0]).is_nan());
    }

    #[test]
    fn binom_logsf_known_values() {
        // P(X > 0) for Binomial(10, 0.5) = 1 - 0.5^10
        assert_relative_eq!(
            binom_logsf(0.0, 10.0, 0.5).exp(),
            1.0 - 0.5_f64.powi(10),
            epsilon = 1e-12
        );
        assert!(binom_logsf(10.0, 10.0, 0.5).is_infinite());
    }
}
