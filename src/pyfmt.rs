//! Formatting helpers that reproduce Python's string conversions, which the
//! reference implementation uses for its CSV and console output.

/// Reproduce Python's `repr(float)` (shortest round-tripping representation).
pub fn py_float_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() {
            "-0.0".to_string()
        } else {
            "0.0".to_string()
        };
    }

    let neg = x < 0.0;
    let ax = x.abs();
    // Rust's LowerExp produces the shortest round-tripping mantissa/exponent.
    let s = format!("{ax:e}");
    let (mant, exp) = s.split_once('e').expect("exponent in {:e} output");
    let exp: i32 = exp.parse().expect("valid exponent");
    let digits: String = mant.chars().filter(|c| *c != '.').collect();
    let digits = digits.trim_end_matches('0');
    let digits = if digits.is_empty() { "0" } else { digits };
    let decpt = exp + 1;

    let mut out = String::new();
    if neg {
        out.push('-');
    }

    if decpt > -4 && decpt <= 16 {
        if decpt <= 0 {
            out.push_str("0.");
            for _ in 0..(-decpt) {
                out.push('0');
            }
            out.push_str(digits);
        } else if decpt as usize >= digits.len() {
            out.push_str(digits);
            for _ in 0..(decpt as usize - digits.len()) {
                out.push('0');
            }
            out.push_str(".0");
        } else {
            out.push_str(&digits[..decpt as usize]);
            out.push('.');
            out.push_str(&digits[decpt as usize..]);
        }
    } else {
        out.push_str(&digits[..1]);
        if digits.len() > 1 {
            out.push('.');
            out.push_str(&digits[1..]);
        }
        let e = decpt - 1;
        out.push('e');
        out.push(if e < 0 { '-' } else { '+' });
        let ae = e.abs();
        if ae < 10 {
            out.push('0');
        }
        out.push_str(&ae.to_string());
    }
    out
}

/// Reproduce Python's `f"{x:.{prec}E}"` formatting.
pub fn py_fmt_sci(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return "NAN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "INF" } else { "-INF" }.to_string();
    }
    let s = format!("{x:.prec$e}");
    let (mant, exp) = s.split_once('e').expect("exponent in formatted output");
    let exp: i32 = exp.parse().expect("valid exponent");
    let sign = if exp < 0 { '-' } else { '+' };
    let ae = exp.abs();
    format!("{mant}E{sign}{ae:02}")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn float_repr_matches_python() {
        assert_eq!(py_float_repr(2e-5), "2e-05");
        assert_eq!(py_float_repr(0.0001), "0.0001");
        assert_eq!(py_float_repr(1e-5), "1e-05");
        assert_eq!(py_float_repr(65.0), "65.0");
        assert_eq!(py_float_repr(0.0), "0.0");
        assert_eq!(py_float_repr(100.0), "100.0");
        assert_eq!(py_float_repr(1e16), "1e+16");
        assert_eq!(py_float_repr(1e15), "1000000000000000.0");
        assert_eq!(
            py_float_repr(1.7349144672495443e-06),
            "1.7349144672495443e-06"
        );
        assert_eq!(py_float_repr(0.06513627245570731), "0.06513627245570731");
    }

    #[test]
    fn sci_matches_python() {
        assert_eq!(py_fmt_sci(2e-5, 2), "2.00E-05");
        assert_eq!(py_fmt_sci(23.6, 2), "2.36E+01");
        assert_eq!(py_fmt_sci(0.0, 2), "0.00E+00");
        assert_eq!(py_fmt_sci(-1.5e3, 2), "-1.50E+03");
    }
}
