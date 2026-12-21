//! Numbers as Perl reads and prints them.

/// Perl's whitespace for numbers: what isSPACE matches.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | b'\x0b' | b'\x0c')
}

/// The numeric value Perl gives a string: leading whitespace is skipped, and then the longest decimal number at the
/// start (or an Inf or NaN) is its value; a string that doesn't start with a number is 0.
pub fn num(s: &str) -> f64 {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() && is_space(bytes[i]) {
        i += 1;
    }
    let start = i;
    if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
        i += 1;
    }
    let rest = &s[i..];
    let lower = rest.to_ascii_lowercase();
    let negative = start < i && bytes[start] == b'-';
    if lower.starts_with("inf") {
        return if negative { f64::NEG_INFINITY } else { f64::INFINITY };
    }
    if lower.starts_with("nan") {
        return f64::NAN;
    }
    let digits_start = i;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - digits_start;
    if i < bytes.len() && bytes[i] == b'.' {
        let fraction_start = i + 1;
        let mut j = fraction_start;
        while j < bytes.len() && bytes[j].is_ascii_digit() {
            j += 1;
        }
        digits += j - fraction_start;
        if digits > 0 {
            i = j;
        }
    }
    if digits == 0 {
        return 0.0;
    }
    if i < bytes.len() && (bytes[i] == b'e' || bytes[i] == b'E') {
        let mut j = i + 1;
        if j < bytes.len() && (bytes[j] == b'+' || bytes[j] == b'-') {
            j += 1;
        }
        let exponent_start = j;
        while j < bytes.len() && bytes[j].is_ascii_digit() {
            j += 1;
        }
        if j > exponent_start {
            i = j;
        }
    }
    s[start..i].parse::<f64>().unwrap_or(0.0)
}

/// Strips the trailing zeros of a number's fraction, and its decimal point if nothing is left after it.
fn strip_fraction(text: &str) -> &str {
    if !text.contains('.') {
        return text;
    }
    text.trim_end_matches('0').trim_end_matches('.')
}

/// C's %.{precision}g.
pub fn fmt_g(x: f64, precision: usize) -> String {
    if x.is_nan() {
        return "NaN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "Inf".to_string() } else { "-Inf".to_string() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".to_string() } else { "0".to_string() };
    }
    let precision = precision.max(1);
    let scientific = format!("{:.*e}", precision - 1, x);
    let (mantissa, exponent) = scientific.split_once('e').expect("Rust's {:e} has an exponent");
    let exponent: i32 = exponent.parse().expect("Rust's {:e} exponent is a number");
    if exponent < -4 || exponent >= precision as i32 {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", strip_fraction(mantissa), sign, exponent.abs())
    } else {
        let decimals = (precision as i32 - 1 - exponent) as usize;
        strip_fraction(&format!("{:.*}", decimals, x)).to_string()
    }
}

/// How Perl prints a number: %.15g.
pub fn fmt(x: f64) -> String {
    fmt_g(x, 15)
}

/// C's %{width}.{precision}f.
pub fn fmt_f(x: f64, width: usize, precision: usize) -> String {
    format!("{:>width$}", format!("{:.*}", precision, x), width = width)
}

/// C's %{width}.{precision}e.
pub fn fmt_e(x: f64, width: usize, precision: usize) -> String {
    let text = if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x > 0.0 { "inf".to_string() } else { "-inf".to_string() }
    } else {
        let scientific = format!("{:.*e}", precision, x);
        let (mantissa, exponent) = scientific.split_once('e').expect("Rust's {:e} has an exponent");
        let exponent: i32 = exponent.parse().expect("Rust's {:e} exponent is a number");
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{}{:02}", mantissa, sign, exponent.abs())
    };
    format!("{:>width$}", text, width = width)
}

/// Perl's ** (pow()), kept from being turned into a multiplication, which needn't give the same last bit.
pub fn pow(x: f64, y: f64) -> f64 {
    x.powf(std::hint::black_box(y))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!(num("4.40"), 4.4);
        assert_eq!(num(".73"), 0.73);
        assert_eq!(num("  -1.5e2xyz"), -150.0);
        assert_eq!(num("5."), 5.0);
        assert_eq!(num("1e"), 1.0);
        assert_eq!(num("abc"), 0.0);
        assert_eq!(num(""), 0.0);
        assert_eq!(num("."), 0.0);
        assert_eq!(num("2'"), 2.0);
    }

    #[test]
    fn printing() {
        assert_eq!(fmt(8.2), "8.2");
        assert_eq!(fmt(0.36f64.sqrt()), "0.6");
        assert_eq!(fmt(1.0 / 3.0), "0.333333333333333");
        assert_eq!(fmt(1.0), "1");
        assert_eq!(fmt(1e-5), "1e-05");
        assert_eq!(fmt(123456789012345678.0), "1.23456789012346e+17");
        assert_eq!(fmt(0.0001), "0.0001");
        assert_eq!(fmt_e(0.0012346, 6, 4), "1.2346e-03");
        assert_eq!(fmt_e(0.0, 6, 4), "0.0000e+00");
        assert_eq!(fmt_f(4.5, 5, 2), " 4.50");
    }
}
