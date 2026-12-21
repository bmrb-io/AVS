//! Statistics::Distributions::chisqrprob, as AVS uses it: the upper probability of the chi-square distribution,
//! rounded to five significant digits and returned as the string Perl makes of it.

use crate::perl;

const PI: f64 = 3.1415926536;
const SIGNIFICANT: f64 = 5.0;

/// A chisqrprob() result: the string it returns, and the number Perl reads from it.
#[derive(Clone, Debug)]
pub struct Prob {
    pub text: String,
    pub value: f64,
}

fn subuprob(x: f64) -> f64 {
    let absx = x.abs();
    let mut p = 0.0;
    if absx < 1.9 {
        let polynomial = 1.0
            + absx
                * (0.049867347
                    + absx
                        * (0.0211410061
                            + absx * (0.0032776263 + absx * (0.0000380036 + absx * (0.0000488906 + absx * 0.000005383)))));
        p = perl::pow(polynomial, -16.0) / 2.0;
    } else if absx <= 100.0 {
        for i in (1..=18).rev() {
            p = i as f64 / (absx + p);
        }
        p = (-0.5 * absx * absx).exp() / (2.0 * PI).sqrt() / (absx + p);
    }
    if x < 0.0 {
        p = 1.0 - p;
    }
    p
}

fn subchisqrprob(n: u32, x: f64) -> f64 {
    let nf = n as f64;
    if x <= 0.0 {
        1.0
    } else if n > 100 {
        subuprob((perl::pow(x / nf, 1.0 / 3.0) - (1.0 - 2.0 / 9.0 / nf)) / (2.0 / 9.0 / nf).sqrt())
    } else if x > 400.0 {
        0.0
    } else {
        let (mut p, mut a, i1);
        if n % 2 != 0 {
            p = 2.0 * subuprob(x.sqrt());
            a = (2.0 / PI).sqrt() * (-x / 2.0).exp() / x.sqrt();
            i1 = 1;
        } else {
            a = (-x / 2.0).exp();
            p = a;
            i1 = 2;
        }
        let mut i = i1;
        while i + 2 <= n {
            a *= x / i as f64;
            p += a;
            i += 2;
        }
        p
    }
}

fn precision_string(x: f64) -> String {
    if x != 0.0 {
        let log10 = x.abs().ln() / 10f64.ln();
        let precision = (log10 - SIGNIFICANT).trunc().abs();
        perl::fmt_f(x, 0, precision as usize)
    } else {
        "0".to_string()
    }
}

/// chisqrprob(n, x), for n degrees of freedom (at least 1).
pub fn chisqrprob(n: u32, x: f64) -> Prob {
    let text = precision_string(subchisqrprob(n, x));
    let value = perl::num(&text);
    Prob { text, value }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values() {
        // From Statistics::Distributions
        assert_eq!(chisqrprob(3, 6.25).text, "0.10006");
        assert_eq!(chisqrprob(1, 0.0).text, "1.00000");
        assert_eq!(chisqrprob(1, 500.0).text, "0");
    }

    /// chisqrprob() as Statistics::Distributions gives it, for 1 to 14 degrees of freedom and a range of values
    /// (tests/chisq_perl.txt: n, x and the result)
    #[test]
    fn matches_perl() {
        let expected = include_str!("../tests/chisq_perl.txt");
        let mut checked = 0;
        for line in expected.lines() {
            let fields: Vec<&str> = line.split(' ').collect();
            let n: u32 = fields[0].parse().unwrap();
            let x: f64 = fields[1].parse().unwrap();
            assert_eq!(chisqrprob(n, x).text, fields[2], "chisqrprob({}, {})", n, x);
            checked += 1;
        }
        assert!(checked > 1000);
    }
}
