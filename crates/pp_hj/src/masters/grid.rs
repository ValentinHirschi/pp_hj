//! The boundary grid of the `linlo_pp_hj` plugin: a pure-Rust reader of its record files.
//!
//! # Layout
//!
//! The grid (UCLouvain dataverse, files 11624-11629) holds one Wolfram Language text file
//! per point and system, `GridPrecomputed/<basis>/DataPoints/<sha256>.m`, plus the filling
//! skeleton (`BorderLine/*.m`, `<k>_<mass>.m`, `BorderLineTP_<mass>.m`,
//! `CornerPointTP_<mass>.m`) that duplicates 92 of the points per system at 500 digits and
//! carries the solver's error estimates. A record is
//!
//! ```text
//! (* Created with the Wolfram Language : www.wolfram.com *)
//! {<|pp4 -> 12/23, s -> 6112317132/359375, t -> -4474952052/1796875|>,
//!  {{c_(1,0), ..., c_(1,5)}, ..., {c_(n,0), ..., c_(n,5)}}
//!  (, {{e_(1,0), ..., e_(1,5)}, ...})?}
//! ```
//!
//! with the point as exact rationals (the skeleton writes some as integer arithmetic, e.g.
//! `(108*(1849 + 100659240*1))/359375`), the coefficients `c_(i,k)` of `eps^k` of master
//! `i` (one row per master, the orders `eps^0..eps^5` across), and in skeleton files the
//! solver's absolute error estimate of every coefficient. Numbers are exact integers or
//! decimals with a precision mark (``1.5`100.``), sometimes an accuracy mark
//! (``0``50.4``), a power of ten (`*^-28`) and `*I` for imaginary parts; a backslash at the
//! end of a line continues a number on the next line.
//!
//! The precision marks are Mathematica's bookkeeping and say nothing about the accuracy:
//! the values carry about 100 digits but are good to about 25-30 (see
//! [`crate::masters::banks`] for how accuracy is assigned).

use std::collections::BTreeMap;

use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use crate::cache::grid::{Decimal, GridReal, GridValue, Mark};
use crate::{Error, Result};

/// One parsed grid record.
#[derive(Clone, Debug)]
pub struct GridRecord {
    /// The point, `name -> value` (`pp4, s, t` for the one-mass systems).
    pub point: BTreeMap<String, Rational>,
    /// `values[i][k]`: the coefficient of `eps^k` of master `i + 1`.
    pub values: Vec<Vec<GridValue>>,
    /// The solver's absolute error estimates, `errors[i][k]`, where the file has them.
    pub errors: Option<Vec<Vec<GridReal>>>,
}

impl GridRecord {
    /// The point `(pp4, s, t)` of a one-mass record.
    pub fn one_mass_point(&self) -> Result<[Rational; 3]> {
        let get = |name: &str| {
            self.point
                .get(name)
                .cloned()
                .ok_or_else(|| Error::InvalidInput(format!("grid record without {name}")))
        };
        if self.point.len() != 3 {
            return Err(Error::InvalidInput(format!(
                "grid record has coordinates {:?}, not pp4, s, t",
                self.point.keys().collect::<Vec<_>>()
            )));
        }
        Ok([get("pp4")?, get("s")?, get("t")?])
    }
}

/// Remove Wolfram Language line continuations (a backslash followed by a line break).
fn join_continuations(text: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    let mut i = 0;
    while i < text.len() {
        if text[i] == b'\\' {
            if text.get(i + 1) == Some(&b'\n') {
                i += 2;
                continue;
            }
            if text.get(i + 1) == Some(&b'\r') && text.get(i + 2) == Some(&b'\n') {
                i += 3;
                continue;
            }
        }
        out.push(text[i]);
        i += 1;
    }
    out
}

struct Reader<'a> {
    text: &'a [u8],
    position: usize,
}

impl<'a> Reader<'a> {
    fn error(&self, what: &str) -> Error {
        let start = self.position.min(self.text.len());
        let end = (start + 40).min(self.text.len());
        Error::InvalidInput(format!(
            "grid record: {what} at byte {start}, near '{}'",
            String::from_utf8_lossy(&self.text[start..end]).replace('\n', " ")
        ))
    }

    fn skip_space(&mut self) {
        loop {
            while self.position < self.text.len() && self.text[self.position].is_ascii_whitespace() {
                self.position += 1;
            }
            if self.text[self.position..].starts_with(b"(*") {
                match self.text[self.position..].windows(2).position(|w| w == b"*)") {
                    Some(end) => self.position += end + 2,
                    None => {
                        self.position = self.text.len();
                        return;
                    }
                }
            } else {
                return;
            }
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_space();
        self.text.get(self.position).copied()
    }

    fn expect(&mut self, token: &[u8]) -> Result<()> {
        self.skip_space();
        if self.text[self.position..].starts_with(token) {
            self.position += token.len();
            Ok(())
        } else {
            Err(self.error(&format!("expected '{}'", String::from_utf8_lossy(token))))
        }
    }

    fn accept(&mut self, token: &[u8]) -> bool {
        self.skip_space();
        if self.text[self.position..].starts_with(token) {
            self.position += token.len();
            true
        } else {
            false
        }
    }

    fn digits(&mut self) -> &'a [u8] {
        let start = self.position;
        while self.position < self.text.len() && self.text[self.position].is_ascii_digit() {
            self.position += 1;
        }
        &self.text[start..self.position]
    }

    fn identifier(&mut self) -> Result<String> {
        self.skip_space();
        let start = self.position;
        while self.position < self.text.len() && self.text[self.position].is_ascii_alphanumeric() {
            self.position += 1;
        }
        if start == self.position {
            return Err(self.error("expected a coordinate name"));
        }
        Ok(String::from_utf8_lossy(&self.text[start..self.position]).into_owned())
    }

    /// An exact rational expression of the header: integers, `+ - * /`, parentheses.
    fn exact_sum(&mut self) -> Result<Rational> {
        let mut value = self.exact_product()?;
        loop {
            if self.accept(b"+") {
                value = &value + &self.exact_product()?;
            } else if self.peek() == Some(b'-') && !self.text[self.position..].starts_with(b"->") {
                self.position += 1;
                value = &value - &self.exact_product()?;
            } else {
                return Ok(value);
            }
        }
    }

    fn exact_product(&mut self) -> Result<Rational> {
        let mut value = self.exact_factor()?;
        loop {
            if self.accept(b"*") {
                value = &value * &self.exact_factor()?;
            } else if self.accept(b"/") {
                let divisor = self.exact_factor()?;
                if divisor.is_zero() {
                    return Err(self.error("division by zero"));
                }
                value = &value / &divisor;
            } else {
                return Ok(value);
            }
        }
    }

    fn exact_factor(&mut self) -> Result<Rational> {
        match self.peek() {
            Some(b'-') => {
                self.position += 1;
                Ok(-self.exact_factor()?)
            }
            Some(b'(') => {
                self.position += 1;
                let value = self.exact_sum()?;
                self.expect(b")")?;
                Ok(value)
            }
            Some(c) if c.is_ascii_digit() => {
                let digits = self.digits();
                if self.text.get(self.position) == Some(&b'.') || self.text.get(self.position) == Some(&b'`') {
                    return Err(self.error("inexact number in a coordinate"));
                }
                let text = std::str::from_utf8(digits).expect("ASCII digits");
                Ok(Rational::from(text.parse::<Integer>().map_err(|_| self.error("integer"))?))
            }
            _ => Err(self.error("expected an exact number")),
        }
    }

    /// A real literal: `(value, inexact)`; the sign has been consumed by the caller.
    fn real(&mut self) -> Result<GridReal> {
        self.skip_space();
        let integer = self.digits();
        let mut fraction: &[u8] = b"";
        let mut inexact = false;
        if self.text.get(self.position) == Some(&b'.') {
            self.position += 1;
            inexact = true;
            fraction = self.digits();
        }
        if integer.is_empty() && fraction.is_empty() {
            return Err(self.error("expected a number"));
        }
        let mut mark = None;
        if self.text.get(self.position) == Some(&b'`') {
            inexact = true;
            self.position += 1;
            let accuracy = self.text.get(self.position) == Some(&b'`');
            if accuracy {
                self.position += 1;
            }
            let start = self.position;
            if accuracy && matches!(self.text.get(self.position), Some(b'+' | b'-')) {
                self.position += 1;
            }
            while self.position < self.text.len()
                && (self.text[self.position].is_ascii_digit() || self.text[self.position] == b'.')
            {
                self.position += 1;
            }
            let number = std::str::from_utf8(&self.text[start..self.position]).expect("ASCII");
            mark = Some(if number.is_empty() {
                if accuracy {
                    return Err(self.error("accuracy mark without a number"));
                }
                Mark::Machine
            } else {
                let value: f64 = number.parse().map_err(|_| self.error("significance mark"))?;
                if accuracy { Mark::Accuracy(value) } else { Mark::Precision(value) }
            });
        }
        let mut exponent = 0i64;
        if self.text[self.position..].starts_with(b"*^") {
            inexact = true;
            self.position += 2;
            let negative = match self.text.get(self.position) {
                Some(b'-') => {
                    self.position += 1;
                    true
                }
                Some(b'+') => {
                    self.position += 1;
                    false
                }
                _ => false,
            };
            let digits = self.digits();
            let text = std::str::from_utf8(digits).expect("ASCII");
            exponent = text.parse().map_err(|_| self.error("power of ten"))?;
            if negative {
                exponent = -exponent;
            }
        }
        let mut all = Vec::with_capacity(integer.len() + fraction.len());
        all.extend_from_slice(integer);
        all.extend_from_slice(fraction);
        let mantissa: Integer = std::str::from_utf8(&all)
            .expect("ASCII")
            .parse()
            .map_err(|_| self.error("mantissa"))?;
        if inexact {
            Ok(GridReal::Inexact(Decimal {
                mantissa,
                exponent: exponent - fraction.len() as i64,
                mark,
            }))
        } else {
            Ok(GridReal::Exact(Rational::from(mantissa)))
        }
    }

    /// `* I`, possibly with white space (a line break) around the `*`.
    fn times_imaginary_unit(&mut self) -> bool {
        let saved = self.position;
        if self.peek() == Some(b'*') {
            self.position += 1;
            if self.peek() == Some(b'I')
                && !self
                    .text
                    .get(self.position + 1)
                    .is_some_and(|c| c.is_ascii_alphanumeric())
            {
                self.position += 1;
                return true;
            }
        }
        self.position = saved;
        false
    }

    /// One complex entry: a sum of signed real terms, each optionally times `I`.
    fn complex(&mut self) -> Result<GridValue> {
        let mut re: Option<GridReal> = None;
        let mut im: Option<GridReal> = None;
        let mut first = true;
        loop {
            let negative = match self.peek() {
                Some(b'-') => {
                    self.position += 1;
                    true
                }
                Some(b'+') if !first => {
                    self.position += 1;
                    false
                }
                _ if first => false,
                _ => break,
            };
            first = false;
            let mut value = self.real()?;
            if negative {
                value = negate(value);
            }
            let imaginary = self.times_imaginary_unit();
            let slot = if imaginary { &mut im } else { &mut re };
            if slot.is_some() {
                return Err(self.error("a part is given twice"));
            }
            *slot = Some(value);
            match self.peek() {
                Some(b'+' | b'-') => continue,
                _ => break,
            }
        }
        Ok(GridValue {
            re: re.unwrap_or(GridReal::Exact(Rational::zero())),
            im: im.unwrap_or(GridReal::Exact(Rational::zero())),
        })
    }

    fn matrix<T>(&mut self, mut entry: impl FnMut(&mut Self) -> Result<T>) -> Result<Vec<Vec<T>>> {
        self.expect(b"{")?;
        let mut rows = Vec::new();
        loop {
            self.expect(b"{")?;
            let mut row = Vec::new();
            loop {
                row.push(entry(self)?);
                if self.accept(b",") {
                    continue;
                }
                self.expect(b"}")?;
                break;
            }
            rows.push(row);
            if self.accept(b",") {
                continue;
            }
            self.expect(b"}")?;
            return Ok(rows);
        }
    }
}

fn negate(value: GridReal) -> GridReal {
    match value {
        GridReal::Exact(v) => GridReal::Exact(-v),
        GridReal::Inexact(mut d) => {
            d.mantissa = -d.mantissa;
            GridReal::Inexact(d)
        }
    }
}

/// Parse only the point of a record (fast: stops after the header).
pub fn parse_point(text: &[u8]) -> Result<BTreeMap<String, Rational>> {
    let head_end = text
        .windows(2)
        .position(|w| w == b"|>")
        .ok_or_else(|| Error::InvalidInput("grid record without a point".into()))?;
    let joined = join_continuations(&text[..head_end + 2]);
    let mut reader = Reader {
        text: &joined,
        position: 0,
    };
    reader.expect(b"{")?;
    point(&mut reader)
}

fn point(reader: &mut Reader<'_>) -> Result<BTreeMap<String, Rational>> {
    reader.expect(b"<|")?;
    let mut out = BTreeMap::new();
    loop {
        let name = reader.identifier()?;
        reader.expect(b"->")?;
        let value = reader.exact_sum()?;
        if out.insert(name.clone(), value).is_some() {
            return Err(reader.error(&format!("coordinate {name} twice")));
        }
        if reader.accept(b",") {
            continue;
        }
        reader.expect(b"|>")?;
        return Ok(out);
    }
}

/// Parse a complete record.
pub fn parse_record(text: &[u8]) -> Result<GridRecord> {
    let joined = join_continuations(text);
    let mut reader = Reader {
        text: &joined,
        position: 0,
    };
    reader.expect(b"{")?;
    let point = point(&mut reader)?;
    reader.expect(b",")?;
    let values = reader.matrix(Reader::complex)?;
    let errors = if reader.accept(b",") {
        Some(reader.matrix(|r| {
            let value = r.complex()?;
            if value.im.to_rational() != Rational::zero() {
                return Err(r.error("complex error estimate"));
            }
            Ok(value.re)
        })?)
    } else {
        None
    };
    reader.expect(b"}")?;
    if reader.peek().is_some() {
        return Err(reader.error("text after the record"));
    }
    let width = values.first().map_or(0, Vec::len);
    if values.is_empty() || values.iter().any(|row| row.len() != width) {
        return Err(Error::InvalidInput("grid record: ragged coefficient matrix".into()));
    }
    if let Some(errors) = &errors
        && (errors.len() != values.len() || errors.iter().any(|row| row.len() != width))
    {
        return Err(Error::InvalidInput(
            "grid record: error matrix and coefficient matrix differ in shape".into(),
        ));
    }
    Ok(GridRecord {
        point,
        values,
        errors,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "(* Created with the Wolfram Language : www.wolfram.com *)\n\
{<|pp4 -> 12/23, s -> (108*(1849 + 100659240*1))/359375, \n  t -> -4474952052/1796875|>, \n\
 {{1.`100., 0, 0.82246703342411321823620758332301259460947495060339921886777\\\n\
91146850037352016004369168144503098793526520021594811686`100.}, \n\
  {0, -9.7413324829088989375903500298934917869683154137984555628120882262616\\\n\
92099295476768739755948970874916702814978591918`100.1290290634532 + \n\
    3.14159265358979323846264338327949329149667165166714482129060425730607257\\\n\
80126184025306421236860908656855084567033615`99.63756056957733*I, \n\
   -1.5`100.*^-28*\n     I}}, {{0., 6.049514099243237*^-28, 1.2*^-27}, {0., 7.7*^-30, 0``50.4}}}";

    #[test]
    fn parses_points_values_and_errors() {
        let record = parse_record(SAMPLE.as_bytes()).unwrap();
        let [pp4, s, t] = record.one_mass_point().unwrap();
        assert_eq!(pp4, Rational::from((12, 23)));
        assert_eq!(s, Rational::from((108 * (1849i64 + 100659240), 359375)));
        assert_eq!(t, Rational::from((-4474952052i64, 1796875)));
        assert_eq!(record.values.len(), 2);
        assert_eq!(record.values[0].len(), 3);
        assert_eq!(record.values[0][0].re.to_rational(), Rational::from(1));
        assert!(!record.values[0][0].re.is_exact());
        assert!(record.values[0][1].re.is_exact());
        let v = &record.values[0][2].re;
        let GridReal::Inexact(d) = v else { panic!() };
        assert_eq!(d.mark, Some(Mark::Precision(100.0)));
        assert_eq!(d.exponent, -114);
        assert!(d.mantissa.to_string().starts_with("82246703342411321823620758332301259460947495060339921886777911468"));
        let c = &record.values[1][1];
        assert!(c.re.to_rational() < Rational::from(-9) && c.re.to_rational() > Rational::from(-10));
        assert!(c.im.to_rational() > Rational::from(3) && c.im.to_rational() < Rational::from(4));
        let p = &record.values[1][2];
        assert_eq!(p.re.to_rational(), Rational::zero());
        assert_eq!(p.im.to_rational(), Rational::from((-15, 10)) * Rational::from((1, 1)) / Rational::from(Integer::from(10u64).pow(28)));
        let errors = record.errors.unwrap();
        assert_eq!(errors[0][1].to_rational(), Rational::from(6049514099243237i64) / Rational::from(Integer::from(10u64).pow(43)));
        let GridReal::Inexact(zero) = &errors[1][2] else { panic!() };
        assert_eq!(zero.mark, Some(Mark::Accuracy(50.4)));
        assert_eq!(parse_point(SAMPLE.as_bytes()).unwrap(), record.point);
    }

    #[test]
    fn rejects_malformed_records() {
        assert!(parse_record(b"{<|pp4 -> 1.5|>, {{1}}}").is_err());
        assert!(parse_record(b"{<|pp4 -> 1|>, {{1, 2}, {3}}}").is_err());
        assert!(parse_record(b"{<|pp4 -> 1|>, {{1}}, {{1, 2}}}").is_err());
        assert!(parse_record(b"{<|pp4 -> 1|>, {{1 + 2*I + 3*I}}}").is_err());
        assert!(parse_record(b"{<|pp4 -> 1|>, {{1}}} junk").is_err());
        assert!(parse_record(b"{<|pp4 -> 1/0|>, {{1}}}").is_err());
    }
}
