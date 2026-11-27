//! The boundary grid of the old Mathematica implementation (`higgsew`): a pure-Rust
//! parser for its text files and the conversion of a grid into bank records.
//!
//! # File formats
//!
//! A `BClist_<family>_p<hash>.txt` file is a Mathematica expression written by `Put`:
//!
//! ```text
//! {{vv[1] -> s, vv[2] -> t, vv[3] -> b, vv[4] -> u}, {row_0, ..., row_4}, delta}
//! ```
//!
//! with exact rational coordinates (`u = b - s - t`), five rows (the coefficients of
//! `epsilon^0..epsilon^4`) of 48 or 61 complex numbers in master order, and the error
//! estimate `delta` of the old solver. Numbers are written as a decimal mantissa followed
//! by a backquote and a precision mark (``1.5`240.3``) or two backquotes and an accuracy
//! mark (``0``238.9``), an optional power of ten introduced by `*^`, and `*I` for the
//! imaginary unit; a backslash at the end of a line continues a token on the next line.
//! The marks describe Mathematica's own bookkeeping of significance and are parsed but
//! not used: the trusted accuracy of a record is its `delta`.
//!
//! An `Exists_BClist_<family>_p{W,Z,}list.txt` file lists the grid points of one boson,
//! one `{s, t, b}` per line. A few lines lack their line break and hold two points; the
//! parser reads points, not lines, and reports how many lines were glued.
//!
//! The file names carry `Hash[{s, t, b}]` of the Mathematica version that wrote them,
//! which cannot be recomputed. The converter therefore keys every file on the point
//! stored inside it and can cross-check an inventory `{s, t, b} -> "hash"` list.
//!
//! # Conversion
//!
//! [`legacy_record`] turns one parsed file into a
//! [`BoundaryRecord`](crate::ew::BoundaryRecord):
//!
//! * values are rounded to the binary grid `2^-q` with
//!   `q = guard_bits - floor(log2(delta))`, i.e. [`LegacyOptions::guard_bits`] (default
//!   24) binary digits below the certified error. The mantissas of the grid carry 240 or
//!   more decimal digits, but nothing beyond `delta` (about `1e-27`) is certified;
//!   keeping seven decimal digits beyond it loses nothing and stores a coefficient in
//!   about 15 bytes instead of 125;
//! * the error of an inexact coefficient is `delta + 2^-q` rounded upward, which covers
//!   the rounding of both parts; a coefficient written as an exact number that is
//!   representable in binary has error zero;
//! * `verified_digits` is the largest `d` with `error <= 10^-d`, capped at
//!   [`LegacyOptions::digits_cap`] (default 24);
//! * root sheets follow the physical rule of the old solver ([`physical_root_sheets`]).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use rayon::prelude::*;
use symbolica::domains::backend::float::RoundingDirection;
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::{EPSILON_ORDERS, InsertOutcome, PointBank, sign};
use crate::ew::{BoundaryRecord, Family};
use crate::{Error, Result};

/// `mH^2 / mW^2` of the legacy grid, as `(numerator, denominator)`.
pub const LEGACY_B_W: (i64, i64) = (13074, 5399);
/// `mH^2 / mZ^2` of the legacy grid, as `(numerator, denominator)`.
pub const LEGACY_B_Z: (i64, i64) = (14631, 7775);

/// `mH^2 / mW^2 = 13074/5399` of the legacy grid.
pub fn legacy_b_w() -> Rational {
    Rational::from(LEGACY_B_W)
}

/// `mH^2 / mZ^2 = 14631/7775` of the legacy grid.
pub fn legacy_b_z() -> Rational {
    Rational::from(LEGACY_B_Z)
}

/// The name of the vector boson whose legacy mass ratio equals `b`, if any.
pub fn boson_of(b: &Rational) -> Option<&'static str> {
    if *b == legacy_b_w() {
        Some("W")
    } else if *b == legacy_b_z() {
        Some("Z")
    } else {
        None
    }
}

/// Name of a family in the old implementation: `Planar_EW1` or `NP_EW1`.
pub fn legacy_family_name(family: Family) -> &'static str {
    match family {
        Family::Planar => "Planar_EW1",
        Family::Nonplanar => "NP_EW1",
    }
}

/// The significance mark that follows the backquote of a Mathematica number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mark {
    /// One backquote and a number: decimal digits of precision.
    Precision(f64),
    /// Two backquotes and a number: decimal digits of accuracy.
    Accuracy(f64),
    /// A backquote without a number: machine precision.
    Machine,
}

/// An inexact decimal literal with the exact value `mantissa * 10^exponent`.
#[derive(Clone, Debug, PartialEq)]
pub struct Decimal {
    /// Signed integer formed by all digits of the literal.
    pub mantissa: Integer,
    /// Power of ten multiplying the mantissa.
    pub exponent: i64,
    /// The significance mark, if the literal has one.
    pub mark: Option<Mark>,
}

fn power_of_ten(exponent: u64) -> Integer {
    static TABLE: OnceLock<Vec<Integer>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        let ten = Integer::from(10u64);
        let mut table = vec![Integer::one()];
        for index in 1..=512usize {
            let next = &table[index - 1] * &ten;
            table.push(next);
        }
        table
    });
    match table.get(exponent as usize) {
        Some(value) => value.clone(),
        None => Integer::from(10u64).pow(exponent),
    }
}

/// `round(numerator / denominator)` for a positive denominator, ties away from zero.
pub(super) fn round_quotient(numerator: &Integer, denominator: &Integer) -> Integer {
    let negative = numerator.is_negative();
    let magnitude = numerator.abs();
    let (mut quotient, remainder) = magnitude.quot_rem(denominator);
    if &(&remainder + &remainder) >= denominator {
        quotient += Integer::one();
    }
    if negative { -quotient } else { quotient }
}

impl Decimal {
    /// Whether the value is zero.
    pub fn is_zero(&self) -> bool {
        self.mantissa.is_zero()
    }

    fn fraction(&self) -> (Integer, Integer) {
        if self.exponent >= 0 {
            (
                &self.mantissa * &power_of_ten(self.exponent as u64),
                Integer::one(),
            )
        } else {
            (
                self.mantissa.clone(),
                power_of_ten(self.exponent.unsigned_abs()),
            )
        }
    }

    /// The exact value.
    pub fn to_rational(&self) -> Rational {
        let (numerator, denominator) = self.fraction();
        Rational::new(numerator, denominator)
    }

    /// The value rounded to the nearest floating-point number of `bits` binary digits.
    pub fn to_float(&self, bits: u32) -> Float {
        Float::from_rational_round(&self.to_rational(), bits, RoundingDirection::Nearest)
    }

    /// The integer `n` nearest to `value * 2^grid_bits` (ties away from zero), so that
    /// `n * 2^-grid_bits` is the value rounded to that binary grid.
    pub fn round_to_grid(&self, grid_bits: i64) -> Integer {
        let (mut numerator, mut denominator) = self.fraction();
        if grid_bits >= 0 {
            numerator = numerator << grid_bits as u64;
        } else {
            denominator = denominator << grid_bits.unsigned_abs();
        }
        round_quotient(&numerator, &denominator)
    }
}

/// A real number of a legacy file: an exact integer or rational, or an inexact decimal.
#[derive(Clone, Debug, PartialEq)]
pub enum LegacyReal {
    /// Written without decimal point, mark or exponent.
    Exact(Rational),
    /// Written with a decimal point, a significance mark or a power of ten.
    Inexact(Decimal),
}

impl LegacyReal {
    /// Whether the number was written as an exact integer or rational.
    pub fn is_exact(&self) -> bool {
        matches!(self, LegacyReal::Exact(_))
    }

    /// The exact value of the literal.
    pub fn to_rational(&self) -> Rational {
        match self {
            LegacyReal::Exact(value) => value.clone(),
            LegacyReal::Inexact(decimal) => decimal.to_rational(),
        }
    }

    /// The value rounded to the nearest floating-point number of `bits` binary digits.
    pub fn to_float(&self, bits: u32) -> Float {
        Float::from_rational_round(&self.to_rational(), bits, RoundingDirection::Nearest)
    }

    /// `(n, exact)` with `n` the integer nearest to `value * 2^grid_bits`; `exact` tells
    /// whether the literal is an exact number that lies on the grid.
    fn on_grid(&self, grid_bits: i64) -> (Integer, bool) {
        match self {
            LegacyReal::Inexact(decimal) => (decimal.round_to_grid(grid_bits), false),
            LegacyReal::Exact(value) => {
                let mut numerator = value.numerator();
                let mut denominator = value.denominator();
                if grid_bits >= 0 {
                    numerator = numerator << grid_bits as u64;
                } else {
                    denominator = denominator << grid_bits.unsigned_abs();
                }
                let rounded = round_quotient(&numerator, &denominator);
                let exact = &rounded * &denominator == numerator;
                (rounded, exact)
            }
        }
    }
}

/// A complex coefficient of a legacy file.
#[derive(Clone, Debug, PartialEq)]
pub struct LegacyValue {
    /// Real part.
    pub re: LegacyReal,
    /// Imaginary part.
    pub im: LegacyReal,
}

/// The content of one `BClist` file.
#[derive(Clone, Debug)]
pub struct LegacyBoundary {
    /// `(s, t, b)` in units of `mV^2`.
    pub point: [Rational; 3],
    /// The stored `vv[4]`, which the parser checks to equal `b - s - t`.
    pub u: Rational,
    /// `rows[n][i]`: coefficient of `epsilon^n` of master `i + 1`.
    pub rows: Vec<Vec<LegacyValue>>,
    /// Error estimate of the old solver for this point.
    pub delta: LegacyReal,
}

#[derive(Clone, Debug, PartialEq)]
enum Token<'a> {
    Open,
    Close,
    Comma,
    Arrow,
    Plus,
    Minus,
    Star,
    Slash,
    LeftBracket,
    RightBracket,
    ImaginaryUnit,
    Identifier(&'a str),
    Number {
        integer: &'a str,
        fraction: &'a str,
        inexact: bool,
        mark: Option<Mark>,
        exponent: i64,
    },
    Other(char),
    End,
}

struct Lexer<'a> {
    text: &'a str,
    position: usize,
    /// Start of the token returned last, for error messages.
    token_start: usize,
}

impl<'a> Lexer<'a> {
    fn new(text: &'a str) -> Self {
        Lexer {
            text,
            position: 0,
            token_start: 0,
        }
    }

    /// `message`, with the position of the current token and the text that follows it.
    fn describe(&self, message: impl AsRef<str>) -> String {
        let start = self.token_start.min(self.text.len());
        let mut end = (start + 40).min(self.text.len());
        while !self.text.is_char_boundary(end) {
            end -= 1;
        }
        let near: Vec<&str> = self.text[start..end].split_whitespace().collect();
        format!(
            "legacy file: {} at byte {start}, near '{}'",
            message.as_ref(),
            near.join(" ")
        )
    }

    fn error(&self, message: impl AsRef<str>) -> Error {
        Error::InvalidInput(self.describe(message))
    }

    /// The error for content that is well formed but not a plain complex number.
    fn unsupported(&self, message: impl AsRef<str>) -> Error {
        Error::Unsupported(format!(
            "{} (only plain complex numbers are supported)",
            self.describe(message)
        ))
    }

    fn take_while(&mut self, accept: impl Fn(u8) -> bool) -> &'a str {
        let bytes = self.text.as_bytes();
        let start = self.position;
        while self.position < bytes.len() && accept(bytes[self.position]) {
            self.position += 1;
        }
        &self.text[start..self.position]
    }

    fn peek_byte(&self, ahead: usize) -> Option<u8> {
        self.text.as_bytes().get(self.position + ahead).copied()
    }

    fn mark_number(&mut self, signed: bool) -> Result<Option<f64>> {
        let start = self.position;
        if signed && matches!(self.peek_byte(0), Some(b'+' | b'-')) {
            self.position += 1;
        }
        self.take_while(|c| c.is_ascii_digit() || c == b'.');
        let text = &self.text[start..self.position];
        if text.is_empty() {
            return Ok(None);
        }
        text.parse::<f64>()
            .map(Some)
            .map_err(|_| self.error(format!("malformed significance mark '{text}'")))
    }

    fn next(&mut self) -> Result<Token<'a>> {
        self.take_while(|c| c.is_ascii_whitespace());
        self.token_start = self.position;
        let Some(byte) = self.peek_byte(0) else {
            return Ok(Token::End);
        };
        let single = |lexer: &mut Self, token| {
            lexer.position += 1;
            Ok(token)
        };
        match byte {
            b'{' => single(self, Token::Open),
            b'}' => single(self, Token::Close),
            b',' => single(self, Token::Comma),
            b'+' => single(self, Token::Plus),
            b'*' => single(self, Token::Star),
            b'/' => single(self, Token::Slash),
            b'[' => single(self, Token::LeftBracket),
            b']' => single(self, Token::RightBracket),
            b'-' => {
                if self.peek_byte(1) == Some(b'>') {
                    self.position += 2;
                    Ok(Token::Arrow)
                } else {
                    single(self, Token::Minus)
                }
            }
            b'0'..=b'9' | b'.' => {
                let integer = self.take_while(|c| c.is_ascii_digit());
                let mut inexact = false;
                let mut fraction = "";
                if self.peek_byte(0) == Some(b'.') {
                    self.position += 1;
                    inexact = true;
                    fraction = self.take_while(|c| c.is_ascii_digit());
                }
                if integer.is_empty() && fraction.is_empty() {
                    return Err(self.error("isolated decimal point"));
                }
                let mut mark = None;
                if self.peek_byte(0) == Some(b'`') {
                    inexact = true;
                    self.position += 1;
                    mark = Some(if self.peek_byte(0) == Some(b'`') {
                        self.position += 1;
                        Mark::Accuracy(
                            self.mark_number(true)?
                                .ok_or_else(|| self.error("accuracy mark without a number"))?,
                        )
                    } else {
                        self.mark_number(false)?
                            .map_or(Mark::Machine, Mark::Precision)
                    });
                }
                let mut exponent = 0i64;
                if self.peek_byte(0) == Some(b'*') && self.peek_byte(1) == Some(b'^') {
                    inexact = true;
                    self.position += 2;
                    let start = self.position;
                    if matches!(self.peek_byte(0), Some(b'+' | b'-')) {
                        self.position += 1;
                    }
                    let digits = self.take_while(|c| c.is_ascii_digit());
                    if digits.is_empty() {
                        return Err(self.error("power of ten without digits"));
                    }
                    exponent = self.text[start..self.position]
                        .parse()
                        .map_err(|_| self.error("power of ten out of range"))?;
                }
                Ok(Token::Number {
                    integer,
                    fraction,
                    inexact,
                    mark,
                    exponent,
                })
            }
            b'A'..=b'Z' | b'a'..=b'z' => {
                let word = self.take_while(|c| c.is_ascii_alphanumeric());
                Ok(if word == "I" {
                    Token::ImaginaryUnit
                } else {
                    Token::Identifier(word)
                })
            }
            _ => {
                let character = self.text[self.position..]
                    .chars()
                    .next()
                    .expect("a byte remains");
                self.position += character.len_utf8();
                Ok(Token::Other(character))
            }
        }
    }
}

/// Remove Mathematica line continuations (a backslash followed by a line break).
fn join_continuations(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(index) = rest.find('\\') {
        out.push_str(&rest[..index]);
        let after = &rest[index + 1..];
        if let Some(stripped) = after.strip_prefix("\r\n") {
            rest = stripped;
        } else if let Some(stripped) = after.strip_prefix('\n') {
            rest = stripped;
        } else {
            out.push('\\');
            rest = after;
        }
    }
    out.push_str(rest);
    out
}

struct Parser<'a> {
    lexer: Lexer<'a>,
    current: Token<'a>,
}

impl<'a> Parser<'a> {
    fn new(text: &'a str) -> Result<Self> {
        let mut lexer = Lexer::new(text);
        let current = lexer.next()?;
        Ok(Parser { lexer, current })
    }

    fn advance(&mut self) -> Result<Token<'a>> {
        let next = self.lexer.next()?;
        Ok(std::mem::replace(&mut self.current, next))
    }

    fn expect(&mut self, token: Token<'a>, what: &str) -> Result<()> {
        if self.current == token {
            self.advance()?;
            Ok(())
        } else {
            Err(self.lexer.error(format!("expected {what}")))
        }
    }

    fn digits_to_integer(&self, digits: &str) -> Result<Integer> {
        digits
            .parse::<Integer>()
            .map_err(|_| self.lexer.error("malformed integer"))
    }

    /// An unsigned exact integer literal.
    fn unsigned_integer(&mut self) -> Result<Integer> {
        match self.current.clone() {
            Token::Number {
                integer,
                inexact: false,
                ..
            } => {
                let value = self.digits_to_integer(integer)?;
                self.advance()?;
                Ok(value)
            }
            _ => Err(self.lexer.error("expected an exact integer")),
        }
    }

    /// An unsigned real literal: an exact integer, an exact ratio of integers, or an
    /// inexact decimal.
    fn unsigned_real(&mut self) -> Result<LegacyReal> {
        match self.current.clone() {
            Token::Number {
                integer,
                fraction,
                inexact,
                mark,
                exponent,
            } => {
                if !inexact {
                    let numerator = self.unsigned_integer()?;
                    if self.current == Token::Slash {
                        self.advance()?;
                        let denominator = self.unsigned_integer()?;
                        if denominator.is_zero() {
                            return Err(self.lexer.error("zero denominator"));
                        }
                        return Ok(LegacyReal::Exact(Rational::new(numerator, denominator)));
                    }
                    return Ok(LegacyReal::Exact(Rational::from(numerator)));
                }
                let mut digits = String::with_capacity(integer.len() + fraction.len());
                digits.push_str(integer);
                digits.push_str(fraction);
                let mantissa = self.digits_to_integer(&digits)?;
                let exponent = exponent
                    .checked_sub(fraction.len() as i64)
                    .filter(|e| e.abs() <= 100_000)
                    .ok_or_else(|| self.lexer.error("power of ten out of range"))?;
                self.advance()?;
                Ok(LegacyReal::Inexact(Decimal {
                    mantissa,
                    exponent,
                    mark,
                }))
            }
            _ => Err(self.lexer.error("expected a number")),
        }
    }

    fn negate(value: LegacyReal) -> LegacyReal {
        match value {
            LegacyReal::Exact(r) => LegacyReal::Exact(-r),
            LegacyReal::Inexact(d) => LegacyReal::Inexact(Decimal {
                mantissa: -d.mantissa,
                ..d
            }),
        }
    }

    /// A signed real literal.
    fn signed_real(&mut self) -> Result<LegacyReal> {
        let negative = match self.current {
            Token::Minus => {
                self.advance()?;
                true
            }
            Token::Plus => {
                self.advance()?;
                false
            }
            _ => false,
        };
        let value = self.unsigned_real()?;
        Ok(if negative { Self::negate(value) } else { value })
    }

    /// A complex number in Mathematica input form: `a`, `b*I`, `a + b*I`, `a - b*I`, `I`.
    fn complex(&mut self) -> Result<LegacyValue> {
        let mut re: Option<LegacyReal> = None;
        let mut im: Option<LegacyReal> = None;
        let mut first = true;
        loop {
            let negative = match self.current {
                Token::Minus => {
                    self.advance()?;
                    true
                }
                Token::Plus => {
                    self.advance()?;
                    false
                }
                _ if first => false,
                _ => return Err(self.lexer.error("expected '+', '-', ',' or '}'")),
            };
            first = false;
            let (value, imaginary) = match self.current {
                Token::ImaginaryUnit => {
                    self.advance()?;
                    (LegacyReal::Exact(Rational::one()), true)
                }
                Token::Number { .. } => {
                    let value = self.unsigned_real()?;
                    if self.current == Token::Star {
                        self.advance()?;
                        if self.current != Token::ImaginaryUnit {
                            return Err(self
                                .lexer
                                .unsupported("product that is not a multiple of I"));
                        }
                        self.advance()?;
                        (value, true)
                    } else {
                        (value, false)
                    }
                }
                Token::Identifier(_) | Token::Other(_) | Token::LeftBracket => {
                    return Err(self.lexer.unsupported("symbolic entry"));
                }
                _ => return Err(self.lexer.error("expected a number")),
            };
            let value = if negative { Self::negate(value) } else { value };
            let slot = if imaginary { &mut im } else { &mut re };
            if slot.is_some() {
                return Err(self
                    .lexer
                    .unsupported("sum with repeated real or imaginary part"));
            }
            *slot = Some(value);
            if matches!(self.current, Token::Comma | Token::Close) {
                break;
            }
        }
        let zero = || LegacyReal::Exact(Rational::zero());
        Ok(LegacyValue {
            re: re.unwrap_or_else(zero),
            im: im.unwrap_or_else(zero),
        })
    }

    /// `{a, b, c}` with exact rational entries.
    fn exact_triple(&mut self) -> Result<[Rational; 3]> {
        self.expect(Token::Open, "'{'")?;
        let mut values = Vec::with_capacity(3);
        loop {
            match self.signed_real()? {
                LegacyReal::Exact(value) => values.push(value),
                LegacyReal::Inexact(_) => {
                    return Err(self.lexer.error("coordinates must be exact rationals"));
                }
            }
            if self.current == Token::Comma {
                self.advance()?;
            } else {
                break;
            }
        }
        self.expect(Token::Close, "'}'")?;
        <[Rational; 3]>::try_from(values)
            .map_err(|_| self.lexer.error("a point needs exactly three coordinates"))
    }
}

/// Parse the text of a `BClist` file.
///
/// A file whose entries are not plain numbers (the symbolic boundary condition at the
/// origin, which contains logarithms and multiple polylogarithms) gives
/// [`Error::Unsupported`]; any other deviation from the format gives
/// [`Error::InvalidInput`].
pub fn parse_bclist(text: &str) -> Result<LegacyBoundary> {
    let joined = join_continuations(text);
    let mut parser = Parser::new(&joined)?;
    parser.expect(Token::Open, "'{'")?;

    parser.expect(Token::Open, "'{'")?;
    let mut coordinates: [Option<Rational>; 4] = [None, None, None, None];
    loop {
        match parser.advance()? {
            Token::Identifier("vv") => {}
            _ => return Err(parser.lexer.error("expected a rule vv[n] -> value")),
        }
        parser.expect(Token::LeftBracket, "'['")?;
        let index = parser
            .unsigned_integer()?
            .to_i64()
            .filter(|n| (1..=4).contains(n))
            .ok_or_else(|| parser.lexer.error("variable index must be 1..4"))?;
        parser.expect(Token::RightBracket, "']'")?;
        parser.expect(Token::Arrow, "'->'")?;
        let LegacyReal::Exact(value) = parser.signed_real()? else {
            return Err(parser.lexer.error("coordinates must be exact rationals"));
        };
        if coordinates[index as usize - 1].replace(value).is_some() {
            return Err(parser.lexer.error("variable assigned twice"));
        }
        if parser.current == Token::Comma {
            parser.advance()?;
        } else {
            break;
        }
    }
    parser.expect(Token::Close, "'}'")?;
    let [Some(s), Some(t), Some(b), Some(u)] = coordinates else {
        return Err(parser.lexer.error("the rules must assign vv[1]..vv[4]"));
    };
    if &(&b - &s) - &t != u {
        return Err(parser
            .lexer
            .error("stored vv[4] differs from vv[3] - vv[1] - vv[2]"));
    }
    parser.expect(Token::Comma, "','")?;

    parser.expect(Token::Open, "'{'")?;
    let mut rows = Vec::with_capacity(EPSILON_ORDERS);
    loop {
        parser.expect(Token::Open, "'{'")?;
        let mut row = Vec::with_capacity(64);
        loop {
            row.push(parser.complex()?);
            if parser.current == Token::Comma {
                parser.advance()?;
            } else {
                break;
            }
        }
        parser.expect(Token::Close, "'}'")?;
        rows.push(row);
        if parser.current == Token::Comma {
            parser.advance()?;
        } else {
            break;
        }
    }
    parser.expect(Token::Close, "'}'")?;
    parser.expect(Token::Comma, "','")?;
    let delta = parser.signed_real()?;
    parser.expect(Token::Close, "'}'")?;
    if parser.current != Token::End {
        return Err(parser.lexer.error("unexpected text after the expression"));
    }
    Ok(LegacyBoundary {
        point: [s, t, b],
        u,
        rows,
        delta,
    })
}

/// The points of an `Exists` list.
#[derive(Clone, Debug)]
pub struct ExistsList {
    /// The listed points `(s, t, b)`, in file order.
    pub points: Vec<[Rational; 3]>,
    /// Non-empty lines of the file.
    pub lines: usize,
    /// Lines that hold more than one point because a line break is missing.
    pub glued_lines: usize,
}

/// Parse the text of an `Exists_BClist_*list.txt` file: a sequence of `{s, t, b}` with
/// exact rational entries. Points are recognised by their braces, so two points on one
/// line are read as two points.
pub fn parse_exists(text: &str) -> Result<ExistsList> {
    let joined = join_continuations(text);
    let mut parser = Parser::new(&joined)?;
    let mut points = Vec::new();
    while parser.current != Token::End {
        points.push(parser.exact_triple()?);
    }
    let mut lines = 0;
    let mut glued_lines = 0;
    for line in joined.lines() {
        let opened = line.bytes().filter(|&c| c == b'{').count();
        if !line.trim().is_empty() {
            lines += 1;
        }
        if opened > 1 {
            glued_lines += 1;
        }
    }
    Ok(ExistsList {
        points,
        lines,
        glued_lines,
    })
}

/// Parse an inventory of grid files: a Mathematica association
/// `<| {s, t, b} -> "hash", ... |>` that maps every stored point to the hash in the name
/// of its file. Returns `(point, hash)` pairs in file order.
pub fn parse_hash_inventory(text: &str) -> Result<Vec<([Rational; 3], String)>> {
    let mut entries = Vec::new();
    let mut rest = text;
    while let Some(open) = rest.find('{') {
        let close = rest[open..]
            .find('}')
            .map(|offset| open + offset)
            .ok_or_else(|| Error::InvalidInput("inventory: unbalanced braces".into()))?;
        let mut parser = Parser::new(&rest[open..=close])?;
        let point = parser.exact_triple()?;
        let after = rest[close + 1..].trim_start();
        let quoted = after
            .strip_prefix("->")
            .map(str::trim_start)
            .and_then(|s| s.strip_prefix('"'))
            .ok_or_else(|| Error::InvalidInput("inventory: expected -> \"hash\"".into()))?;
        let end = quoted
            .find('"')
            .ok_or_else(|| Error::InvalidInput("inventory: unterminated hash".into()))?;
        let hash = &quoted[..end];
        if hash.is_empty() || !hash.bytes().all(|c| c.is_ascii_digit()) {
            return Err(Error::InvalidInput(format!(
                "inventory: hash '{hash}' is not a decimal integer"
            )));
        }
        entries.push((point, hash.to_owned()));
        rest = &quoted[end + 1..];
    }
    Ok(entries)
}

/// A polynomial in `(s, t, b)` with rational coefficients, keyed by exponents.
type Polynomial = BTreeMap<[u32; 3], Rational>;

fn polynomial_add(a: &Polynomial, b: &Polynomial, sign_b: i64) -> Polynomial {
    let mut out = a.clone();
    let factor = Rational::from(sign_b);
    for (exponents, coefficient) in b {
        let term = coefficient * &factor;
        let entry = out.entry(*exponents).or_insert_with(Rational::zero);
        *entry += &term;
    }
    out.retain(|_, coefficient| !coefficient.is_zero());
    out
}

fn polynomial_mul(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (ea, ca) in a {
        for (eb, cb) in b {
            let exponents = [ea[0] + eb[0], ea[1] + eb[1], ea[2] + eb[2]];
            let term = ca * cb;
            let entry = out.entry(exponents).or_insert_with(Rational::zero);
            *entry += &term;
        }
    }
    out.retain(|_, coefficient| !coefficient.is_zero());
    out
}

fn polynomial_constant(value: Rational) -> Polynomial {
    let mut out = Polynomial::new();
    if !value.is_zero() {
        out.insert([0, 0, 0], value);
    }
    out
}

fn polynomial_variable(index: usize) -> Polynomial {
    let mut exponents = [0u32; 3];
    exponents[index] = 1;
    Polynomial::from([(exponents, Rational::one())])
}

/// Recursive-descent parser for polynomial expressions in `s`, `t`, `b` with integer
/// coefficients, as found in the `radicand` fields of `integral-systems.json`.
struct PolynomialParser<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl PolynomialParser<'_> {
    fn error(&self) -> Error {
        Error::InvalidInput(format!(
            "cannot parse radicand '{}' at byte {}",
            String::from_utf8_lossy(self.bytes),
            self.position
        ))
    }

    fn peek(&mut self) -> Option<u8> {
        while self
            .bytes
            .get(self.position)
            .is_some_and(|c| c.is_ascii_whitespace())
        {
            self.position += 1;
        }
        self.bytes.get(self.position).copied()
    }

    fn unsigned(&mut self) -> Result<u64> {
        self.peek();
        let start = self.position;
        while self
            .bytes
            .get(self.position)
            .is_some_and(|c| c.is_ascii_digit())
        {
            self.position += 1;
        }
        std::str::from_utf8(&self.bytes[start..self.position])
            .ok()
            .and_then(|digits| digits.parse().ok())
            .ok_or_else(|| self.error())
    }

    fn expression(&mut self) -> Result<Polynomial> {
        let mut value = self.term()?;
        loop {
            match self.peek() {
                Some(b'+') => {
                    self.position += 1;
                    value = polynomial_add(&value, &self.term()?, 1);
                }
                Some(b'-') => {
                    self.position += 1;
                    value = polynomial_add(&value, &self.term()?, -1);
                }
                _ => return Ok(value),
            }
        }
    }

    fn term(&mut self) -> Result<Polynomial> {
        let mut value = self.factor()?;
        while self.peek() == Some(b'*') {
            self.position += 1;
            value = polynomial_mul(&value, &self.factor()?);
        }
        Ok(value)
    }

    fn factor(&mut self) -> Result<Polynomial> {
        let base = match self.peek() {
            Some(b'-') => {
                self.position += 1;
                return Ok(polynomial_add(&Polynomial::new(), &self.factor()?, -1));
            }
            Some(b'(') => {
                self.position += 1;
                let inner = self.expression()?;
                if self.peek() != Some(b')') {
                    return Err(self.error());
                }
                self.position += 1;
                inner
            }
            Some(b's') => {
                self.position += 1;
                polynomial_variable(0)
            }
            Some(b't') => {
                self.position += 1;
                polynomial_variable(1)
            }
            Some(b'b') => {
                self.position += 1;
                polynomial_variable(2)
            }
            Some(c) if c.is_ascii_digit() => {
                polynomial_constant(Rational::from(Integer::from(self.unsigned()?)))
            }
            _ => return Err(self.error()),
        };
        if self.peek() == Some(b'^') {
            self.position += 1;
            let power = self.unsigned()?;
            if power > 64 {
                return Err(self.error());
            }
            let mut value = polynomial_constant(Rational::one());
            for _ in 0..power {
                value = polynomial_mul(&value, &base);
            }
            return Ok(value);
        }
        Ok(base)
    }
}

fn parse_polynomial(text: &str) -> Result<Polynomial> {
    let mut parser = PolynomialParser {
        bytes: text.as_bytes(),
        position: 0,
    };
    let value = parser.expression()?;
    if parser.peek().is_some() {
        return Err(parser.error());
    }
    Ok(value)
}

/// How the sheet of a root follows from the position of the point.
#[derive(Clone, Debug, PartialEq)]
enum SheetRule {
    /// The radicand is not of the form threshold minus variable: principal sheet.
    Principal,
    /// The radicand is `threshold - variable`, with the variable `s`, `t`, `b` or `u`
    /// (index 0..=3): opposite sheet when the variable exceeds the threshold.
    Threshold {
        variable: usize,
        threshold: Rational,
    },
}

fn sheet_rules(family: Family) -> &'static [SheetRule] {
    static RULES: OnceLock<[Vec<SheetRule>; 2]> = OnceLock::new();
    let rules = RULES.get_or_init(|| {
        let document: serde_json::Value =
            serde_json::from_str(include_str!("../../../../data/gg_hg/integral-systems.json"))
                .expect("embedded integral-systems.json is valid JSON");
        let build = |family: Family| -> Vec<SheetRule> {
            let system = document["systems"]
                .as_array()
                .and_then(|systems| {
                    systems
                        .iter()
                        .find(|system| system["family"] == legacy_family_name(family))
                })
                .expect("embedded integral-systems.json lists both families");
            let roots = system["roots"]
                .as_array()
                .expect("embedded integral-systems.json lists the roots of a family");
            assert_eq!(roots.len(), family.roots(), "number of registered roots");
            // The thresholds of the old solver: {0, 1} for s and t, {0, 1, 4} for b and u.
            let s = polynomial_variable(0);
            let t = polynomial_variable(1);
            let b = polynomial_variable(2);
            let u = polynomial_add(&polynomial_add(&b, &s, -1), &t, -1);
            let candidates: [(&Polynomial, &[i64]); 4] = [
                (&s, &[0, 1][..]),
                (&t, &[0, 1][..]),
                (&b, &[0, 1, 4][..]),
                (&u, &[0, 1, 4][..]),
            ];
            roots
                .iter()
                .map(|root| {
                    let radicand = parse_polynomial(
                        root["radicand"].as_str().expect("a radicand is a string"),
                    )
                    .expect("embedded radicands are polynomials in s, t, b");
                    for (variable, (polynomial, thresholds)) in candidates.iter().enumerate() {
                        for &threshold in *thresholds {
                            let candidate = polynomial_add(
                                &polynomial_constant(Rational::from(threshold)),
                                polynomial,
                                -1,
                            );
                            if candidate == radicand {
                                return SheetRule::Threshold {
                                    variable,
                                    threshold: Rational::from(threshold),
                                };
                            }
                        }
                    }
                    SheetRule::Principal
                })
                .collect()
        };
        [build(Family::Planar), build(Family::Nonplanar)]
    });
    &rules[super::family_index(family)]
}

/// The root sheets of the old solver's physical branch at `point = (s, t, b)`.
///
/// A root whose radicand is `threshold - variable`, for a variable among `s`, `t`, `b`,
/// `u = b - s - t` and one of its thresholds (`{0, 1}` for `s` and `t`, `{0, 1, 4}` for
/// `b` and `u`), is on the sheet opposite to the principal square root when the variable
/// exceeds the threshold, which is the `+i0` continuation
/// `sqrt(threshold - variable - i0) = -i sqrt(variable - threshold)`. Every other root is
/// on the principal sheet. The radicands are read from `data/gg_hg/integral-systems.json`.
pub fn physical_root_sheets(family: Family, point: &[Rational; 3]) -> Vec<bool> {
    let [s, t, b] = point;
    let u = &(b - s) - t;
    let variables = [s, t, b, &u];
    sheet_rules(family)
        .iter()
        .map(|rule| match rule {
            SheetRule::Principal => false,
            SheetRule::Threshold {
                variable,
                threshold,
            } => variables[*variable] > threshold,
        })
        .collect()
}

/// Parameters of the conversion of legacy files into records.
#[derive(Clone, Debug)]
pub struct LegacyOptions {
    /// Binary digits kept below the stored error estimate `delta` (see the
    /// [module documentation](self)).
    pub guard_bits: u32,
    /// Upper limit of the verified digits claimed for a legacy record.
    pub digits_cap: u32,
}

impl Default for LegacyOptions {
    fn default() -> Self {
        LegacyOptions {
            guard_bits: 24,
            digits_cap: 24,
        }
    }
}

/// `floor(log2(value))` of a positive rational.
pub(super) fn floor_log2(value: &Rational) -> i64 {
    let numerator = value.numerator();
    let denominator = value.denominator();
    let estimate = numerator.significant_bits() as i64 - denominator.significant_bits() as i64;
    // 2^(estimate - 1) < value < 2^(estimate + 1).
    let at_least = if estimate >= 0 {
        numerator >= (denominator << estimate as u64)
    } else {
        (numerator << estimate.unsigned_abs()) >= denominator
    };
    if at_least { estimate } else { estimate - 1 }
}

/// The binary grid exponent `q` used for a record with error estimate `delta`: values
/// are stored as integer multiples of `2^-q`.
pub fn legacy_grid_bits(delta: &Rational, options: &LegacyOptions) -> Result<i64> {
    if delta.is_zero() || delta.is_negative() {
        return Err(Error::Unsupported(
            "legacy record without a positive error estimate".into(),
        ));
    }
    Ok(i64::from(options.guard_bits) - floor_log2(delta))
}

/// Convert one parsed legacy file into a record of `family` (see the
/// [module documentation](self) for the rules).
pub fn legacy_record(
    family: Family,
    boundary: &LegacyBoundary,
    provenance: &str,
    options: &LegacyOptions,
) -> Result<BoundaryRecord> {
    let dimension = family.dimension();
    if boundary.rows.len() != EPSILON_ORDERS || boundary.rows.iter().any(|r| r.len() != dimension) {
        return Err(Error::InvalidInput(format!(
            "legacy file has {} rows of {:?} entries, expected {EPSILON_ORDERS} rows of {dimension} for {}",
            boundary.rows.len(),
            boundary.rows.iter().map(Vec::len).collect::<Vec<_>>(),
            legacy_family_name(family)
        )));
    }
    let delta = boundary.delta.to_rational();
    let grid_bits = legacy_grid_bits(&delta, options)?;
    let grid = if grid_bits >= 0 {
        Rational::new(Integer::one(), Integer::one() << grid_bits as u64)
    } else {
        Rational::from(Integer::one() << grid_bits.unsigned_abs())
    };
    let on_grid = |n: &Integer| -> Rational {
        if grid_bits >= 0 {
            Rational::new(n.clone(), Integer::one() << grid_bits as u64)
        } else {
            Rational::from(n << grid_bits.unsigned_abs())
        }
    };

    let mut parts = Vec::with_capacity(EPSILON_ORDERS * dimension);
    let mut widest = 0u64;
    for value in boundary.rows.iter().flatten() {
        let (re, re_exact) = value.re.on_grid(grid_bits);
        let (im, im_exact) = value.im.on_grid(grid_bits);
        widest = widest.max(re.significant_bits()).max(im.significant_bits());
        parts.push((
            re,
            im,
            re_exact && im_exact,
            value.re.is_exact() && value.im.is_exact(),
        ));
    }
    let bits = u32::try_from(widest.div_ceil(64).max(1) * 64)
        .map_err(|_| Error::InvalidInput("legacy value too large".into()))?;

    // Rounding each part by at most half a grid step moves the complex value by less
    // than one grid step.
    let inexact_error = Float::from_rational_round(&(&delta + &grid), 53, RoundingDirection::Up);
    let rounded_error = Float::from_rational_round(&grid, 53, RoundingDirection::Up);
    let zero_error = Float::with_val(53, 0);

    let mut coefficients = Vec::with_capacity(EPSILON_ORDERS);
    let mut errors = Vec::with_capacity(EPSILON_ORDERS);
    let mut largest_error = &zero_error;
    for row in parts.chunks(dimension) {
        let mut values = Vec::with_capacity(dimension);
        let mut row_errors = Vec::with_capacity(dimension);
        for (re, im, on_grid_exactly, written_exactly) in row {
            values.push(Complex::new(
                Float::from_rational_round(&on_grid(re), bits, RoundingDirection::Nearest),
                Float::from_rational_round(&on_grid(im), bits, RoundingDirection::Nearest),
            ));
            let error = if *on_grid_exactly {
                &zero_error
            } else if *written_exactly {
                &rounded_error
            } else {
                &inexact_error
            };
            if error > largest_error {
                largest_error = error;
            }
            row_errors.push(error.clone());
        }
        coefficients.push(values);
        errors.push(row_errors);
    }

    let largest = largest_error
        .try_to_rational()
        .expect("error estimates are finite");
    let mut verified_digits = options.digits_cap;
    while verified_digits > 0
        && &largest * &Rational::from(Integer::from(10u64).pow(u64::from(verified_digits)))
            > Rational::one()
    {
        verified_digits -= 1;
    }

    Ok(BoundaryRecord {
        family,
        point: boundary.point.clone(),
        root_sheets: physical_root_sheets(family, &boundary.point),
        coefficients,
        errors,
        verified_digits,
        provenance: provenance.to_owned(),
    })
}

/// How a grid point appears in the `Exists` lists of the old grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Listing {
    /// Listed in the W-boson list (`pWlist`).
    ListedW,
    /// Listed in the Z-boson list (`pZlist`).
    ListedZ,
    /// The Euclidean base point listed in the default list (`plist`).
    Anchor,
    /// A regular file that no list mentions.
    Unlisted,
}

impl Listing {
    fn describe(self) -> &'static str {
        match self {
            Listing::ListedW => "listed in the Exists pW list",
            Listing::ListedZ => "listed in the Exists pZ list",
            Listing::Anchor => "Euclidean base point of the Exists plist",
            Listing::Unlisted => "not listed in any Exists list",
        }
    }
}

/// The provenance text given to records converted from the legacy grid of `family`.
pub fn legacy_provenance(family: Family, listing: Listing, options: &LegacyOptions) -> String {
    format!(
        "Legacy higgsew Mathematica boundary grid {} (BClist files, {}); values rounded to a binary grid {} bits below the stored error estimate delta, error = delta + grid step, verified digits capped at {}; root sheets from the physical threshold rule; converted by pp_hj_cache convert-legacy",
        legacy_family_name(family),
        listing.describe(),
        options.guard_bits,
        options.digits_cap
    )
}

/// Outcome of [`convert_grid`].
#[derive(Clone, Debug)]
pub struct LegacyReport {
    /// The family of the grid.
    pub family: Family,
    /// `BClist` files considered (inventory entries, or directory entries without one).
    pub files: usize,
    /// Files converted into records.
    pub converted: usize,
    /// Converted records per [`Listing`] class.
    pub by_listing: BTreeMap<Listing, usize>,
    /// Files that were not converted, with the reason.
    pub skipped: Vec<(String, String)>,
    /// Points per `Exists` list (`"W"`, `"Z"`, `"plain"`).
    pub exists_points: BTreeMap<String, usize>,
    /// Lines holding two points per `Exists` list.
    pub glued_lines: BTreeMap<String, usize>,
    /// Points of the `Exists` lists for which no file was converted.
    pub listed_without_file: Vec<[Rational; 3]>,
    /// `BClist` files of the directory that the inventory does not mention.
    pub files_not_in_inventory: Vec<String>,
    /// Smallest and largest stored `delta` among the converted files.
    pub delta_range: (f64, f64),
    /// Largest absolute value of a real or imaginary part among the converted files.
    pub largest_part: f64,
    /// Number of converted records per binary precision.
    pub by_bits: BTreeMap<u32, usize>,
    /// Records that were new to the bank, replaced a record, or were not better than an
    /// existing record.
    pub outcomes: (usize, usize, usize),
}

#[derive(Default)]
struct Tally {
    converted: usize,
    by_listing: BTreeMap<Listing, usize>,
    skipped: Vec<(String, String)>,
    delta_min: f64,
    delta_max: f64,
    largest_part: f64,
    by_bits: BTreeMap<u32, usize>,
    outcomes: (usize, usize, usize),
    points: Vec<[Rational; 3]>,
}

/// Convert a legacy grid directory into records and insert them into `bank`.
///
/// `grid_dir` is the directory of one family, containing `BClist/` and `Exists/`.
/// With an `inventory` (see [`parse_hash_inventory`]) exactly the listed files are read,
/// each must hold the listed point, and files of `BClist/` that the inventory does not
/// mention are reported; without one, every `BClist_<family>_p<digits>.txt` of the
/// directory is read. Files are processed in parallel on the current rayon pool.
///
/// Files with symbolic entries (the boundary condition at the origin) are skipped and
/// reported; every other failure aborts the conversion. Points are classified by the
/// `Exists` lists; files that no list mentions are converted as well.
pub fn convert_grid(
    family: Family,
    grid_dir: &Path,
    inventory: Option<&Path>,
    options: &LegacyOptions,
    bank: &PointBank,
) -> Result<LegacyReport> {
    let name = legacy_family_name(family);
    let directory = grid_dir.join("BClist");
    let prefix = format!("BClist_{name}_p");

    let mut listing_of: HashMap<[Rational; 3], Listing> = HashMap::new();
    let mut exists_points = BTreeMap::new();
    let mut glued_lines = BTreeMap::new();
    for (label, suffix, listing) in [
        ("plain", "", Listing::Anchor),
        ("Z", "Z", Listing::ListedZ),
        ("W", "W", Listing::ListedW),
    ] {
        let path = grid_dir
            .join("Exists")
            .join(format!("Exists_BClist_{name}_p{suffix}list.txt"));
        if !path.is_file() {
            continue;
        }
        let list = parse_exists(&std::fs::read_to_string(&path)?)?;
        exists_points.insert(label.to_owned(), list.points.len());
        glued_lines.insert(label.to_owned(), list.glued_lines);
        for point in list.points {
            listing_of.insert(point, listing);
        }
    }

    let mut on_disk: HashSet<String> = HashSet::new();
    for entry in std::fs::read_dir(&directory)? {
        let entry = entry?;
        let file_name = entry.file_name().to_string_lossy().into_owned();
        let is_grid_file = file_name
            .strip_prefix(&prefix)
            .and_then(|rest| rest.strip_suffix(".txt"))
            .is_some_and(|hash| !hash.is_empty() && hash.bytes().all(|c| c.is_ascii_digit()));
        if is_grid_file && entry.file_type()?.is_file() {
            on_disk.insert(file_name);
        }
    }

    let mut files_not_in_inventory = Vec::new();
    let jobs: Vec<(String, Option<[Rational; 3]>)> = match inventory {
        Some(path) => {
            let entries = parse_hash_inventory(&std::fs::read_to_string(path)?)?;
            let mut listed = HashSet::new();
            let mut jobs = Vec::with_capacity(entries.len());
            for (point, hash) in entries {
                let file_name = format!("{prefix}{hash}.txt");
                if !listed.insert(file_name.clone()) {
                    return Err(Error::InvalidInput(format!(
                        "inventory lists {file_name} twice"
                    )));
                }
                jobs.push((file_name, Some(point)));
            }
            files_not_in_inventory = on_disk.difference(&listed).cloned().collect();
            files_not_in_inventory.sort();
            jobs
        }
        None => {
            let mut names: Vec<String> = on_disk.iter().cloned().collect();
            names.sort();
            names.into_iter().map(|name| (name, None)).collect()
        }
    };

    let tally = Mutex::new(Tally {
        delta_min: f64::INFINITY,
        ..Tally::default()
    });
    jobs.par_iter()
        .try_for_each(|(file_name, expected)| -> Result<()> {
            let context = |error: Error| match error {
                Error::InvalidInput(message) => {
                    Error::InvalidInput(format!("{file_name}: {message}"))
                }
                other => other,
            };
            let text = std::fs::read_to_string(directory.join(file_name)).map_err(|error| {
                Error::InvalidInput(format!("cannot read grid file {file_name}: {error}"))
            })?;
            let boundary = match parse_bclist(&text) {
                Ok(boundary) => boundary,
                Err(Error::Unsupported(reason)) => {
                    let mut tally = tally.lock().unwrap_or_else(|e| e.into_inner());
                    tally.skipped.push((file_name.clone(), reason));
                    return Ok(());
                }
                Err(error) => return Err(context(error)),
            };
            if let Some(expected) = expected
                && *expected != boundary.point
            {
                return Err(Error::InvalidInput(format!(
                    "{file_name}: the stored point differs from the inventory entry"
                )));
            }
            let listing = listing_of
                .get(&boundary.point)
                .copied()
                .unwrap_or(Listing::Unlisted);
            let record = legacy_record(
                family,
                &boundary,
                &legacy_provenance(family, listing, options),
                options,
            )
            .map_err(context)?;
            let mut largest_part = 0f64;
            for value in record.coefficients.iter().flatten() {
                use symbolica::domains::float::RealLike;
                largest_part = largest_part
                    .max(value.re.to_f64().abs())
                    .max(value.im.to_f64().abs());
            }
            let bits = super::record_bits(&record);
            let delta = boundary.delta.to_rational().to_f64();
            let outcome = bank.insert_record(&record).map_err(context)?;
            let mut tally = tally.lock().unwrap_or_else(|e| e.into_inner());
            tally.converted += 1;
            *tally.by_listing.entry(listing).or_insert(0) += 1;
            tally.delta_min = tally.delta_min.min(delta);
            tally.delta_max = tally.delta_max.max(delta);
            tally.largest_part = tally.largest_part.max(largest_part);
            *tally.by_bits.entry(bits).or_insert(0) += 1;
            match outcome {
                InsertOutcome::Added => tally.outcomes.0 += 1,
                InsertOutcome::Replaced => tally.outcomes.1 += 1,
                InsertOutcome::Kept => tally.outcomes.2 += 1,
            }
            tally.points.push(boundary.point);
            Ok(())
        })?;

    let mut tally = tally.into_inner().unwrap_or_else(|e| e.into_inner());
    tally.skipped.sort();
    let converted: HashSet<&[Rational; 3]> = tally.points.iter().collect();
    let mut listed_without_file: Vec<[Rational; 3]> = listing_of
        .keys()
        .filter(|point| !converted.contains(point))
        .cloned()
        .collect();
    listed_without_file.sort();
    Ok(LegacyReport {
        family,
        files: jobs.len(),
        converted: tally.converted,
        by_listing: tally.by_listing,
        skipped: tally.skipped,
        exists_points,
        glued_lines,
        listed_without_file,
        files_not_in_inventory,
        delta_range: (tally.delta_min, tally.delta_max),
        largest_part: tally.largest_part,
        by_bits: tally.by_bits,
        outcomes: tally.outcomes,
    })
}

/// The chamber signs used to describe a point in reports: `(s, t, u)`.
pub fn invariant_signs(point: &[Rational; 3]) -> [i8; 3] {
    let [s, t, b] = point;
    let u = &(b - s) - t;
    [sign(s), sign(t), sign(&u)]
}

/// Path of the `BClist` file with the given hash in a grid directory of `family`.
pub fn bclist_path(family: Family, grid_dir: &Path, hash: &str) -> PathBuf {
    grid_dir
        .join("BClist")
        .join(format!("BClist_{}_p{hash}.txt", legacy_family_name(family)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rational(text: &str) -> Rational {
        match text.split_once('/') {
            Some((n, d)) => {
                Rational::new(n.parse::<Integer>().unwrap(), d.parse::<Integer>().unwrap())
            }
            None => Rational::from(text.parse::<Integer>().unwrap()),
        }
    }

    #[test]
    fn number_syntax_of_the_old_grid_is_understood() {
        // Two masters would be too few for a real file; the parser itself does not care.
        let text = "{{vv[1] -> -3/7, vv[2] -> 5, \n vv[3] -> 13074/5399, vv[4] -> 13074/5399 - 5 + 3/7}, x}";
        assert!(parse_bclist(text).is_err());
        let u = &(&rational("13074/5399") - &rational("5")) + &rational("3/7");
        let text = format!(
            "{{{{vv[1] -> -3/7, vv[2] -> 5, \n  vv[3] -> 13074/5399, vv[4] -> {}/{}}}, {{{{1.`300., 0, -0.5`299.698970004336, \
             2.5`10.*^-3 - 1.25`20.5*^2*I, 4.99468586389721493035113781331743219640918475198689036227275776010437307\\\n1690160141167197237856372217383767432170427807034930469239493538536277174672`\\\n137.84902317670708*^-103*\n     I, 2.90351721465814346565074060930979077595910202890601050520194433541696`39.70014050200964*^-202 + 0``238.8767479182808*I, \
             -3/4 + I, 7 - 1/3*I}}}}, 1.357375274338501*^-28}}",
            u.numerator(),
            u.denominator()
        );
        let parsed = parse_bclist(&text).unwrap();
        assert_eq!(
            parsed.point,
            [rational("-3/7"), rational("5"), rational("13074/5399")]
        );
        assert_eq!(parsed.u, u);
        let row = &parsed.rows[0];
        assert_eq!(row.len(), 8);
        assert_eq!(row[0].re.to_rational(), rational("1"));
        assert!(!row[0].re.is_exact());
        assert!(row[0].im.is_exact());
        assert!(row[1].re.is_exact() && row[1].re.to_rational().is_zero());
        assert_eq!(row[2].re.to_rational(), rational("-1/2"));
        assert_eq!(row[3].re.to_rational(), rational("1/400"));
        assert_eq!(row[3].im.to_rational(), rational("-125"));
        assert!(row[4].re.is_exact() && row[4].re.to_rational().is_zero());
        let LegacyReal::Inexact(tiny) = &row[4].im else {
            panic!("inexact expected")
        };
        let digits = "499468586389721493035113781331743219640918475198689036227275776010437307\
                      1690160141167197237856372217383767432170427807034930469239493538536277174672";
        assert_eq!(tiny.mantissa, digits.parse::<Integer>().unwrap());
        assert_eq!(tiny.exponent, -103 - (digits.len() as i64 - 1));
        assert_eq!(tiny.mark, Some(Mark::Precision(137.84902317670708)));
        let LegacyReal::Inexact(zero) = &row[5].im else {
            panic!("inexact expected")
        };
        assert!(zero.is_zero());
        assert_eq!(zero.mark, Some(Mark::Accuracy(238.8767479182808)));
        assert_eq!(row[6].re.to_rational(), rational("-3/4"));
        assert_eq!(row[6].im.to_rational(), rational("1"));
        assert_eq!(row[7].im.to_rational(), rational("-1/3"));
        assert_eq!(
            parsed.delta.to_rational(),
            Rational::new(
                Integer::from(1357375274338501u64),
                Integer::from(10u64).pow(43)
            )
        );
    }

    #[test]
    fn symbolic_entries_are_reported_as_unsupported() {
        let text = "{{vv[1] -> 0, vv[2] -> 0, vv[3] -> 0, vv[4] -> 0}, {{1, -Log[-b], Pi^2/6}}, 0}";
        assert!(matches!(parse_bclist(text), Err(Error::Unsupported(_))));
    }

    #[test]
    fn exists_lists_and_inventories() {
        let list =
            parse_exists("{1/2, -3, 13074/5399}\n{2, -1/5, 13074/5399}{-7/3, 4, 13074/5399}\n")
                .unwrap();
        assert_eq!(list.points.len(), 3);
        assert_eq!(list.lines, 2);
        assert_eq!(list.glued_lines, 1);
        assert_eq!(list.points[2][0], rational("-7/3"));
        let inventory = parse_hash_inventory(
            "<|\n{1/2,-3,13074/5399}->\"12345\",\n{-1/10, -1/25, -1/50}->\"99\"\n|>\n",
        )
        .unwrap();
        assert_eq!(inventory.len(), 2);
        assert_eq!(inventory[1].1, "99");
        assert_eq!(inventory[1].0[2], rational("-1/50"));
    }

    #[test]
    fn rounding_to_the_binary_grid() {
        let decimal = Decimal {
            mantissa: Integer::from(-15i64),
            exponent: -1,
            mark: None,
        };
        // -1.5 on the grid 2^-1 is -3; on the integer grid it rounds away from zero.
        assert_eq!(decimal.round_to_grid(1), Integer::from(-3i64));
        assert_eq!(decimal.round_to_grid(0), Integer::from(-2i64));
        assert_eq!(decimal.round_to_grid(-2), Integer::zero());
        assert_eq!(floor_log2(&rational("1")), 0);
        assert_eq!(floor_log2(&rational("3")), 1);
        assert_eq!(floor_log2(&rational("1/2")), -1);
        assert_eq!(floor_log2(&rational("3/8")), -2);
        assert_eq!(
            floor_log2(&rational(
                "1357375274338501/10000000000000000000000000000000000000000000"
            )),
            -93
        );
    }

    #[test]
    fn physical_sheets_reproduce_the_reference_germs() {
        // Germs recorded in RustFlow's fixtures/gg-hg/full-systems.json for the four
        // crossings of one physical W point.
        let b = "13074/5399";
        let s = "7971503245/51071474";
        let t = "-2233407629/25953770";
        let u = "-120961047183696014144/1789089966849483755";
        let point = |x: &str, y: &str| [rational(x), rational(y), rational(b)];
        for (x, y) in [(s, u), (s, t), (u, t), (t, s)] {
            assert_eq!(
                physical_root_sheets(Family::Planar, &point(x, y)),
                vec![false, true]
            );
        }
        let sheets = |x: &str, y: &str| physical_root_sheets(Family::Nonplanar, &point(x, y));
        assert_eq!(
            sheets(s, u),
            vec![false, true, false, false, false, false, false, false]
        );
        assert_eq!(
            sheets(s, t),
            vec![false, true, false, false, false, false, false, false]
        );
        assert_eq!(
            sheets(u, t),
            vec![false, true, true, false, false, false, false, false]
        );
        assert_eq!(
            sheets(t, s),
            vec![false, true, false, false, false, false, true, false]
        );
        // Euclidean points are on the principal sheet of every root.
        let anchor = [rational("-1/10"), rational("-1/5"), rational("-1")];
        assert_eq!(
            physical_root_sheets(Family::Nonplanar, &anchor),
            vec![false; 8]
        );
    }
}
