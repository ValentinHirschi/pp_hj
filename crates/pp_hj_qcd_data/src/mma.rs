//! A reader for the subset of Wolfram-language input form used by the plain-text files of
//! the old implementation: the master bases (`Bases/*.m`), the rule maps (`1LRules.m`,
//! `HjalteRulesProcessed.m`, `AToAf.m`), the root-flip rules (`RootFlips.m`) and the cached
//! DiffExp vectors (`Integrals/*.m`, `DataPoints/*.m`).
//!
//! Supported: comments, integers, decimal numbers with precision or accuracy marks and
//! `*^` exponents, strings, symbols (with `$`), lists, associations, function calls,
//! `->`, `:>`, `/;`, `/.`, `+`, `-`, `*`, `/`, `^`, juxtaposition and parentheses. The
//! result is a small syntax tree; [`Expr::to_symbolica`] writes it in Symbolica input
//! syntax.

use std::fmt::Write;

/// A parsed expression.
#[derive(Clone, Debug, PartialEq)]
pub enum Expr {
    /// An exact integer (decimal digits, optional sign handled by `Neg`).
    Int(String),
    /// An inexact number: mantissa digits (with a point), the power of ten (`*^`) and the
    /// mark text after the backquote(s), if any.
    Real {
        mantissa: String,
        exponent: i64,
        mark: Option<String>,
    },
    Str(String),
    Sym(String),
    List(Vec<Expr>),
    Assoc(Vec<Expr>),
    Call(Box<Expr>, Vec<Expr>),
    Add(Vec<Expr>),
    Mul(Vec<Expr>),
    /// `a / b`.
    Div(Box<Expr>, Box<Expr>),
    Pow(Box<Expr>, Box<Expr>),
    Neg(Box<Expr>),
    Rule(Box<Expr>, Box<Expr>),
    RuleDelayed(Box<Expr>, Box<Expr>),
    Condition(Box<Expr>, Box<Expr>),
    ReplaceAll(Box<Expr>, Box<Expr>),
    Equal(Box<Expr>, Box<Expr>),
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Int(String),
    Real(String, i64, Option<String>),
    Str(String),
    Sym(String),
    LBrack,
    RBrack,
    LBrace,
    RBrace,
    LParen,
    RParen,
    LAssoc,
    RAssoc,
    Comma,
    Plus,
    Minus,
    Times,
    Slash,
    Caret,
    Rule,
    RuleDelayed,
    Condition,
    ReplaceAll,
    Equal,
}

fn tokenize(text: &str) -> Result<Vec<Tok>, String> {
    // a backslash at the end of a line continues the current token on the next line
    let mut joined = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(k) = rest.find('\\') {
        joined.push_str(&rest[..k]);
        let after = &rest[k + 1..];
        let trimmed = after.trim_start_matches([' ', '\t', '\r']);
        if let Some(next) = trimmed.strip_prefix('\n') {
            rest = next.trim_start_matches([' ', '\t']);
        } else {
            joined.push('\\');
            rest = after;
        }
    }
    joined.push_str(rest);
    let chars: Vec<char> = joined.chars().collect();
    let mut i = 0;
    let mut out = Vec::new();
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        if c == '\\' && i + 1 < chars.len() && (chars[i + 1] == '\n' || chars[i + 1] == '\r') {
            i += 2;
            continue;
        }
        if c == '(' && chars.get(i + 1) == Some(&'*') {
            let mut depth = 1;
            i += 2;
            while i < chars.len() && depth > 0 {
                if chars[i] == '(' && chars.get(i + 1) == Some(&'*') {
                    depth += 1;
                    i += 2;
                } else if chars[i] == '*' && chars.get(i + 1) == Some(&')') {
                    depth -= 1;
                    i += 2;
                } else {
                    i += 1;
                }
            }
            continue;
        }
        if c.is_ascii_digit() || (c == '.' && chars.get(i + 1).is_some_and(|d| d.is_ascii_digit())) {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '\\') {
                if chars[i] == '\\' {
                    // line continuation inside a number
                    i += 1;
                    while i < chars.len() && chars[i].is_whitespace() {
                        i += 1;
                    }
                    continue;
                }
                i += 1;
            }
            let mut is_real = false;
            if i < chars.len() && chars[i] == '.' && chars.get(i + 1) != Some(&'.') {
                is_real = true;
                i += 1;
                while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '\\') {
                    if chars[i] == '\\' {
                        i += 1;
                        while i < chars.len() && chars[i].is_whitespace() {
                            i += 1;
                        }
                        continue;
                    }
                    i += 1;
                }
            }
            let digits: String = chars[start..i]
                .iter()
                .filter(|c| c.is_ascii_digit() || **c == '.')
                .collect();
            let mut mark = None;
            if i < chars.len() && chars[i] == '`' {
                is_real = true;
                let mstart = i;
                i += 1;
                if i < chars.len() && chars[i] == '`' {
                    i += 1;
                }
                while i < chars.len()
                    && (chars[i].is_ascii_digit() || chars[i] == '.' || chars[i] == '-' && i == mstart + 1)
                {
                    i += 1;
                }
                mark = Some(chars[mstart..i].iter().collect());
            }
            let mut exponent = 0i64;
            if i + 1 < chars.len() && chars[i] == '*' && chars[i + 1] == '^' {
                is_real = true;
                i += 2;
                let estart = i;
                if i < chars.len() && (chars[i] == '-' || chars[i] == '+') {
                    i += 1;
                }
                while i < chars.len() && chars[i].is_ascii_digit() {
                    i += 1;
                }
                let e: String = chars[estart..i].iter().collect();
                exponent = e.parse().map_err(|_| format!("bad exponent {e}"))?;
            }
            if is_real {
                out.push(Tok::Real(digits, exponent, mark));
            } else {
                out.push(Tok::Int(digits));
            }
            continue;
        }
        if c.is_alphabetic() || c == '$' || c == '_' {
            let start = i;
            while i < chars.len()
                && (chars[i].is_alphanumeric() || chars[i] == '$' || chars[i] == '`' || chars[i] == '_')
            {
                i += 1;
            }
            let name: String = chars[start..i].iter().collect();
            out.push(Tok::Sym(name));
            continue;
        }
        if c == '"' {
            let start = i + 1;
            i += 1;
            while i < chars.len() && chars[i] != '"' {
                i += 1;
            }
            out.push(Tok::Str(chars[start..i].iter().collect()));
            i += 1;
            continue;
        }
        let two: String = chars[i..(i + 2).min(chars.len())].iter().collect();
        let tok = match two.as_str() {
            "->" => Some(Tok::Rule),
            ":>" => Some(Tok::RuleDelayed),
            "/;" => Some(Tok::Condition),
            "/." => Some(Tok::ReplaceAll),
            "<|" => Some(Tok::LAssoc),
            "|>" => Some(Tok::RAssoc),
            "==" => Some(Tok::Equal),
            _ => None,
        };
        if let Some(tok) = tok {
            out.push(tok);
            i += 2;
            continue;
        }
        let tok = match c {
            '[' => Tok::LBrack,
            ']' => Tok::RBrack,
            '{' => Tok::LBrace,
            '}' => Tok::RBrace,
            '(' => Tok::LParen,
            ')' => Tok::RParen,
            ',' => Tok::Comma,
            '+' => Tok::Plus,
            '-' => Tok::Minus,
            '*' => Tok::Times,
            '/' => Tok::Slash,
            '^' => Tok::Caret,
            other => return Err(format!("unexpected character {other:?} at {i}")),
        };
        out.push(tok);
        i += 1;
    }
    Ok(out)
}

struct Parser {
    toks: Vec<Tok>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }
    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).cloned();
        self.pos += 1;
        t
    }
    fn expect(&mut self, t: Tok) -> Result<(), String> {
        match self.next() {
            Some(ref x) if *x == t => Ok(()),
            other => Err(format!("expected {t:?}, found {other:?} at token {}", self.pos - 1)),
        }
    }

    // Precedence, loosest first: /. , -> :> , /; , == , + - , * / , unary - , ^ , calls.
    fn expr(&mut self) -> Result<Expr, String> {
        self.replace_all()
    }
    fn replace_all(&mut self) -> Result<Expr, String> {
        let mut lhs = self.rule()?;
        while self.peek() == Some(&Tok::ReplaceAll) {
            self.next();
            let rhs = self.rule()?;
            lhs = Expr::ReplaceAll(Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }
    fn rule(&mut self) -> Result<Expr, String> {
        let lhs = self.condition()?;
        match self.peek() {
            Some(Tok::Rule) => {
                self.next();
                let rhs = self.rule()?;
                Ok(Expr::Rule(Box::new(lhs), Box::new(rhs)))
            }
            Some(Tok::RuleDelayed) => {
                self.next();
                let rhs = self.rule()?;
                Ok(Expr::RuleDelayed(Box::new(lhs), Box::new(rhs)))
            }
            _ => Ok(lhs),
        }
    }
    fn condition(&mut self) -> Result<Expr, String> {
        let lhs = self.equal()?;
        if self.peek() == Some(&Tok::Condition) {
            self.next();
            let rhs = self.equal()?;
            return Ok(Expr::Condition(Box::new(lhs), Box::new(rhs)));
        }
        Ok(lhs)
    }
    fn equal(&mut self) -> Result<Expr, String> {
        let lhs = self.sum()?;
        if self.peek() == Some(&Tok::Equal) {
            self.next();
            let rhs = self.sum()?;
            return Ok(Expr::Equal(Box::new(lhs), Box::new(rhs)));
        }
        Ok(lhs)
    }
    fn sum(&mut self) -> Result<Expr, String> {
        let mut terms = vec![self.product()?];
        loop {
            match self.peek() {
                Some(Tok::Plus) => {
                    self.next();
                    terms.push(self.product()?);
                }
                Some(Tok::Minus) => {
                    self.next();
                    terms.push(Expr::Neg(Box::new(self.product()?)));
                }
                _ => break,
            }
        }
        Ok(if terms.len() == 1 { terms.pop().unwrap() } else { Expr::Add(terms) })
    }
    fn starts_factor(t: Option<&Tok>) -> bool {
        matches!(
            t,
            Some(Tok::Int(_))
                | Some(Tok::Real(..))
                | Some(Tok::Str(_))
                | Some(Tok::Sym(_))
                | Some(Tok::LParen)
                | Some(Tok::LBrace)
                | Some(Tok::LAssoc)
        )
    }
    fn product(&mut self) -> Result<Expr, String> {
        let mut acc = self.unary()?;
        loop {
            match self.peek() {
                Some(Tok::Times) => {
                    self.next();
                    let rhs = self.unary()?;
                    acc = mul(acc, rhs);
                }
                Some(Tok::Slash) => {
                    self.next();
                    let rhs = self.unary()?;
                    acc = Expr::Div(Box::new(acc), Box::new(rhs));
                }
                t if Self::starts_factor(t) => {
                    let rhs = self.power()?;
                    acc = mul(acc, rhs);
                }
                _ => break,
            }
        }
        Ok(acc)
    }
    fn unary(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some(Tok::Minus) => {
                self.next();
                Ok(Expr::Neg(Box::new(self.unary()?)))
            }
            Some(Tok::Plus) => {
                self.next();
                self.unary()
            }
            _ => self.power(),
        }
    }
    fn power(&mut self) -> Result<Expr, String> {
        let base = self.postfix()?;
        if self.peek() == Some(&Tok::Caret) {
            self.next();
            let exp = self.unary_power()?;
            return Ok(Expr::Pow(Box::new(base), Box::new(exp)));
        }
        Ok(base)
    }
    fn unary_power(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some(Tok::Minus) => {
                self.next();
                Ok(Expr::Neg(Box::new(self.unary_power()?)))
            }
            _ => self.power(),
        }
    }
    fn postfix(&mut self) -> Result<Expr, String> {
        let mut e = self.atom()?;
        while self.peek() == Some(&Tok::LBrack) {
            self.next();
            let args = self.sequence(Tok::RBrack)?;
            e = Expr::Call(Box::new(e), args);
        }
        Ok(e)
    }
    fn sequence(&mut self, close: Tok) -> Result<Vec<Expr>, String> {
        let mut args = Vec::new();
        if self.peek() == Some(&close) {
            self.next();
            return Ok(args);
        }
        loop {
            args.push(self.expr()?);
            match self.next() {
                Some(Tok::Comma) => continue,
                Some(t) if t == close => break,
                other => return Err(format!("expected , or {close:?}, found {other:?}")),
            }
        }
        Ok(args)
    }
    fn atom(&mut self) -> Result<Expr, String> {
        match self.next() {
            Some(Tok::Int(d)) => Ok(Expr::Int(d)),
            Some(Tok::Real(m, e, mark)) => Ok(Expr::Real {
                mantissa: m,
                exponent: e,
                mark,
            }),
            Some(Tok::Str(s)) => Ok(Expr::Str(s)),
            Some(Tok::Sym(s)) => Ok(Expr::Sym(s)),
            Some(Tok::LParen) => {
                let e = self.expr()?;
                self.expect(Tok::RParen)?;
                Ok(e)
            }
            Some(Tok::LBrace) => Ok(Expr::List(self.sequence(Tok::RBrace)?)),
            Some(Tok::LAssoc) => Ok(Expr::Assoc(self.sequence(Tok::RAssoc)?)),
            other => Err(format!("unexpected token {other:?} at {}", self.pos - 1)),
        }
    }
}

fn mul(a: Expr, b: Expr) -> Expr {
    match a {
        Expr::Mul(mut v) => {
            v.push(b);
            Expr::Mul(v)
        }
        a => Expr::Mul(vec![a, b]),
    }
}

/// Parse one expression (the whole text).
pub fn parse(text: &str) -> Result<Expr, String> {
    let toks = tokenize(text)?;
    let mut p = Parser { toks, pos: 0 };
    let e = p.expr()?;
    if p.pos != p.toks.len() {
        return Err(format!(
            "trailing tokens after position {} of {}: {:?}",
            p.pos,
            p.toks.len(),
            &p.toks[p.pos..(p.pos + 5).min(p.toks.len())]
        ));
    }
    Ok(e)
}

impl Expr {
    /// The head name of a call with a symbol head.
    pub fn head(&self) -> Option<&str> {
        match self {
            Expr::Call(h, _) => match h.as_ref() {
                Expr::Sym(s) => Some(s),
                _ => None,
            },
            _ => None,
        }
    }

    pub fn args(&self) -> &[Expr] {
        match self {
            Expr::Call(_, a) => a,
            Expr::List(a) | Expr::Assoc(a) => a,
            _ => &[],
        }
    }

    /// Symbolica input syntax. `call` maps a call (head, arguments) to text, or `None`
    /// for the default `head(args)`; `sym` maps a symbol name.
    pub fn to_symbolica(
        &self,
        call: &dyn Fn(&Expr) -> Option<String>,
        sym: &dyn Fn(&str) -> String,
    ) -> Result<String, String> {
        let mut out = String::new();
        self.write(&mut out, call, sym)?;
        Ok(out)
    }

    fn write(
        &self,
        out: &mut String,
        call: &dyn Fn(&Expr) -> Option<String>,
        sym: &dyn Fn(&str) -> String,
    ) -> Result<(), String> {
        match self {
            Expr::Int(d) => out.push_str(d),
            Expr::Real { .. } => return Err("inexact number in an exact expression".into()),
            Expr::Str(s) => out.push_str(s),
            Expr::Sym(s) => out.push_str(&sym(s)),
            Expr::List(_) | Expr::Assoc(_) => return Err("list in an expression".into()),
            Expr::Call(_, args) => {
                if let Some(text) = call(self) {
                    out.push_str(&text);
                } else {
                    let head = self.head().ok_or("call with a non-symbol head")?;
                    match head {
                        "Sqrt" => {
                            if args.len() != 1 {
                                return Err("Sqrt with several arguments".into());
                            }
                            out.push_str("((");
                            args[0].write(out, call, sym)?;
                            out.push_str(")^(1/2))");
                        }
                        _ => {
                            out.push_str(head);
                            out.push('(');
                            for (k, a) in args.iter().enumerate() {
                                if k > 0 {
                                    out.push(',');
                                }
                                a.write(out, call, sym)?;
                            }
                            out.push(')');
                        }
                    }
                }
            }
            Expr::Add(terms) => {
                out.push('(');
                for (k, t) in terms.iter().enumerate() {
                    if k > 0 {
                        out.push('+');
                    }
                    t.write(out, call, sym)?;
                }
                out.push(')');
            }
            Expr::Mul(f) => {
                out.push('(');
                for (k, t) in f.iter().enumerate() {
                    if k > 0 {
                        out.push('*');
                    }
                    t.write(out, call, sym)?;
                }
                out.push(')');
            }
            Expr::Div(a, b) => {
                out.push_str("((");
                a.write(out, call, sym)?;
                out.push_str(")/(");
                b.write(out, call, sym)?;
                out.push_str("))");
            }
            Expr::Pow(a, b) => {
                out.push_str("((");
                a.write(out, call, sym)?;
                out.push_str(")^(");
                b.write(out, call, sym)?;
                out.push_str("))");
            }
            Expr::Neg(a) => {
                out.push_str("(-(");
                a.write(out, call, sym)?;
                out.push_str("))");
            }
            other => return Err(format!("unsupported construct in an expression: {other:?}")),
        }
        Ok(())
    }

    /// The decimal text of an inexact number (`mantissa e exponent`), or of an integer.
    pub fn number_text(&self) -> Option<String> {
        match self {
            Expr::Int(d) => Some(d.clone()),
            Expr::Real {
                mantissa, exponent, ..
            } => {
                let mut s = mantissa.clone();
                if s.ends_with('.') {
                    s.push('0');
                }
                if s.starts_with('.') {
                    s.insert(0, '0');
                }
                if *exponent != 0 {
                    let _ = write!(s, "e{exponent}");
                }
                Some(s)
            }
            Expr::Neg(a) => a.number_text().map(|t| format!("-{t}")),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_rules_and_numbers() {
        let e = parse("{SWAPMAS[\"Af\", 1, {s, t}] -> -2*SWAPMAS[\"Af\", 2, {u, s}], x -> Sqrt[4 - s]/(4*Sqrt[-s])}").unwrap();
        assert_eq!(e.args().len(), 2);
        let n = parse("-3.44`100.019 + 3.14`99.97*I").unwrap();
        assert!(matches!(n, Expr::Add(_)));
        let z = parse("0``50.41").unwrap();
        assert!(matches!(z, Expr::Real { .. }));
        let p = parse("1.0674405075437155*^-99").unwrap();
        assert_eq!(p.number_text().unwrap(), "1.0674405075437155e-99");
        let a = parse("<|pp4 -> 12/23 - (1503*1)/6888, s -> 1|>").unwrap();
        assert!(matches!(a, Expr::Assoc(_)));
        let x = parse("-x^2").unwrap();
        assert!(matches!(x, Expr::Neg(_)));
    }
}
