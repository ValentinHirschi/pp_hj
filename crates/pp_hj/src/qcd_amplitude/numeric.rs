//! The working arithmetics of the QCD evaluators (binary64, double-double and MPFR, behind
//! one trait), the shared programs that evaluate compiled expressions in any of them, and
//! the constants the scale kernels need.
//!
//! # Shared programs
//!
//! A compiled Symbolica evaluator holds its instruction list, its constants and its working
//! stack in one value, and mapping it to another arithmetic copies all three. The two-loop
//! `g g > H g` program has 1.48 million operations and 312,051 constants, so a copy per
//! thread and arithmetic costs 0.1-0.3 GB. [`SharedProgram`] keeps one immutable copy of
//! the operations (exported from the evaluator) for every thread and arithmetic, and one
//! copy of the constants per arithmetic (per MPFR precision; at most
//! [`MULTIPLE_PRECISIONS`] precisions are kept). Each evaluation borrows a working stack
//! of its arithmetic (parameters, temporaries and outputs: 52,000 values for that program)
//! from a small pool, or allocates one; at most [`IDLE_FIXED`] idle stacks per
//! fixed-precision arithmetic and [`IDLE_MULTIPLE`] per MPFR precision are kept, and none
//! above [`IDLE_BYTES`] in all per program and arithmetic. The operations are those of
//! Symbolica's evaluator, in the same order, so the results agree with it bit for bit.

use std::fmt::Debug;
use std::sync::{Arc, Mutex};

use symbolica::domains::float::{Complex, DoubleFloat, Float, FloatLike, Real, RealLike, SingleFloat};
use symbolica::domains::rational::Rational;
use symbolica::evaluate::{ExpressionEvaluator, Instruction, Slot};

use crate::{Error, Result};

/// A real arithmetic of the evaluators.
pub trait QcdReal: Real + SingleFloat + RealLike + Clone + Send + Sync + Debug + 'static {
    /// Significand bits (53, 106 or the MPFR precision).
    fn bits(&self) -> u32;
    /// An exact constant in this arithmetic (rounded).
    fn from_complex_rational(prototype: &Self, c: &Complex<Rational>) -> Complex<Self>;
    /// Parse a decimal number.
    fn parse_decimal(prototype: &Self, text: &str) -> Result<Self>;
    /// The unit roundoff.
    fn unit(&self) -> f64 {
        2f64.powi(-(self.bits() as i32))
    }
    /// `x` in this arithmetic (rounded).
    fn from_float(prototype: &Self, x: &Float) -> Self;
    /// The workspaces of this arithmetic in `program`.
    fn workspaces(program: &SharedProgram) -> &Mutex<Vec<Arc<Workspace<Self>>>>;
}

/// Idle working stacks kept per fixed-precision arithmetic (binary64, double-double) and
/// program.
pub const IDLE_FIXED: usize = 16;
/// Idle working stacks kept per MPFR precision and program.
pub const IDLE_MULTIPLE: usize = 4;
/// Largest total size of the idle working stacks of one program and arithmetic (bytes).
pub const IDLE_BYTES: usize = 64 << 20;
/// MPFR precisions whose constants a program keeps (the least recently added is dropped).
pub const MULTIPLE_PRECISIONS: usize = 4;

/// Operand flag: an index into the constants rather than the working stack.
const CONSTANT: u32 = 1 << 31;

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
enum Kind {
    Add,
    Mul,
    Pow,
    Assign,
}

/// One operation: `out = op(args[start..start + len])`; for `Pow` the base is the operand
/// `start` and the exponent `exponents[len]`; for `Assign` the source is the operand
/// `start`. Operands with the [`CONSTANT`] flag index the constants.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
struct Op {
    kind: Kind,
    out: u32,
    start: u32,
    len: u32,
}

/// The instruction list of a compiled evaluator in a compact, immutable form, with its
/// exact constants. Working-stack layout: parameters, temporaries, outputs. It serialises
/// with serde (the on-disk cache stores it, [`super::evaluator_cache`]); a deserialised
/// program must pass [`Program::validate`].
#[derive(Debug, serde::Serialize, serde::Deserialize)]
pub struct Program {
    params: usize,
    constants: Vec<Complex<Rational>>,
    temporaries: usize,
    outputs: usize,
    ops: Vec<Op>,
    args: Vec<u32>,
    exponents: Vec<i64>,
}

#[inline(always)]
fn operand<'a, V>(stack: &'a [V], constants: &'a [V], x: u32) -> &'a V {
    if x & CONSTANT != 0 {
        &constants[(x & !CONSTANT) as usize]
    } else {
        &stack[x as usize]
    }
}

impl Program {
    /// The program of a compiled evaluator.
    ///
    /// # Errors
    /// [`Error::Unsupported`] for evaluators with function calls, branches or registered
    /// constants (the QCD expressions are polynomials in their parameters and inverses).
    pub fn new(template: &ExpressionEvaluator<Complex<Rational>>) -> Result<Program> {
        let exported = template.export_instructions();
        if !exported.constant_functions.is_empty() || !exported.sub_evaluators.is_empty() {
            return Err(Error::Unsupported("a compiled QCD expression calls functions".into()));
        }
        let params = exported.input_count;
        let n_const = exported.constants.len();
        let temporaries = exported.temporary_count;
        let outputs = exported.output_count;
        if params + temporaries + outputs >= CONSTANT as usize || n_const >= CONSTANT as usize {
            return Err(Error::Unsupported("compiled QCD expression too large".into()));
        }
        let slot = |s: &Slot| -> Result<u32> {
            let index = match *s {
                Slot::Param(i) if i < params => i as u32,
                Slot::Const(i) if i < n_const => CONSTANT | i as u32,
                Slot::Temp(i) if i < temporaries => (params + i) as u32,
                Slot::Out(i) if i < outputs => (params + temporaries + i) as u32,
                _ => return Err(Error::Unsupported(format!("compiled QCD expression with slot {s} out of range"))),
            };
            Ok(index)
        };
        let target = |s: &Slot| -> Result<u32> {
            let index = slot(s)?;
            if index & CONSTANT != 0 || (index as usize) < params {
                return Err(Error::Unsupported(format!("compiled QCD expression writes to {s}")));
            }
            Ok(index)
        };
        let mut ops = Vec::with_capacity(exported.instructions.len());
        let mut args: Vec<u32> = Vec::new();
        let mut exponents = Vec::new();
        for instruction in &exported.instructions {
            let op = match instruction {
                Instruction::Add(o, a, _) | Instruction::Mul(o, a, _) => {
                    if a.is_empty() {
                        return Err(Error::Unsupported("compiled QCD expression with an empty operation".into()));
                    }
                    let start = args.len() as u32;
                    for x in a {
                        args.push(slot(x)?);
                    }
                    if args.len() >= u32::MAX as usize {
                        return Err(Error::Unsupported("compiled QCD expression too large".into()));
                    }
                    Op {
                        kind: if matches!(instruction, Instruction::Add(..)) { Kind::Add } else { Kind::Mul },
                        out: target(o)?,
                        start,
                        len: a.len() as u32,
                    }
                }
                Instruction::Pow(o, b, e, _) => {
                    exponents.push(*e);
                    Op {
                        kind: Kind::Pow,
                        out: target(o)?,
                        start: slot(b)?,
                        len: (exponents.len() - 1) as u32,
                    }
                }
                Instruction::Assign(o, v) => Op {
                    kind: Kind::Assign,
                    out: target(o)?,
                    start: slot(v)?,
                    len: 0,
                },
                other => {
                    return Err(Error::Unsupported(format!(
                        "compiled QCD expression with an unsupported instruction ({other})"
                    )));
                }
            };
            ops.push(op);
        }
        Ok(Program {
            params,
            constants: exported.constants,
            temporaries,
            outputs,
            ops,
            args,
            exponents,
        })
    }

    /// Check that every operand and target lies inside the working stack or the constants
    /// (for a deserialised program).
    ///
    /// # Errors
    /// [`Error::Unsupported`] for a malformed program.
    pub fn validate(&self) -> Result<()> {
        let size = self.stack_size();
        let bad = || Error::Unsupported("malformed QCD program".into());
        if size >= CONSTANT as usize || self.constants.len() >= CONSTANT as usize || self.params == 0 {
            return Err(bad());
        }
        let operand_ok = |x: u32| {
            if x & CONSTANT != 0 {
                ((x & !CONSTANT) as usize) < self.constants.len()
            } else {
                (x as usize) < size
            }
        };
        if !self.args.iter().all(|&x| operand_ok(x)) {
            return Err(bad());
        }
        for op in &self.ops {
            if (op.out as usize) < self.params || (op.out as usize) >= size {
                return Err(bad());
            }
            let ok = match op.kind {
                Kind::Add | Kind::Mul => {
                    op.len > 0 && (op.start as usize).checked_add(op.len as usize).is_some_and(|end| end <= self.args.len())
                }
                Kind::Pow => operand_ok(op.start) && (op.len as usize) < self.exponents.len(),
                Kind::Assign => operand_ok(op.start),
            };
            if !ok {
                return Err(bad());
            }
        }
        Ok(())
    }

    /// Size of a working stack (values): parameters, temporaries and outputs.
    pub fn stack_size(&self) -> usize {
        self.params + self.temporaries + self.outputs
    }

    /// Number of parameters.
    pub fn params(&self) -> usize {
        self.params
    }

    /// Number of outputs.
    pub fn outputs(&self) -> usize {
        self.outputs
    }

    /// Number of constants.
    pub fn constants(&self) -> usize {
        self.constants.len()
    }

    /// Number of operations and of operands.
    pub fn size(&self) -> (usize, usize) {
        (self.ops.len(), self.args.len())
    }

    /// Bytes held by the program (operations, operands and exact constants).
    pub fn bytes(&self) -> usize {
        self.ops.len() * std::mem::size_of::<Op>()
            + self.args.len() * 4
            + self.exponents.len() * 8
            + self.constants.len() * std::mem::size_of::<Complex<Rational>>()
    }

    /// The constants in the arithmetic of `prototype`.
    fn constants_in<T: QcdReal>(&self, prototype: &T) -> Vec<Complex<T>> {
        self.constants.iter().map(|c| T::from_complex_rational(prototype, c)).collect()
    }

    /// Evaluate once on fresh constants and a fresh working stack (no pooling).
    ///
    /// # Panics
    /// If `params` has not the program's number of parameters.
    pub fn evaluate_once<T: QcdReal>(&self, prototype: &T, params: &[Complex<T>]) -> Vec<Complex<T>> {
        assert_eq!(params.len(), self.params, "number of parameters of a QCD program");
        let zero = Complex::new(prototype.zero(), prototype.zero());
        let constants = self.constants_in(prototype);
        let mut stack: Vec<Complex<T>> = params.to_vec();
        stack.resize(self.stack_size(), zero);
        self.run(&mut stack, &constants);
        stack.split_off(self.params + self.temporaries)
    }

    /// Run the operations on `stack` (parameters in place) with `constants`.
    fn run<V: FloatLike>(&self, stack: &mut [V], constants: &[V]) {
        let mut tmp = stack[0].clone();
        for op in &self.ops {
            match op.kind {
                Kind::Add => {
                    let a = &self.args[op.start as usize..(op.start + op.len) as usize];
                    tmp.set_from(operand(stack, constants, a[0]));
                    for &x in &a[1..] {
                        tmp += operand(stack, constants, x);
                    }
                    std::mem::swap(&mut stack[op.out as usize], &mut tmp);
                }
                Kind::Mul => {
                    let a = &self.args[op.start as usize..(op.start + op.len) as usize];
                    tmp.set_from(operand(stack, constants, a[0]));
                    for &x in &a[1..] {
                        tmp *= operand(stack, constants, x);
                    }
                    std::mem::swap(&mut stack[op.out as usize], &mut tmp);
                }
                Kind::Pow => {
                    let e = self.exponents[op.len as usize];
                    let b = operand(stack, constants, op.start);
                    let v = if e == -1 {
                        b.inv()
                    } else if e >= 0 {
                        b.pow(e as u64)
                    } else {
                        b.pow(e.unsigned_abs()).inv()
                    };
                    stack[op.out as usize] = v;
                }
                Kind::Assign => {
                    tmp.set_from(operand(stack, constants, op.start));
                    stack[op.out as usize].set_from(&tmp);
                }
            }
        }
    }
}

/// The constants and idle working stacks of one arithmetic (one MPFR precision) of a
/// [`SharedProgram`].
pub struct Workspace<T: QcdReal> {
    bits: u32,
    constants: Vec<Complex<T>>,
    idle: Mutex<Vec<Vec<Complex<T>>>>,
}

/// A compiled program shared by every thread and arithmetic; see the module
/// documentation.
pub struct SharedProgram {
    program: Program,
    binary64: Mutex<Vec<Arc<Workspace<f64>>>>,
    double: Mutex<Vec<Arc<Workspace<DoubleFloat>>>>,
    multiple: Mutex<Vec<Arc<Workspace<Float>>>>,
}

impl SharedProgram {
    pub fn new(program: Program) -> Self {
        Self {
            program,
            binary64: Mutex::new(Vec::new()),
            double: Mutex::new(Vec::new()),
            multiple: Mutex::new(Vec::new()),
        }
    }

    pub fn program(&self) -> &Program {
        &self.program
    }

    pub fn outputs(&self) -> usize {
        self.program.outputs
    }

    fn workspace<T: QcdReal>(&self, prototype: &T) -> Arc<Workspace<T>> {
        let bits = prototype.bits();
        let mut list = T::workspaces(self).lock().unwrap_or_else(|e| e.into_inner());
        if let Some(w) = list.iter().find(|w| w.bits == bits) {
            return w.clone();
        }
        let w = Arc::new(Workspace {
            bits,
            constants: self.program.constants_in(prototype),
            idle: Mutex::new(Vec::new()),
        });
        if list.len() >= MULTIPLE_PRECISIONS {
            list.remove(0);
        }
        list.push(w.clone());
        w
    }

    /// Evaluate all outputs at `params` in the arithmetic of `prototype`.
    ///
    /// # Panics
    /// If `params` has not the program's number of parameters.
    pub fn evaluate<T: QcdReal>(&self, prototype: &T, params: &[Complex<T>]) -> Vec<Complex<T>> {
        let p = &self.program;
        assert_eq!(params.len(), p.params, "number of parameters of a QCD program");
        let workspace = self.workspace(prototype);
        let found = workspace.idle.lock().unwrap_or_else(|e| e.into_inner()).pop();
        let mut stack = found.unwrap_or_else(|| vec![Complex::new(prototype.zero(), prototype.zero()); p.stack_size()]);
        for (slot, value) in stack.iter_mut().zip(params) {
            slot.set_from(value);
        }
        p.run(&mut stack, &workspace.constants);
        let out = stack[p.params + p.temporaries..].to_vec();
        // keep a few idle stacks (bounded in number and bytes)
        let limit = if prototype.bits() > 106 { IDLE_MULTIPLE } else { IDLE_FIXED };
        let bytes = stack_bytes(&stack);
        let mut idle = workspace.idle.lock().unwrap_or_else(|e| e.into_inner());
        if idle.len() < limit && (idle.len() + 1) * bytes <= IDLE_BYTES {
            idle.push(stack);
        }
        out
    }

    /// Drop the idle working stacks and the MPFR constants (they are rebuilt on demand).
    pub fn release(&self) {
        for w in self.binary64.lock().unwrap_or_else(|e| e.into_inner()).iter() {
            w.idle.lock().unwrap_or_else(|e| e.into_inner()).clear();
        }
        for w in self.double.lock().unwrap_or_else(|e| e.into_inner()).iter() {
            w.idle.lock().unwrap_or_else(|e| e.into_inner()).clear();
        }
        self.multiple.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }
}

/// Approximate bytes of a working stack.
fn stack_bytes<T: QcdReal>(stack: &[Complex<T>]) -> usize {
    let limbs = stack.first().map_or(0, |z| {
        let bits = z.re.bits();
        if bits > 106 { 2 * (bits as usize).div_ceil(64) * 8 } else { 0 }
    });
    stack.len() * (std::mem::size_of::<Complex<T>>() + limbs)
}

impl QcdReal for f64 {
    fn bits(&self) -> u32 {
        53
    }
    fn from_complex_rational(_prototype: &Self, c: &Complex<Rational>) -> Complex<Self> {
        Complex::new(c.re.to_f64(), c.im.to_f64())
    }
    fn workspaces(program: &SharedProgram) -> &Mutex<Vec<Arc<Workspace<Self>>>> {
        &program.binary64
    }
    fn from_float(_prototype: &Self, x: &Float) -> Self {
        // a master integral taken to binary64: its parts can be short after cancellation
        crate::binary64::nearest_f64(x)
    }
    fn parse_decimal(_prototype: &Self, text: &str) -> Result<Self> {
        text.trim()
            .parse::<f64>()
            .map_err(|_| Error::InvalidInput(format!("'{text}' is not a number")))
    }
}

impl QcdReal for DoubleFloat {
    fn bits(&self) -> u32 {
        106
    }
    fn from_complex_rational(_prototype: &Self, c: &Complex<Rational>) -> Complex<Self> {
        Complex::new(DoubleFloat::from(&c.re), DoubleFloat::from(&c.im))
    }
    fn workspaces(program: &SharedProgram) -> &Mutex<Vec<Arc<Workspace<Self>>>> {
        &program.double
    }
    fn from_float(_prototype: &Self, x: &Float) -> Self {
        x.to_double_float()
    }
    fn parse_decimal(_prototype: &Self, text: &str) -> Result<Self> {
        Ok(Float::parse(text.trim(), Some(240))
            .map_err(|e| Error::InvalidInput(format!("'{text}': {e}")))?
            .to_double_float())
    }
}

impl QcdReal for Float {
    fn bits(&self) -> u32 {
        self.prec()
    }
    fn from_complex_rational(prototype: &Self, c: &Complex<Rational>) -> Complex<Self> {
        let bits = prototype.prec();
        Complex::new(c.re.to_multi_prec_float(bits), c.im.to_multi_prec_float(bits))
    }
    fn workspaces(program: &SharedProgram) -> &Mutex<Vec<Arc<Workspace<Self>>>> {
        &program.multiple
    }
    fn from_float(prototype: &Self, x: &Float) -> Self {
        let mut y = x.clone();
        y.set_prec(prototype.prec());
        y
    }
    fn parse_decimal(prototype: &Self, text: &str) -> Result<Self> {
        Float::parse(text.trim(), Some(prototype.prec()))
            .map_err(|e| Error::InvalidInput(format!("'{text}': {e}")))
    }
}

/// Whether both parts of `z` are finite.
pub fn is_finite<T: QcdReal>(z: &Complex<T>) -> bool {
    z.re.to_f64().is_finite() && z.im.to_f64().is_finite()
}

/// The larger of `a` and `b`, NaN if either is NaN (unlike [`f64::max`]).
pub fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

/// `x` as a complex number of the arithmetic of `p`.
pub fn real<T: QcdReal>(p: &T, x: &Rational) -> Complex<T> {
    Complex::new(p.from_rational(x), p.zero())
}

/// The principal square root of the real number `x`.
pub fn principal_sqrt<T: QcdReal>(p: &T, x: &Rational) -> Complex<T> {
    if x.is_negative() {
        Complex::new(p.zero(), p.from_rational(&-x.clone()).sqrt())
    } else {
        Complex::new(p.from_rational(x).sqrt(), p.zero())
    }
}

/// `z * i^k`.
pub fn times_i_power<T: QcdReal>(z: &Complex<T>, k: u8) -> Complex<T> {
    match k % 4 {
        0 => z.clone(),
        1 => Complex::new(-z.im.clone(), z.re.clone()),
        2 => Complex::new(-z.re.clone(), -z.im.clone()),
        _ => Complex::new(z.im.clone(), -z.re.clone()),
    }
}

/// `|z|` as `f64`.
pub fn magnitude<T: QcdReal>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// `zeta(n)` for `n >= 2`, by Borwein's alternating-series algorithm, accurate to the
/// precision of `p`.
pub fn zeta<T: QcdReal>(p: &T, n: u32) -> T {
    assert!(n >= 2);
    // eta(n) = (1 - 2^(1-n)) zeta(n); Borwein (2000), algorithm 2: error <= 3 (3+sqrt 8)^-m.
    let digits = f64::from(p.bits()) * std::f64::consts::LOG10_2 + 5.0;
    let m = (digits / (3.0 + 8f64.sqrt()).log10()).ceil() as usize + 2;
    // d_k = m sum_{i=0}^k (m+i-1)! 4^i / ((m-i)! (2i)!), exact integers
    let mut d = Vec::with_capacity(m + 1);
    let mut acc = Rational::zero();
    let mut term = Rational::from(1u64); // i = 0: (m-1)!/m! * m = 1 after the factor m
    // term_i = m (m+i-1)! 4^i / ((m-i)! (2i)!)
    for i in 0..=m {
        if i > 0 {
            // term_i / term_{i-1} = (m+i-1) 4 (m-i+1) / ((2i)(2i-1))
            let num = Rational::from(((m + i - 1) * 4 * (m - i + 1)) as u64);
            let den = Rational::from(((2 * i) * (2 * i - 1)) as u64);
            term = &(&term * &num) / &den;
        }
        acc = &acc + &term;
        d.push(acc.clone());
    }
    let dm = d[m].clone();
    let mut sum = p.zero();
    for k in 0..m {
        let weight = &(&d[k] - &dm) / &dm;
        let mut x = p.from_rational(&weight) / p.from_i64((k + 1) as i64).pow(u64::from(n));
        if k % 2 == 1 {
            x = -x;
        }
        sum += &x;
    }
    // eta = -sum
    let eta = -sum;
    let factor = p.one() - p.one() / p.from_i64(2).pow(u64::from(n - 1));
    eta / factor
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::FloatLike;

    #[test]
    fn zeta_values() {
        let z3 = zeta(&0.0f64, 3);
        assert!((z3 - 1.2020569031595942).abs() < 1e-15, "{z3}");
        assert!((zeta(&0.0f64, 2) - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-15);
        assert!((zeta(&0.0f64, 5) - 1.0369277551433699).abs() < 1e-15);
        let p = Float::new(400);
        let z3 = zeta(&p, 3);
        let reference = Float::parse(
            "1.2020569031595942853997381615114499907649862923404988817922715553418382057863130901864558736093352581",
            Some(400),
        )
        .unwrap();
        let diff = (z3 - reference).to_f64().abs();
        assert!(diff < 1e-95, "{diff}");
        let z2 = zeta(&p, 2);
        let pi = p.pi();
        let d2 = (z2 - pi.clone() * pi / p.from_i64(6)).to_f64().abs();
        assert!(d2 < 1e-110, "{d2}");
    }

    /// The shared program reproduces Symbolica's evaluator bit for bit in every
    /// arithmetic, from several threads.
    #[test]
    fn shared_program_matches_the_evaluator() {
        use symbolica::atom::{Atom, AtomCore};
        let parse = |t: &str| Atom::parse(t, "pp_hj_numeric_test".to_owned(), Default::default()).unwrap();
        let exprs = [
            parse("x^2*y + 3/7*x*y^3 - 5/(x + y) + 2*𝑖*x/y^2"),
            parse("(x + 1/3)^3 - y^-2 + 17/11"),
            parse("x"),
            parse("12/5"),
        ];
        let params = [parse("x"), parse("y")];
        let template = Atom::evaluator_multiple(&exprs, &params).horner_iterations(1).build().unwrap();
        let shared = Arc::new(SharedProgram::new(Program::new(&template).unwrap()));
        let x = (Complex::new(0.7f64, -0.2), Complex::new(-1.3f64, 0.4));
        // binary64
        let mut e64 = template.clone().map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
        let mut want = vec![Complex::new(0.0, 0.0); exprs.len()];
        e64.evaluate(&[x.0, x.1], &mut want);
        let threads: Vec<_> = (0..4)
            .map(|_| {
                let shared = shared.clone();
                std::thread::spawn(move || (0..3).map(|_| shared.evaluate(&0.0f64, &[x.0, x.1])).collect::<Vec<_>>())
            })
            .collect();
        for t in threads {
            for got in t.join().unwrap() {
                for (a, b) in got.iter().zip(&want) {
                    assert_eq!((a.re.to_bits(), a.im.to_bits()), (b.re.to_bits(), b.im.to_bits()));
                }
            }
        }
        // double-double
        let pdd = DoubleFloat::from(0.0);
        let mut edd = template.clone().map_coeff(&|c| Complex::new(DoubleFloat::from(&c.re), DoubleFloat::from(&c.im)));
        let pd = [Complex::new(DoubleFloat::from(x.0.re), DoubleFloat::from(x.0.im)), Complex::new(DoubleFloat::from(x.1.re), DoubleFloat::from(x.1.im))];
        let mut want = vec![Complex::new(pdd, pdd); exprs.len()];
        edd.evaluate(&pd, &mut want);
        let got = shared.evaluate(&pdd, &pd);
        assert_eq!(format!("{got:?}"), format!("{want:?}"));
        // MPFR
        let p = Float::new(300);
        let mut emp = template.clone().map_coeff_with_prec(
            &|c| Complex::new(c.re.to_multi_prec_float(300), c.im.to_multi_prec_float(300)),
            300,
        );
        let pm = [
            Complex::new(Float::with_val(300, x.0.re), Float::with_val(300, x.0.im)),
            Complex::new(Float::with_val(300, x.1.re), Float::with_val(300, x.1.im)),
        ];
        let mut want = vec![Complex::new(p.zero(), p.zero()); exprs.len()];
        emp.evaluate(&pm, &mut want);
        for _ in 0..2 {
            let got = shared.evaluate(&p, &pm);
            assert_eq!(format!("{got:?}"), format!("{want:?}"));
        }
        let once = shared.program().evaluate_once(&p, &pm);
        assert_eq!(format!("{once:?}"), format!("{want:?}"));
        shared.release();
    }

    #[test]
    fn principal_roots_and_phases() {
        let r = principal_sqrt(&0.0f64, &Rational::from(-4));
        assert_eq!((r.re, r.im), (0.0, 2.0));
        let z = Complex::new(1.0f64, 2.0);
        let w = times_i_power(&z, 1);
        assert_eq!((w.re, w.im), (-2.0, 1.0));
    }
}
