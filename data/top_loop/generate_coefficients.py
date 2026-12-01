#!/usr/bin/env python3
"""Generate crates/pp_hj/src/top_loop/coefficients.rs from FFlist_HJ1L.txt.

FFlist_HJ1L.txt holds the four finite-top one-loop form factors of g g -> H g of the old
higgsew plugin (its ComputationFormFacGGHGLOQCD/.../HJ1L/FFlist_HJ1L.txt, converted textually to
the plain syntax below), one form factor per line, in s = s/mt^2, t = t/mt^2, b = mH^2/mt^2, as
a linear combination of the canonical master integrals canMI(k, epsilon order, x, y, z) with
algebraic coefficients. The syntax is that of Symbolica's parser (and of sympy once ^ is read
as **): integers, the symbols s, t, b and ieps (the i0 of the square roots), + - * / ^,
parentheses, sqrt(...) and canMI(k, o, x, y, z), whose last three arguments are the crossing of
the master's invariants: (s, t, b), (s, -s - t + b, b), (-s - t + b, t, b) or (t, s, b).

This script (sympy) rewrites every canonical master, together with the square roots that
accompany it in the file, as a branch-free scalar function with internal mass 1:

    canMI(1, 0)                                             = 1
    sqrt(4 - ieps - x) sqrt(-x) canMI(2|3|4, 1)(x)          = x (B(x) - 2),  B(x) = B0fin(x) - B0fin(0)
    canMI(5|6, 2)(x)                                        = x C0(0, 0, x)                 =: T1(x)
    canMI(7|8, 2)(x)                                        = (b - x) C0(0, x, b)           =: T2(x)
    sqrt(-x) sqrt(-y) canMI(9, 2)(x, y) / sqrt(x y - 4 (x + y - b))  = -x y D0(0, 0, 0, b; x, y)  =: -D(x, y)

(the right-hand sides are checked numerically against the old boundary files by the crate's
tests), collects the coefficient of each function, checks that it is a rational function and
that the bubble coefficients of each form factor add up to zero (so that B(x) - 2 may be
replaced by B(x)), and writes the coefficients as polynomials in

    b = mH^2/mt^2,  T = -t/mt^2,  U = -u/mt^2      (all non-negative in the physical region)

over products of the linear forms s = b + T + U, T, U, b + T, b + U, T + U. In these variables
no denominator is formed by a cancelling subtraction, and the positive and negative monomials of
a numerator give a running bound on its rounding error.

Order of the scalar functions (index `function` of the generated table):
    1, B(s), B(t), B(u), B(b), T1(s), T1(t), T1(u), T2(s), T2(t), T2(u), D(s,t), D(s,u), D(t,u).

Usage: generate_coefficients.py FFlist_HJ1L.txt coefficients.rs
"""
import re
import sys

import sympy as sp

s, t, b, ieps = sp.symbols("s t b ieps")
B, T, U = sp.symbols("b T U")

CROSSINGS = {
    "s, t, b": "st",
    "s, -s - t + b, b": "su",
    "-s - t + b, t, b": "ut",
    "t, s, b": "ts",
}
INVARIANT = {"s": s, "t": t, "u": b - s - t, "b": b}

# Order of the scalar functions in the generated table.
FUNCTIONS = [
    "one",
    "B_s", "B_t", "B_u", "B_b",
    "T1_s", "T1_t", "T1_u",
    "T2_s", "T2_t", "T2_u",
    "D_st", "D_su", "D_tu",
]
# Linear forms of the denominators, in (b, T, U).
FACTORS = [("s", B + T + U), ("T", T), ("U", U), ("b+T", B + T), ("b+U", B + U), ("T+U", T + U)]


def load(path):
    lines = [line.strip() for line in open(path) if line.strip()]
    assert len(lines) == 4, f"{path}: expected four form factors, one per line"
    masters = {}

    def master(m):
        name = f"M{m.group(1)}_{m.group(2)}_{CROSSINGS[m.group(3)]}"
        masters[name] = (int(m.group(1)), int(m.group(2)), CROSSINGS[m.group(3)])
        return name

    texts = []
    for line in lines:
        text = re.sub(r"canMI\((\d+), (\d+), ([^()]*)\)", master, line)
        assert "canMI" not in text
        assert set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text)) <= set(masters) | {"s", "t", "b", "ieps", "sqrt"}
        texts.append(text.replace("^", "**"))
    names = {name: sp.Symbol(name) for name in masters}
    names.update({"s": s, "t": t, "b": b, "ieps": ieps, "sqrt": sp.sqrt})
    exprs = sp.sympify("[" + ", ".join(texts) + "]", locals=names)
    assert len(exprs) == 4
    return list(exprs), masters


def name_of(x):
    x = sp.expand(x)
    for name, value in INVARIANT.items():
        if x == sp.expand(value):
            return name
    raise ValueError(x)


def canonical_roots(expr):
    return expr.replace(
        lambda e: e.is_Pow and e.exp.is_Rational and e.exp.q == 2,
        lambda e: sp.Pow(sp.expand(e.base), e.exp),
    )


def reduce(path):
    exprs, masters = load(path)
    subs = {}
    for name, (k, order, tag) in masters.items():
        x, y = INVARIANT[tag[0]], INVARIANT[tag[1]]
        sym = sp.Symbol(name)
        if k == 1:
            assert order == 0
            subs[sym] = sp.Integer(1)
        elif k in (2, 3, 4):
            assert order == 1
            v = {2: x, 3: y, 4: b}[k]
            f = sp.Symbol("B_" + name_of(v))
            subs[sym] = v * (f - 2) / (sp.sqrt(sp.expand(4 - ieps - v)) * sp.sqrt(sp.expand(-v)))
        elif k in (5, 6):
            assert order == 2
            subs[sym] = sp.Symbol("T1_" + name_of({6: x, 5: y}[k]))
        elif k in (7, 8):
            assert order == 2
            subs[sym] = sp.Symbol("T2_" + name_of({8: x, 7: y}[k]))
        elif k == 9:
            assert order == 2
            f = sp.Symbol("D_" + "".join(sorted([name_of(x), name_of(y)])))
            r = sp.expand(x * y - 4 * (x + y - b))
            subs[sym] = -f * sp.sqrt(r) / (sp.sqrt(sp.expand(-x)) * sp.sqrt(sp.expand(-y)))
        else:
            raise ValueError(name)
    table = []
    for e in exprs:
        e = sp.expand(canonical_roots(e).xreplace(subs))
        coeffs = {}
        rest = e
        for fname in FUNCTIONS[1:]:
            f = sp.Symbol(fname)
            c = e.coeff(f, 1)
            rest -= c * f
            coeffs[fname] = sp.cancel(sp.together(c))
        coeffs["one"] = sp.cancel(sp.together(sp.expand(rest)))
        for fname, c in coeffs.items():
            assert all(str(x) in ("s", "t", "b") for x in c.free_symbols), (fname, c.free_symbols)
            assert not [a for a in c.atoms(sp.Pow) if a.exp.is_Rational and a.exp.q != 1], fname
        # UV finiteness: the bubble coefficients add up to zero.
        assert sp.cancel(sum(coeffs["B_" + x] for x in "stub")) == 0
        table.append(coeffs)
    return table


def decompose(c):
    """c(s, t, b) -> (integer monomials {(i, j, k): a} of b^i T^j U^k, factor exponents)."""
    c = sp.cancel(c.subs({s: B + T + U, t: -T}, simultaneous=True))
    if c == 0:
        return None
    num, den = sp.fraction(sp.factor(c))
    den = sp.Poly(sp.expand(den), B, T, U)
    exponents = []
    for _, factor in FACTORS:
        fp = sp.Poly(factor, B, T, U)
        e = 0
        while True:
            q, r = sp.div(den, fp)
            if not r.is_zero:
                break
            den, e = q, e + 1
        exponents.append(e)
    assert den.total_degree() == 0, den
    divisor = sp.Integer(den.as_expr())
    num = sp.Poly(sp.expand(num), B, T, U)
    monomials = {m: sp.Integer(a) for m, a in num.terms()}
    if divisor < 0:
        divisor, monomials = -divisor, {m: -a for m, a in monomials.items()}
    assert all((a / divisor).is_Integer for a in monomials.values())
    return {m: a / divisor for m, a in monomials.items()}, exponents


def main():
    table = reduce(sys.argv[1])
    out = []
    out.append("// Generated by data/top_loop/generate_coefficients.py from data/top_loop/FFlist_HJ1L.txt.")
    out.append("// Do not edit by hand: change the generator and run it again.")
    out.append("")
    out.append("use super::Coefficient;")
    out.append("")
    monomial_rows = []
    entries = []
    max_degree = 0
    max_coeff = 0
    signs = {"definite": 0, "mixed": 0}
    for i, coeffs in enumerate(table):
        for j, fname in enumerate(FUNCTIONS):
            d = decompose(coeffs[fname])
            if d is None:
                continue
            monomials, exponents = d
            start = len(monomial_rows)
            for (eb, et, eu), a in sorted(monomials.items(), reverse=True):
                monomial_rows.append(f"    ({int(a)}, {eb}, {et}, {eu}),")
                max_degree = max(max_degree, eb, et, eu)
                max_coeff = max(max_coeff, abs(int(a)))
            vals = set(sp.sign(a) for a in monomials.values())
            signs["definite" if len(vals) == 1 else "mixed"] += 1
            entries.append(
                f"    Coefficient {{ form_factor: {i}, function: {j}, monomials: ({start}, {len(monomial_rows)}), "
                f"powers: {exponents} }}, // F{i + 1}, {fname}"
            )
    out.append("/// Number of scalar functions a form factor is expanded on.")
    out.append(f"pub(super) const FUNCTIONS: usize = {len(FUNCTIONS)};")
    out.append("")
    out.append("/// Highest power of `b`, `T` or `U` in a numerator.")
    out.append(f"pub(super) const MAX_DEGREE: usize = {max_degree};")
    out.append("")
    out.append("/// Numerator monomials `(a, i, j, k)` standing for `a b^i T^j U^k`.")
    out.append("#[rustfmt::skip]")
    out.append(f"pub(super) static MONOMIALS: [(i32, u8, u8, u8); {len(monomial_rows)}] = [")
    out.extend(monomial_rows)
    out.append("];")
    out.append("")
    out.append("/// The non-vanishing coefficients, grouped by form factor. `powers` are the exponents of")
    out.append("/// `s = b + T + U`, `T`, `U`, `b + T`, `b + U` and `T + U` in the denominator.")
    out.append("#[rustfmt::skip]")
    out.append(f"pub(super) static COEFFICIENTS: [Coefficient; {len(entries)}] = [")
    out.extend(entries)
    out.append("];")
    open(sys.argv[2], "w").write("\n".join(out) + "\n")
    assert max_coeff < 2**31
    print(
        f"coefficients {len(entries)} monomials {len(monomial_rows)} max degree {max_degree} "
        f"max |a| {max_coeff} sign-definite numerators {signs['definite']} mixed {signs['mixed']}"
    )


if __name__ == "__main__":
    main()
