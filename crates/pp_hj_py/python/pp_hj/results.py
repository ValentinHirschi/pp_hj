"""Result objects of pp_hj's calls, with rich displays.

Every result is a ``dict`` with the keys the calls always returned, plus the context of
the call in ``.meta`` (the points ``s``, ``t``, ``u``, the process, the seconds the call
took, the one-time set-up stages it finished on the way: ``.setup``) and an HTML display that
marimo and Jupyter pick up (``_repr_html_``, ``_mime_``):

* ``Values``: ``evaluate(...)``, ``{term: values}``;
* ``Evaluation``: ``evaluate(..., detailed=True)``: values ± error estimates and the
  precision target met or missed at every point, failures named;
* ``FormFactors``: ``form_factors`` and ``qcd_form_factors`` (one order in eps, or the
  finite remainder);
* ``PoleCheck``: ``qcd_pole_check``, the infrared poles against Catani's prediction;
* ``LaurentSeries``: ``pp_hj.laurent(...)``, the eps expansion of a two-loop piece with its
  pole check;
* ``Inputs``: ``Calculator.inputs()``;
* ``Results``: several results grouped by subprocess (``Results([...])``).

``print`` and ``repr`` show the plain dicts as before; ``.to_text()`` gives a short text
table for terminals.
"""

from __future__ import annotations

import math

import numpy as np

from . import _html as H
from .progress import notable

__all__ = [
    "Evaluation",
    "FormFactors",
    "Inputs",
    "LaurentSeries",
    "PoleCheck",
    "Results",
    "Values",
    "laurent",
]


class _Result(dict):
    """A dict with the context of its call (``meta``) and an HTML display."""

    def __init__(self, data=(), **meta):
        super().__init__(data)
        self.meta = meta

    # the context ---------------------------------------------------------------------
    @property
    def s(self):
        """``s`` of the points in GeV^2 (None where the call had no valid points)."""
        return self.meta.get("s")

    @property
    def t(self):
        """``t = (p1 - p4)^2`` of the points in GeV^2."""
        return self.meta.get("t")

    @property
    def u(self):
        """``u`` of the points in GeV^2."""
        return self.meta.get("u")

    @property
    def process(self) -> str | None:
        """The subprocess of the call."""
        return self.meta.get("process")

    @property
    def seconds(self) -> float | None:
        """Wall-clock seconds of the call."""
        return self.meta.get("seconds")

    @property
    def setup(self) -> list[dict]:
        """The set-up stages the call finished on its way, each a dict as in
        ``pp_hj.progress.setup_log()``: one-time constructions (compiled coefficient
        functions, an electroweak engine, a transport kernel) that the first call that needs
        them makes. Their seconds are part of ``seconds``; a later call does not pay them,
        nor does a call of another calculator for what the process keeps (``kept``)."""
        return list(self.meta.get("setup") or [])

    @property
    def sqrt_s(self):
        """``sqrt(s)`` of the points in GeV."""
        return None if self.s is None else np.sqrt(self.s)

    @property
    def z(self):
        """``z = -t / (s - mH^2)`` of the points (the scattering angle's variable)."""
        mh = self.meta.get("mh")
        if self.s is None or mh is None:
            return None
        return -self.t / (self.s - mh * mh)

    # the displays --------------------------------------------------------------------
    def _body(self) -> str:  # pragma: no cover - overridden
        return ""

    def _repr_html_(self) -> str:
        return H.page(self._body())

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())

    def to_text(self) -> str:  # pragma: no cover - overridden
        return dict.__repr__(self)

    def __reduce__(self):
        return (type(self), (dict(self),), {"meta": self.meta})


def _points(result: _Result) -> int:
    s = result.meta.get("s")
    return 0 if s is None else len(s)


def _subtitle(result: _Result, *extra: str) -> str:
    parts = []
    n = _points(result)
    if n:
        parts.append(f"{n} point{'s' if n != 1 else ''}")
    parts.extend(e for e in extra if e)
    if result.seconds is not None:
        parts.append(H.seconds_text(result.seconds) + _setup_share(result))
    return " · ".join(parts)


def _setup_share(result: _Result) -> str:
    """What of the seconds of a call was one-time set-up, for the line that shows them
    (the stages that took long enough to matter, ``pp_hj.progress.NOTABLE``)."""
    setup = notable(result.setup)
    if not setup:
        return ""
    return f", of which {H.seconds_text(sum(stage['seconds'] for stage in setup))} one-time set-up"


def _setup_note(result: _Result) -> str:
    """The set-up stages of a call in a sentence each: what was built, in how long, and for
    how long it is kept, so that the seconds of the call are not read as its usual cost."""
    setup = notable(result.setup)
    if not setup:
        return ""
    stages = "; ".join(H.esc(stage["text"]) for stage in setup)
    return f'<div class="note">One-time set-up of this call: {stages}. A later call does not repeat it.</div>'


_QCD_PIECES = ("top", "bottom", "ytqcd", "ytmt", "ytmb", "ybqcd", "ybmb", "ybmt", "qcd1l", "qcd2l", "qcd")


def _output(result: _Result, terms) -> str:
    """The QCD output mode of the call, when its terms involve QCD pieces (or the process
    is a quark channel)."""
    output = result.meta.get("output")
    if output is None:
        output = result.get("inputs", {}).get("qcd", {}).get("output") if isinstance(result.get("inputs"), dict) else None
    qcd = any(any(piece in str(t) for piece in _QCD_PIECES) for t in terms) or "q" in (result.process or "")
    return f"output {output}" if output and qcd else ""


def _legend(result: _Result, errors: str = "") -> str:
    """What the numbers of a squared-amplitude table are (and its errors)."""
    helicity = result.meta.get("helicity")
    which = f"helicity configuration {helicity}" if helicity and helicity != "summed" else "summed over helicities and colours"
    return f'<div class="note">Dimensionless, {which}, averaged over the initial state (no flux).{errors}</div>' + _setup_note(result)


def _point_cells(result: _Result, i: int) -> str:
    root, z = H.kinematics(result.meta, i)
    return H.td(str(i), "m") + H.td(root) + H.td(z)


def _point_head() -> list[str]:
    return [H.th("#"), H.th("√s [GeV]"), H.th("z", title="z = −t/(s − mH²)")]


class Values(_Result):
    """``Calculator.evaluate(...)``: ``{term: values}`` (numpy arrays, one value per point)."""

    def _body(self) -> str:
        terms = list(self.keys())
        n = _points(self) or (len(self[terms[0]]) if terms else 0)
        head = _point_head() + [H.th(H.esc(t)) for t in terms]
        rows = []
        for i in H.rows_shown(n):
            if i is None:
                rows.append(f'<tr>{H.td("⋮", "m c", span=3 + len(terms))}</tr>')
                continue
            cells = "".join(H.td(H.sci(self[t][i], 7)) for t in terms)
            rows.append(f"<tr>{_point_cells(self, i)}{cells}</tr>")
        helicity = self.meta.get("helicity")
        extra = [f"helicity {helicity}" if helicity and helicity != "summed" else "", _output(self, terms)]
        return (
            H.header(f"pp_hj · {H.esc(H.process(self.process))}", _subtitle(self, *extra))
            + H.table(head, rows)
            + _legend(self)
        )

    def to_text(self) -> str:
        terms = list(self.keys())
        n = _points(self) or (len(self[terms[0]]) if terms else 0)
        lines = [f"{self.process} · {n} points · {H.seconds_text(self.seconds)}{_setup_share(self)}"]
        width = max([12, *map(len, terms)])
        lines.append(f"{'#':>3} {'sqrt(s)':>10} {'z':>8}  " + "  ".join(f"{t:>{width}}" for t in terms))
        z = self.z
        for i in range(n):
            root = math.sqrt(self.s[i]) if self.s is not None else float("nan")
            zi = z[i] if z is not None else float("nan")
            lines.append(f"{i:>3} {root:>10.4g} {zi:>8.4f}  " + "  ".join(f"{self[t][i]:>{width}.6e}" for t in terms))
        return "\n".join(lines)


class Evaluation(_Result):
    """``Calculator.evaluate(..., detailed=True)``: ``values``, ``errors``,
    ``relative_errors``, ``met`` (each ``{term: array}``), ``point_met``, ``failures``,
    ``names``, ``precision_target``, ``rerequested_points`` and ``inputs``."""

    @property
    def all_met(self) -> bool:
        """Whether every term met the precision target at every point."""
        return bool(np.all(self["point_met"]))

    def _body(self) -> str:
        values, errors, rel, met = self["values"], self["errors"], self["relative_errors"], self["met"]
        names = self.get("names", {})
        failures = self["failures"]
        terms = list(values.keys())
        n = len(failures)
        target = self.get("precision_target")
        n_met = int(np.sum(self["point_met"]))
        n_failed = sum(f is not None for f in failures)
        points = "point" if n == 1 else "points"
        if n_failed:
            summary = H.badge("fail", f"{n_failed} of {n} {points} failed") + (
                H.badge("miss", f"{n - n_met - n_failed} missed") if n - n_met - n_failed else ""
            )
        elif n_met == n:
            summary = H.badge("ok", f"target met at the {points}" if n == 1 else f"target met at all {n} points")
        else:
            summary = H.badge("miss", f"target missed at {n - n_met} of {n} {points}")
        head = _point_head()
        for t in terms:
            label = H.esc(t)
            name = names.get(t, t)
            if name != t:
                label += f'<span class="e">{H.esc(name)}</span>'
            head.append(H.th(label))
        rows = []
        for i in H.rows_shown(n):
            if i is None:
                rows.append(f'<tr>{H.td("⋮", "m c", span=3 + len(terms))}</tr>')
                continue
            if failures[i] is not None:
                message = str(failures[i])
                shown = message if len(message) <= 160 else message[:157] + "…"
                cells = H.td(H.badge("fail", "failed") + " " + H.esc(shown), "fail", span=len(terms), title=message)
            else:
                cells = ""
                for t in terms:
                    value = H.sci(values[t][i], H.digits_for(rel[t][i]))
                    if H.rough(rel[t][i]):
                        value = f'<span class="m" title="at most one significant digit">≈ {value}</span>'
                    mark = "" if met[t][i] else H.badge("miss", "missed")
                    err = f'<span class="e">± {H.short(errors[t][i])} <span class="m">({H.short(rel[t][i], 1)})</span></span>'
                    cells += H.td(f"{value}{mark}{err}")
            rows.append(f"<tr>{_point_cells(self, i)}{cells}</tr>")
        helicity = self.meta.get("helicity")
        extra = [
            _output(self, terms),
            f"target {H.short(target, 1)}" if target else "",
            f"helicity {helicity}" if helicity and helicity != "summed" else "",
        ]
        note = _legend(self, " Value ± absolute error (relative error); the target applies to the relative error.")
        if self.get("rerequested_points"):
            note += f'<div class="note">{self["rerequested_points"]} point re-requests to reach the target.</div>'
        return (
            H.header(f"pp_hj · {H.esc(H.process(self.process))}", _subtitle(self, *extra), summary)
            + H.table(head, rows)
            + note
        )

    def to_text(self) -> str:
        """A text table: one row per term and one column per point for up to four points,
        else one row per point."""
        values, rel, met = self["values"], self["relative_errors"], self["met"]
        terms = list(values.keys())
        failures = self["failures"]
        n = len(failures)
        target = self.get("precision_target", float("nan"))
        lines = [
            f"{self.process} · {n} point{'s' if n != 1 else ''} · target {target:.0e} · "
            f"{H.seconds_text(self.seconds)}{_setup_share(self)} · {int(np.sum(self['point_met']))}/{n} met · value (relative error)"
        ]
        z = self.z
        roots = np.sqrt(self.s) if self.s is not None else np.full(n, np.nan)
        zs = z if z is not None else np.full(n, np.nan)

        def cell(term, i):
            if failures[i] is not None:
                return "failed"
            flag = "" if met[term][i] else " missed"
            if H.rough(rel[term][i]):
                # at most one significant digit
                return f"≈{values[term][i]:.0e} ({rel[term][i]:.0e}){flag}"
            return f"{values[term][i]: .9e} ({rel[term][i]:.0e}){flag}"

        width = max(len(t) for t in terms)
        if n <= 4:
            head = "".join(f"{f'sqrt(s) = {roots[i]:.6g}, z = {zs[i]:.4f}':>30}" for i in range(n))
            lines.append(f"  {'':<{width}}{head}")
            for term in terms:
                lines.append(f"  {term:<{width}}" + "".join(f"{cell(term, i):>30}" for i in range(n)))
        else:
            lines.append(f"  {'sqrt(s)':>9} {'z':>7}  " + "  ".join(f"{t:>28}" for t in terms))
            for i in range(n):
                lines.append(f"  {roots[i]:>9.5g} {zs[i]:>7.4f}  " + "  ".join(f"{cell(t, i):>28}" for t in terms))
        for i, failure in enumerate(failures):
            if failure is not None:
                lines.append(f"  point {i} failed: {failure}")
        return "\n".join(lines)


class FormFactors(_Result):
    """``form_factors`` (``values`` (n, 4), ``relative_errors``, ``failures``,
    ``tolerance``) and ``qcd_form_factors`` (``values`` (n, 4) or (n, 2), ``errors``,
    ``failures``)."""

    @property
    def contribution(self) -> str | None:
        return self.meta.get("contribution")

    def _what(self) -> str:
        c = H.esc(self.contribution or "")
        if self.meta.get("remainder"):
            return f"{c} finite remainder"
        order = self.meta.get("eps_order")
        if order is None:
            return f"{c} form factors"
        return f"{c} form factors at ε<sup>{_sign(order)}</sup>"

    def _body(self) -> str:
        values = np.asarray(self["values"])
        n, k = values.shape if values.ndim == 2 else (0, 0)
        errors = self.get("errors")
        relative = self.get("relative_errors")
        failures = self["failures"]
        head = _point_head() + [H.th(f"F<sub>{j + 1}</sub>") for j in range(k)]
        if errors is None and relative is not None:
            head.append(H.th("rel. error"))
        rows = []
        for i in H.rows_shown(n):
            if i is None:
                rows.append(f'<tr>{H.td("⋮", "m c", span=3 + k + 1)}</tr>')
                continue
            if failures[i] is not None:
                message = str(failures[i])
                cells = H.td(H.badge("fail", "failed") + " " + H.esc(message[:160]), "fail", span=k + (1 if errors is None else 0), title=message)
            else:
                cells = ""
                for j in range(k):
                    err = ""
                    if errors is not None:
                        err = f'<span class="e">± {H.short(np.asarray(errors)[i, j])}</span>'
                    cells += H.td(H.cplx(values[i, j], 5) + err)
                if errors is None and relative is not None:
                    cells += H.td(H.short(relative[i]))
            rows.append(f"<tr>{_point_cells(self, i)}{cells}</tr>")
        extra = "the plugin's normalisation" if self.meta.get("plugin") else "pp_hj normalisation"
        return H.header(f"{self._what()} · {H.esc(H.process(self.process))}", _subtitle(self, extra)) + H.table(head, rows)

    def to_text(self) -> str:
        values = np.asarray(self["values"])
        lines = [f"{self.contribution} · {self.process} · eps^{self.meta.get('eps_order')}"]
        for i, row in enumerate(values):
            lines.append(f"{i:>3}  " + "  ".join(f"{z.real: .6e}{z.imag:+.6e}i" for z in row))
        return "\n".join(lines)


def _sign(order: int) -> str:
    return f"−{abs(order)}" if order < 0 else str(order)


class PoleCheck(_Result):
    """``qcd_pole_check``: ``relative`` and ``against_bounds`` (shape (n, 2): eps^-2,
    eps^-1) and ``failures``."""

    @property
    def cancel(self):
        """Per point: whether both poles agree with Catani's prediction within the error
        estimates (``against_bounds <= 1``)."""
        bounds = np.asarray(self["against_bounds"])
        return np.all(bounds <= 1.0, axis=1) & np.array([f is None for f in self["failures"]])

    def _body(self) -> str:
        rel = np.asarray(self["relative"])
        bounds = np.asarray(self["against_bounds"])
        failures = self["failures"]
        n = len(failures)
        head = _point_head() + [
            H.th("ε<sup>−2</sup>", title="largest difference to Catani's prediction, relative to the form factor's scale"),
            H.th("ε<sup>−1</sup>", title="largest difference to Catani's prediction, relative to the form factor's scale"),
            H.th("vs estimates", title="largest difference over the summed error estimates"),
        ]
        rows = []
        for i in H.rows_shown(n):
            if i is None:
                rows.append(f'<tr>{H.td("⋮", "m c", span=6)}</tr>')
                continue
            if failures[i] is not None:
                cells = H.td(H.badge("fail", "failed") + " " + H.esc(str(failures[i])[:160]), "fail", span=3)
            else:
                worst = float(np.max(bounds[i]))
                mark = H.badge("ok", "poles cancel") if worst <= 1.0 else H.badge("miss", "above estimates")
                cells = H.td(H.short(rel[i, 0])) + H.td(H.short(rel[i, 1])) + H.td(H.short(worst, 2) + mark)
            rows.append(f"<tr>{_point_cells(self, i)}{cells}</tr>")
        title = f"{H.esc(self.meta.get('contribution', ''))} poles vs Catani · {H.esc(H.process(self.process))}"
        return H.header(title, _subtitle(self)) + H.table(head, rows)


class Inputs(_Result):
    """``Calculator.inputs()``: the masses and inputs (floats) and the QCD options."""

    _ORDER = ("MH", "MT", "ymt", "MB", "ymb", "MZ", "MW", "aS", "aEWM1", "Gf")
    _LABELS = {
        "MH": ("M<sub>H</sub>", "GeV"),
        "MT": ("M<sub>t</sub>", "GeV"),
        "ymt": ("M<sub>t</sub> of the Yukawa coupling", "GeV"),
        "MB": ("M<sub>b</sub>", "GeV"),
        "ymb": ("M<sub>b</sub> of the Yukawa coupling", "GeV"),
        "MZ": ("M<sub>Z</sub>", "GeV"),
        "MW": ("M<sub>W</sub> (derived)", "GeV"),
        "aS": ("α<sub>s</sub>", ""),
        "aEWM1": ("1/α<sub>EW</sub>", ""),
        "Gf": ("G<sub>F</sub>", "GeV<sup>−2</sup>"),
    }
    _OPTIONS = {
        "nf": ("n<sub>f</sub> (light flavours)", ""),
        "mu_r": ("μ<sub>R</sub>", "GeV"),
        "mu_m": ("μ<sub>m</sub> (MSbar masses)", "GeV"),
        "mass_scheme": ("mass scheme", ""),
        "yukawa_scheme": ("Yukawa scheme", ""),
        "bottom_mass_scheme": ("bottom mass scheme", ""),
        "bottom_yukawa_scheme": ("bottom Yukawa scheme", ""),
        "output": ("output", ""),
    }

    def summary(self) -> str:
        """One line: the masses, n_f and the threads."""
        qcd = self.get("qcd", {})
        return (
            f"MH = {self['MH']:.6g} GeV, MT = {self['MT']:.6g} GeV, MB = {self['MB']:.6g} GeV, "
            f"nf = {qcd.get('nf', '?')}, output {qcd.get('output', '?')}, {self.meta.get('threads', '?')} threads"
        )

    def _body(self) -> str:
        def row(label: str, value: str, unit: str) -> str:
            return f"<tr>{H.td(label)}{H.td(value + (' ' + unit if unit else ''))}</tr>"

        masses = "".join(row(self._LABELS[k][0], H.num(self[k]), self._LABELS[k][1]) for k in self._ORDER if k in self)
        options = ""
        for k, v in self.get("qcd", {}).items():
            label, unit = self._OPTIONS.get(k, (H.esc(k), ""))
            options += row(label, H.num(v) if isinstance(v, float) else H.esc(v), unit)
        meta = self.meta
        run = "".join(
            f"<tr>{H.td(k)}{H.td(v)}</tr>"
            for k, v in (
                ("threads", str(meta.get("threads", ""))),
                ("precision target", H.short(meta.get("precision_target"), 1) if meta.get("precision_target") else "–"),
                ("Symbolica", "licensed" if meta.get("licensed") else "not licensed (one thread)"),
            )
        )
        tables = (
            f'<div><div class="sub">masses and couplings</div><table class="kv">{masses}</table></div>'
            f'<div><div class="sub">QCD options</div><table class="kv">{options}</table></div>'
            f'<div><div class="sub">calculator</div><table class="kv">{run}</table></div>'
        )
        return H.header("pp_hj · calculator inputs") + f'<div class="grid2">{tables}</div>'

    def to_text(self) -> str:
        masses = ", ".join(f"{k} = {self[k]:.10g}" for k in self._ORDER if k in self)
        options = ", ".join(f"{k} = {v}" for k, v in self.get("qcd", {}).items())
        target = self.meta.get("precision_target")
        licence = "licensed" if self.meta.get("licensed") else "not licensed"
        return (
            f"  {masses}\n  QCD options: {options}\n"
            f"  threads {self.meta.get('threads')}, precision target {target:.0e}, Symbolica {licence}"
        )


class LaurentSeries(_Result):
    """``pp_hj.laurent(...)``: the eps expansion of a two-loop QCD piece, ``orders``
    (``{k: FormFactors}`` for ``k = -2, -1, 0``) and ``poles`` (the ``PoleCheck``)."""

    def _body(self) -> str:
        orders: dict = self["orders"]
        poles: PoleCheck = self["poles"]
        ks = sorted(orders)
        first = orders[ks[0]]
        values = {k: np.asarray(orders[k]["values"]) for k in ks}
        errors = {k: np.asarray(orders[k]["errors"]) for k in ks}
        n, nf = values[ks[0]].shape
        sections = []
        for i in range(min(n, 4)):
            root, z = H.kinematics(first.meta, i)
            if first["failures"][i] is not None:
                sections.append(f'<div class="sec">{H.badge("fail", "failed")} {H.esc(first["failures"][i])}</div>')
                continue
            head = [H.th("", "l")] + [H.th(f"F<sub>{j + 1}</sub>") for j in range(nf)]
            rows = []
            for k in ks:
                cells = "".join(
                    H.td(_two_lines(values[k][i, j]) + f'<span class="e">± {H.short(errors[k][i, j])}</span>')
                    for j in range(nf)
                )
                rows.append(f"<tr>{H.td(f'ε<sup>{_sign(k)}</sup>', 'l')}{cells}</tr>")
            check = ""
            if poles is not None and poles["failures"][i] is None:
                rel = np.asarray(poles["relative"])[i]
                worst = float(np.max(np.asarray(poles["against_bounds"])[i]))
                mark = H.badge("ok", "poles cancel") if worst <= 1.0 else H.badge("miss", "above the error bounds")
                check = (
                    f'<div class="note">The poles agree with Catani\'s prediction to {H.short(rel[0])} (ε<sup>−2</sup>) '
                    f"and {H.short(rel[1])} (ε<sup>−1</sup>) of the form factors' scale, "
                    f"{H.short(worst, 2)} of the error bounds{mark}</div>"
                )
            expansion = _expansion_html([values[k][i, 0] for k in ks], ks)
            sections.append(
                f'<div class="sec"><div class="sub">√s = {root} GeV, z = {z}</div>'
                + H.table(head, rows)
                + check
                + expansion
                + "</div>"
            )
        title = f"{H.esc(self.meta.get('contribution', ''))} Laurent series in ε · {H.esc(H.process(first.process))}"
        legend = (
            '<div class="note">F<sub>1</sub>…F<sub>4</sub>: the colour-stripped form factors in pp_hj\'s '
            "normalisation; d = 4 − 2ε.</div>"
        )
        return H.header(title, _subtitle(self)) + "".join(sections) + legend + _setup_note(self)


def _two_lines(z: complex) -> str:
    """A complex number on two lines: the real part, then the imaginary part."""
    z = complex(z)
    sign = "−" if z.imag < 0 else "+"
    return f"{H.sci(z.real, 5)}<br><span class=\"m\">{sign}</span> {H.sci(abs(z.imag), 5)} <i>i</i>"


_OPEN, _CLOSE = '<mo stretchy="false">(</mo>', '<mo stretchy="false">)</mo>'


def _expansion_html(coefficients: list, orders: list[int]) -> str:
    """``F1`` as a Laurent polynomial in eps, its terms built and printed by Symbolica
    (MathML) in ascending powers, when its Python package is available and licensed, else
    nothing."""
    try:
        from symbolica import PrintMode  # type: ignore[import-not-found]
    except Exception:  # pragma: no cover - display only
        return ""
    terms = []
    for c, k in zip(coefficients, orders):
        expression = symbolic(f"({c.real:.8e} + {c.imag:.8e}*1𝑖)*ε^({k})")
        if expression is None:
            return ""
        try:
            term = expression.format(mode=PrintMode.MathML, precision=5)
        except Exception:  # pragma: no cover - display only
            return ""
        terms.append(f"{_OPEN}{term}{_CLOSE}" if k == 0 else f"<mrow>{term}</mrow>")
    eps = f"{_OPEN}<mi>ε</mi>{_CLOSE}"
    lhs = f"<msub><mi>F</mi><mn>1</mn></msub>{eps}<mo>=</mo>"
    rhs = "<mo>+</mo>".join(terms) + f"<mo>+</mo><mi>O</mi>{eps}"
    return (
        f'<math display="block" style="font-size:14px;margin:.4em 0 .2em" title="printed by Symbolica">'
        f"<mrow>{lhs}{rhs}</mrow></math>"
    )


def symbolic(text: str):
    """A Symbolica expression parsed from ``text`` when the ``symbolica`` package is
    installed and Symbolica is licensed (two unlicensed Symbolica instances cannot share a
    process), else None. The WebAssembly build of Symbolica asks for no licence key, so in
    the browser build the package is enough."""
    try:
        from . import licence_status

        if not licence_status()["licensed"]:
            return None
        from symbolica import E  # type: ignore[import-not-found]
    except Exception:
        return None
    try:
        return E(text)
    except Exception:
        return None


class Results(list):
    """Several results shown together, grouped by subprocess: ``Results([a, b, c])``."""

    def _repr_html_(self) -> str:
        groups: dict[str, list] = {}
        for result in self:
            groups.setdefault(getattr(result, "process", None) or "", []).append(result)
        body = ""
        for process, results in groups.items():
            body += f'<div class="sec"><div class="ttl" style="margin:.2em 0 .3em">{H.esc(process)}</div>'
            body += "".join(f'<div class="sec">{r._body()}</div>' for r in results)
            body += "</div>"
        return H.page(body)

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())


def laurent(
    calculator,
    contribution: str,
    momenta=None,
    *,
    s=None,
    t=None,
    u=None,
    process: str = "g g > h g",
    progress=None,
) -> LaurentSeries:
    """The Laurent expansion in eps of a two-loop QCD piece (``"ytqcd"``, ...): its form
    factors at ``eps^-2``, ``eps^-1``, ``eps^0`` (``qcd_form_factors``) and the check of its
    poles against Catani's prediction (``qcd_pole_check``). The orders share the
    calculator's caches: the master integrals are obtained once."""
    kwargs = dict(s=s, t=t, u=u, process=process, progress=progress)
    orders = {k: calculator.qcd_form_factors(contribution, momenta, eps_order=k, **kwargs) for k in (-2, -1, 0)}
    poles = calculator.qcd_pole_check(contribution, momenta, **kwargs)
    first = orders[-2]
    return LaurentSeries(
        {"orders": orders, "poles": poles},
        contribution=contribution,
        process=process,
        s=first.s,
        t=first.t,
        u=first.u,
        mh=first.meta.get("mh"),
        seconds=sum(o.seconds or 0.0 for o in orders.values()) + (poles.seconds or 0.0),
        setup=[stage for call in (*orders.values(), poles) for stage in call.setup],
    )
