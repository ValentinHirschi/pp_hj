import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium", app_title="pp_hj · two-loop matrix elements")


@app.cell(hide_code=True)
def _():
    # The title and the display helpers (example/_display.py): figures, not API.
    import sys

    import marimo as mo

    sys.path.insert(0, str(mo.notebook_dir()))
    import _display as show

    show.title()
    return mo, show


@app.cell
def _():
    import numpy as np

    import pp_hj

    return np, pp_hj


@app.cell
def _(np):
    MH = 125.0


    def invariants(roots, z):
        """(s, t) in GeV² from √s in GeV and z = −t / (s − m²_H)."""
        s = np.asarray(roots, dtype=float) ** 2
        return s, -np.asarray(z, dtype=float) * (s - MH**2)

    return (invariants,)


@app.cell
def _(pp_hj):
    # The QCD grid's masses (MH = 125, MT = 125 √(23/12), MB = 4.2 GeV), four light
    # flavours, 8 threads, and a live progress bar for every call.
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=8, progress=True)
    calc.inputs()
    return (calc,)


@app.cell(hide_code=True)
def _(mo):
    # Section text.
    mo.md(r"""
    ## The named amplitudes

    Every piece pp_hj computes, with a representative Feynman graph and one call each.
    """)
    return


@app.cell
def _(pp_hj):
    pp_hj.amplitudes()
    return


@app.cell(hide_code=True)
def _(mo, show):
    # The controls: subprocess, two-loop pieces, output mode, precision target.
    channel = mo.ui.dropdown(
        {"g g → H g": "g g > h g", "q q̄ → H g": "u u~ > h g", "q g → H q": "d g > h d"},
        value="g g → H g",
        label="subprocess",
    )
    pieces = mo.ui.multiselect(
        ["ytqcd", "ytmt", "ytmb", "ybqcd", "ybmb", "ybmt"], value=["ytqcd", "ytmb", "ybqcd"], label="two-loop pieces"
    )
    output = mo.ui.dropdown(
        ["orders:0,0", "laurent:-2", "laurent:-1", "laurent:0", "remainder"], value="orders:0,0", label="output"
    )
    target = mo.ui.dropdown({"10⁻⁵": 1e-5, "10⁻⁸": 1e-8, "10⁻¹⁰": 1e-10}, value="10⁻⁵", label="precision target")
    mo.vstack(
        [
            mo.md(
                "## At two nodes of the QCD grid\n\nThe master integrals of a node are read from the grid "
                "(the shipped subset holds these two), not transported."
            ),
            show.controls(channel, pieces, output, target),
        ]
    )
    return channel, output, pieces, target


@app.cell
def _(calc, channel, invariants, pieces, target):
    nodes_s, nodes_t = invariants([999.0, 2001.0], [403 / 1400, 667 / 1400])
    terms = [f"2Re({p} {'top' if p.startswith('yt') else 'bottom'}*)" for p in pieces.value]
    calc.set_precision_target(target.value)
    at_nodes = calc.evaluate(
        s=nodes_s, t=nodes_t, terms=terms + ["2Re(qcd2l qcd1l*)"], process=channel.value, detailed=True
    )
    at_nodes
    return at_nodes, nodes_s, nodes_t


@app.cell
def _(channel, nodes_s, nodes_t, output, pp_hj):
    # The output mode is an option of the calculator: the plugin's eps orders, one Laurent
    # coefficient of the squared terms, or the Catani-subtracted finite remainder.
    mode = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4, output=output.value), threads=8)
    mode.evaluate(
        s=nodes_s, t=nodes_t, terms=["2Re(ytqcd top*)", "2Re(ybqcd bottom*)"], process=channel.value, detailed=True
    )
    return


@app.cell
def _(calc, channel, nodes_s, nodes_t, pp_hj):
    # The Laurent series in ε of ytqcd's form factors, its poles against Catani's prediction.
    series = pp_hj.laurent(calc, "ytqcd", s=nodes_s[:1], t=nodes_t[:1], process=channel.value)
    series
    return (series,)


@app.cell(hide_code=True)
def _(mo, show):
    # Section text, and whether the full QCD grid is installed.
    full_grid = show.full_grid()
    mo.md(r"""
    ## Between the nodes

    Off the nodes the master integrals are transported from the nearest node, about a
    second per two-loop transport with the full grid installed.
    """)
    return (full_grid,)


@app.cell
def _(calc, full_grid, invariants, mo, np, show):
    mo.stop(not full_grid, show.missing_grid())
    roots = np.geomspace(300.0, 3000.0, 10)
    scan_s, scan_t = invariants(roots, np.full_like(roots, 0.37))
    scan = {
        process: calc.evaluate(
            s=scan_s,
            t=scan_t,
            terms=["2Re(qcd2lt top*)", "|top|^2", "2Re(qcd2lb bottom*)", "|bottom|^2"],
            process=process,
            detailed=True,
        )
        for process in ["g g > h g", "u u~ > h g", "d g > h d"]
    }
    return (scan,)


@app.cell(hide_code=True)
def _(calc, scan, show):
    # The figure of the scan.
    show.scan_chart(scan, calc.precision_target)
    return


@app.cell
def _(calc, invariants, np):
    # g g → H g, two-loop mixed QCD–electroweak: W and Z against the angle at √s = 500 GeV.
    angles = np.linspace(0.04, 0.96, 13)
    ew_s, ew_t = invariants(np.full_like(angles, 500.0), angles)
    ew = calc.evaluate(s=ew_s, t=ew_t, terms=["2Re(W HEFT*)", "2Re(Z HEFT*)", "|HEFT|^2"], detailed=True)
    return (ew,)


@app.cell(hide_code=True)
def _(ew, show):
    # The figure of the W and Z scan.
    show.ew_chart(ew, 500.0)
    return


@app.cell
def _(pp_hj):
    # g g → H: HEFT and the electroweak pieces need the old code's masses (MH = 125.09 GeV).
    old = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
    ggh = {piece: old.ggh(piece) for piece in ["heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"]}
    return (ggh,)


@app.cell(hide_code=True)
def _(ggh, show):
    # The g g > H pieces as a table.
    show.ggh_table(ggh)
    return


@app.cell(hide_code=True)
def _(at_nodes, ew, series, show):
    # The wall time of the calls.
    show.timing({"two-loop QCD at the nodes": at_nodes, "Laurent series and pole check": series, "W and Z angle scan": ew})
    return


if __name__ == "__main__":
    app.run()
