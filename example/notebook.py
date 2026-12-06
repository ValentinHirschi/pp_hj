import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium", app_title="pp_hj · two-loop matrix elements")


@app.cell(hide_code=True)
def _():
    # The display helpers (example/_display.py): figures, not API.
    import sys

    import marimo as mo

    sys.path.insert(0, str(mo.notebook_dir()))
    try:
        import _display as show
    except ModuleNotFoundError as missing:
        if sys.platform == "emscripten":  # the browser page: `just wasm-notebook` names its packages
            raise
        # marimo was started from another Python environment than the one pp_hj is installed in
        raise ModuleNotFoundError(
            f"{missing}. This marimo runs in {sys.prefix}, which lacks the notebook's packages: "
            "start the notebook with `just notebook`, or install pp_hj and "
            "example/requirements.txt in that environment."
        ) from None
    return mo, show


@app.cell(hide_code=True)
async def _(show):
    # In the browser the page keeps pp_hj's compiled evaluators in the browser's storage between visits. This cell
    # gets them back: the cells that compute wait for `evaluators`, and `kept` is what the page says of it.
    # (Natively they are on disk, and both are None.)
    evaluators, kept = await show.restore_evaluators()
    return evaluators, kept


@app.cell(hide_code=True)
def _(kept, show):
    # The title (in the browser with what the page is, and what this visit compiles or reads).
    show.title(kept)
    return


@app.cell
def _():
    import numpy as np

    import pp_hj

    # pp_hj's defaults are the QCD grid's masses; four light flavours, 8 threads (one in the
    # browser build, which cannot start threads), and a live progress bar for every call
    # (grow_grid=True would keep the useful transports in an installed grid).
    threads = 8 if pp_hj.build_info()["threads"] else 1
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), threads=threads, progress=True)
    MH2 = calc.parameters.mh**2
    return MH2, calc, np, pp_hj, threads


@app.cell(hide_code=True)
def _(calc, show):
    # The calculator's inputs, folded.
    show.inputs(calc.inputs())
    return


@app.cell
def _(pp_hj):
    # The grid of master integrals: where it is and what it holds (pp_hj.grids.fetch() installs
    # it; the browser build has none and says so).
    pp_hj.grids.status()
    return


@app.cell(hide_code=True)
def _(graphs, show):
    # Section text.
    show.amplitudes_section(graphs)
    return


@app.cell
def _(pp_hj):
    amplitudes = pp_hj.amplitudes()
    return (amplitudes,)


@app.cell(hide_code=True)
async def _(show):
    # In the browser the Feynman graphs come last (the notebook's final cell): what the page says of them until then.
    graphs, set_graphs = await show.graphs_state()
    return graphs, set_graphs


@app.cell(hide_code=True)
def _(amplitudes, graphs, show):
    # The catalogue, one tab per group.
    show.amplitude_tabs(amplitudes, graphs)
    return


@app.cell(hide_code=True)
def _(show):
    # The section text and the controls of the next cell (in the browser a form with its button).
    node_controls = show.node_controls()
    show.node_section(node_controls)
    return (node_controls,)


@app.cell(hide_code=True)
def _(graphs, kept, show):
    # In the browser: what a click on that button costs.
    show.node_cost(graphs, kept)
    return


@app.cell(hide_code=True)
def _(evaluators, node_controls, show):
    # What the controls say (in the browser: once their button is pressed, and after the evaluators are back).
    channel, pieces, output, target = show.node_choices(node_controls, evaluators)
    return channel, output, pieces, target


@app.cell
def _(MH2, channel, np, output, pieces, pp_hj, target, threads):
    # Two nodes of the shipped QCD grid: √s = 999 and 2001 GeV at z = −t/(s − MH²) = 403/1400, 667/1400.
    nodes_s = np.array([999.0, 2001.0]) ** 2
    nodes_t = -np.array([403 / 1400, 667 / 1400]) * (nodes_s - MH2)
    node_calc = pp_hj.Calculator(
        qcd=pp_hj.QcdOptions(nf=4, output=output), precision_target=target, threads=threads, progress=True
    )
    node_calc.evaluate(s=nodes_s, t=nodes_t, terms=pieces, process=channel, detailed=True)
    return nodes_s, nodes_t


@app.cell
def _(calc, channel, nodes_s, nodes_t, pp_hj):
    # The ε expansion of ytqcd's form factors at the first node, its poles against Catani's prediction.
    series = pp_hj.laurent(calc, "ytqcd", s=nodes_s[:1], t=nodes_t[:1], process=channel)
    series
    return (series,)


@app.cell(hide_code=True)
async def _(evaluators, series, show):
    # In the browser: what the two cells above compiled, and a transport kernel that points off the nodes built, goes
    # into the browser's storage, for the next visit.
    await show.keep_evaluators(evaluators, after=series)
    return


@app.cell(hide_code=True)
def _(mo, show):
    # Section text; without the full QCD grid (always in the browser) the scan is skipped.
    mo.stop(not show.full_grid(), show.missing_grid())
    scan_channels = ["g g > h g", "q q~ > h g", "q g > h q"]
    show.between_section()
    return (scan_channels,)


@app.cell
def _(MH2, calc, np, scan_channels):
    # Ten points between the nodes at z = 0.37: each Yukawa coupling's two loops and one loop.
    roots = np.geomspace(300.0, 3000.0, 10)
    scan_s = roots**2
    scan_t = -0.37 * (scan_s - MH2)
    terms = ["2Re(qcd2lt top*)", "|top|^2", "2Re(qcd2lb bottom*)", "|bottom|^2"]
    scan = {p: calc.evaluate(s=scan_s, t=scan_t, terms=terms, process=p, detailed=True) for p in scan_channels}
    return (scan,)


@app.cell(hide_code=True)
def _(calc, scan, show):
    # The figure of the scan.
    show.scan_chart(scan, calc.precision_target)
    return


@app.cell(hide_code=True)
def _(show):
    # Section text (in the browser with the button the scan waits for).
    ew_start = show.start_button("Scan W and Z")
    show.electroweak_section(ew_start)
    return (ew_start,)


@app.cell(hide_code=True)
def _(graphs, kept, show):
    # In the browser: what a click on that button costs.
    show.scan_cost(graphs, kept)
    return


@app.cell(hide_code=True)
def _(evaluators, ew_start, show):
    # √s of the scan in GeV (in the browser: once its button is pressed, and after the evaluators are back).
    ew_root = show.once_started(ew_start, 500.0, evaluators)
    return (ew_root,)


@app.cell
def _(MH2, calc, ew_root, np):
    # W and Z against the angle at √s = ew_root = 500 GeV.
    z_vals = np.linspace(0.04, 0.96, 13)
    ew_s = np.full_like(z_vals, ew_root**2)
    ew = calc.evaluate(
        s=ew_s, t=-z_vals * (ew_s - MH2), terms=["2Re(W HEFT*)", "2Re(Z HEFT*)", "|HEFT|^2"], detailed=True
    )
    return (ew,)


@app.cell(hide_code=True)
def _(calc, ew, ew_root, show):
    # The figure of the W and Z scan.
    show.ew_chart(ew, ew_root, calc.precision_target)
    return


@app.cell(hide_code=True)
async def _(evaluators, ew, show):
    # In the browser: what the scan compiled goes into the browser's storage, for the next visit.
    await show.keep_evaluators(evaluators, after=ew)
    return


@app.cell(hide_code=True)
def _(show):
    # Section text.
    show.ggh_section()
    return


@app.cell
def _(pp_hj):
    # g g → H at the electroweak reference masses.
    ew_ref = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
    ggh = {piece: ew_ref.ggh(piece) for piece in ["heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"]}
    return (ggh,)


@app.cell(hide_code=True)
def _(ggh, show):
    # The g g → H pieces as a table.
    show.ggh_table(ggh)
    return


@app.cell(hide_code=True)
async def _(amplitudes, set_graphs, show):
    # In the browser: load HEPKit and draw the Feynman graphs of the catalogue, after every other cell.
    await show.load_graphs(amplitudes, set_graphs)
    return


if __name__ == "__main__":
    app.run()
