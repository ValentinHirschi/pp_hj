//! Transport of the QCD masters along a straight segment with RustFlow's general route.
//!
//! The general route takes the exact system of [`super::systems`] as it is (rational
//! entries with registered square roots, `A^(0) != 0` for the two-loop basis) and solves the
//! `eps` hierarchy by Taylor series in MPFR arithmetic:
//!
//! 1. `pullback`: the exact substitution of the straight path `x(lambda)` into the
//!    matrices and radicands, times the path Jacobian;
//! 2. `prepare`: exact normalisation of every entry (root powers reduced with `r^2 = R`,
//!    root denominators inverted, row denominators cleared);
//! 3. `compile`: the numerical objects at the working precision;
//! 4. `transport`: the series continuation from `lambda = 0` to `lambda = 1`, with the root
//!    sheets tracked from their seeds.
//!
//! Steps 1-3 depend on the segment, so every transport pays for all four. Before step 1,
//! the segment is checked exactly against the system's singular set
//! ([`super::singular::SingularSet::check_segment`], milliseconds): a segment that meets a
//! denominator or branch locus of the matrices is refused at once instead of after minutes
//! of exact work. [`GeneralRoute::transport_path`] runs a path of several segments (the
//! plans of [`super::singular::select_source`]).
//!
//! [`super::engine::GeneralRouteTransport`] wires it into the master engine (with the
//! transport budget of [`super::engine::TransportBudget::general_route`]): an independent
//! check of the values of the default transport, RustFlow's single-pass kernel
//! ([`super::kernel`]), at the cost of minutes per two-loop segment.
//!
//! The pullback takes exact complex coordinates as well:
//! [`GeneralRoute::transport_complex_path`] runs a path through complex kinematics
//! ([`super::singular::complex_path`]), checking every segment with
//! [`super::singular::SingularSet::check_complex_segment`]; the roots start on the principal
//! sheets at the (real) source, are seeded at every later segment with the values the one
//! before arrived at, and must arrive on the principal sheets at the (real) destination. The
//! two segments of a bridge lie on the complex line through its real ends: they are prepared
//! once on the real line between those ends, which crosses the locus, and the transport
//! follows the line's parameter through the bridge's complex vertex (a waypoint off the real
//! axis), so that the exact work is that of a real segment. The pullback of a complex
//! segment of its own carries Gaussian coefficients, hours of exact work per two-loop
//! segment ([`GeneralRoute::transport_complex_segments`]).

use std::collections::BTreeMap;
use std::time::Instant;

use serde::Serialize;
use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::algebraic::{AlgebraicKinematicSystem, CompiledAlgebraicSystem, RootSeed};
use symbolica_amflow::diffexp::EpsilonBoundary;
use symbolica_amflow::kinematics::KinematicPath;
use symbolica_amflow::{ComplexFloat, FlowDiagnostics, FlowOptions, Precision, RunContext};

use super::singular::SingularSet;
use super::systems::{ParsedSystem, System};
use crate::{Error, Result};

/// A system ready for general-route transports.
pub struct GeneralRoute {
    /// The parsed system.
    pub parsed: ParsedSystem,
    /// The RustFlow system.
    pub kinematic: AlgebraicKinematicSystem,
    parameter: Symbol,
    /// `Some(pp4)` when the mass ratio is substituted: the RustFlow system then has the
    /// coordinates `s, t` only.
    fixed_pp4: Option<Rational>,
}

/// Wall-clock seconds of the stages of one transport.
#[derive(Clone, Debug, Default, Serialize)]
pub struct StageSeconds {
    /// Exact pullback of the system to the segment.
    pub pullback: f64,
    /// Exact preparation (normalisation) of the pulled-back system.
    pub prepare: f64,
    /// Numerical compilation at the working precision.
    pub compile: f64,
    /// The series transport itself.
    pub transport: f64,
}

impl StageSeconds {
    /// Sum of all stages.
    pub fn total(&self) -> f64 {
        self.pullback + self.prepare + self.compile + self.transport
    }
}

/// The Taylor charts of a transport (RustFlow's [`FlowDiagnostics`], summed over the
/// segments of a path): the deterministic measure of its work. Building a chart (the
/// Taylor coefficients of every master at a new centre) is the expensive part, about a
/// minute of one core for the two-loop systems and a fraction of a second at one loop;
/// checking a proposed step in a chart is cheap.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct ChartCounts {
    /// Charts built: the accepted steps (each step builds the chart at its start).
    pub charts: usize,
    /// Proposed steps checked, accepted or rejected (RustFlow's predicate evaluations,
    /// which [`FlowOptions::max_steps`] bounds).
    pub proposals: usize,
    /// Rejected proposals (the step halved and tried again in the same chart).
    pub rejected: usize,
}

impl ChartCounts {
    /// The counts of one continuation.
    pub fn of(diagnostics: &FlowDiagnostics) -> ChartCounts {
        ChartCounts {
            charts: diagnostics.steps,
            proposals: diagnostics.predicate_evaluations,
            rejected: diagnostics.rejected_steps,
        }
    }

    /// The sum of two counts.
    pub fn plus(self, other: ChartCounts) -> ChartCounts {
        ChartCounts {
            charts: self.charts + other.charts,
            proposals: self.proposals + other.proposals,
            rejected: self.rejected + other.rejected,
        }
    }
}

/// The result of one transport.
#[derive(Clone, Debug)]
pub struct Transported {
    /// `values[k][i]`: the coefficient of `eps^k` of master `i` at the destination.
    pub values: Vec<Vec<ComplexFloat>>,
    /// Stage timings.
    pub seconds: StageSeconds,
    /// RustFlow's diagnostics of the continuation (of the last segment).
    pub diagnostics: FlowDiagnostics,
    /// The Taylor charts of all segments.
    pub charts: ChartCounts,
    /// Working precision in bits.
    pub bits: u32,
}

impl GeneralRoute {
    /// Build the route for a shipped system.
    pub fn new(system: System) -> Result<GeneralRoute> {
        crate::symbolic_guard::enter("building a QCD transport route")?;
        let namespace = format!("pp_hj_qcd_{}", system.name().replace('-', "_"));
        let parsed = ParsedSystem::load(system, &namespace)?;
        let kinematic = parsed.kinematic_system();
        kinematic.validate()?;
        let parameter = symbolica::symbol!(&format!("{namespace}::path_parameter"));
        Ok(GeneralRoute {
            parsed,
            kinematic,
            parameter,
            fixed_pp4: None,
        })
    }

    /// Build the route of a shipped system at one mass ratio: `pp4` is substituted once
    /// into every matrix entry and radicand, and the derivative in `pp4` is dropped, so
    /// that each segment's exact pullback works in `(s, t)` only. Segments must then keep
    /// `pp4` at this value.
    pub fn at_mass_ratio(system: System, pp4: &Rational) -> Result<GeneralRoute> {
        let mut route = GeneralRoute::new(system)?;
        let pp4_symbol = route.parsed.variables[0];
        let rules = BTreeMap::from([(Atom::var(pp4_symbol), Atom::num(pp4.clone()))]);
        let substitute = |a: &Atom| -> Atom {
            a.replace_map(|view, _, out| {
                if matches!(view, symbolica::atom::AtomView::Var(_))
                    && let Some(value) = rules.get(&view.to_owned())
                {
                    **out = value.clone();
                }
            })
        };
        route.kinematic.derivatives.remove(&pp4_symbol);
        for matrix in route.kinematic.derivatives.values_mut() {
            for row in matrix.iter_mut() {
                for entry in row.iter_mut() {
                    if !entry.is_zero() {
                        *entry = substitute(entry);
                    }
                }
            }
        }
        for root in route.kinematic.roots.iter_mut() {
            root.radicand = substitute(&root.radicand).expand();
        }
        route.kinematic.validate()?;
        route.fixed_pp4 = Some(pp4.clone());
        Ok(route)
    }

    fn coordinates(&self, point: &[Rational; 3]) -> BTreeMap<Symbol, Atom> {
        self.parsed
            .variables
            .iter()
            .zip(point)
            .filter(|(symbol, _)| self.kinematic.derivatives.contains_key(symbol))
            .map(|(symbol, value)| (*symbol, Atom::num(value.clone())))
            .collect()
    }

    /// The coordinates of a point of complex kinematics (real and imaginary parts).
    fn complex_coordinates(&self, point: (&[Rational; 3], &[Rational; 3])) -> BTreeMap<Symbol, Atom> {
        self.parsed
            .variables
            .iter()
            .zip(point.0.iter().zip(point.1))
            .filter(|(symbol, _)| self.kinematic.derivatives.contains_key(symbol))
            .map(|(symbol, (re, im))| {
                let value = if im.is_zero() {
                    Atom::num(re.clone())
                } else {
                    Atom::num(Complex::new(re.clone(), im.clone()))
                };
                (*symbol, value)
            })
            .collect()
    }

    /// [`GeneralRoute::check_segment`] for a segment between points of complex kinematics.
    pub fn check_complex_segment(
        &self,
        source: (&[Rational; 3], &[Rational; 3]),
        destination: (&[Rational; 3], &[Rational; 3]),
    ) -> Result<()> {
        if let Some(pp4) = &self.fixed_pp4
            && (source.0[0] != *pp4 || destination.0[0] != *pp4 || !source.1[0].is_zero() || !destination.1[0].is_zero())
        {
            return Err(Error::InvalidInput(format!(
                "this route is fixed at pp4 = {pp4}; the segment changes it"
            )));
        }
        SingularSet::of(self.parsed.system)?
            .check_complex_segment((source.0, source.1), (destination.0, destination.1))
            .map_err(Error::from)
    }

    /// Check a segment before any exact work: the mass ratio of a fixed route, and the
    /// singular set of the system ([`SingularSet::check_segment`]: no factor of a
    /// denominator or radicand may vanish at either end or on the segment).
    pub fn check_segment(&self, source: &[Rational; 3], destination: &[Rational; 3]) -> Result<()> {
        if let Some(pp4) = &self.fixed_pp4
            && (source[0] != *pp4 || destination[0] != *pp4)
        {
            return Err(Error::InvalidInput(format!(
                "this route is fixed at pp4 = {pp4}; the segment changes it"
            )));
        }
        SingularSet::of(self.parsed.system)?
            .check_segment(source, destination)
            .map_err(Error::from)
    }

    /// Steps 1-3 for one segment: pullback, preparation and compilation at
    /// `digits + guard_digits` decimal digits, after [`GeneralRoute::check_segment`].
    /// `progress` is told when each stage ends.
    pub fn compile_segment(
        &self,
        source: &[Rational; 3],
        destination: &[Rational; 3],
        flow: &FlowOptions,
        context: &RunContext,
        progress: &dyn Fn(&str, f64),
    ) -> Result<(CompiledAlgebraicSystem, StageSeconds)> {
        self.check_segment(source, destination)?;
        let (start, end) = (self.coordinates(source), self.coordinates(destination));
        self.compile_line(&start, &end, flow, context, progress)
    }

    /// [`GeneralRoute::compile_segment`] for a segment between points of complex kinematics,
    /// after [`GeneralRoute::check_complex_segment`].
    pub fn compile_complex_segment(
        &self,
        source: (&[Rational; 3], &[Rational; 3]),
        destination: (&[Rational; 3], &[Rational; 3]),
        flow: &FlowOptions,
        context: &RunContext,
        progress: &dyn Fn(&str, f64),
    ) -> Result<(CompiledAlgebraicSystem, StageSeconds)> {
        self.check_complex_segment(source, destination)?;
        let (start, end) = (self.complex_coordinates(source), self.complex_coordinates(destination));
        self.compile_line(&start, &end, flow, context, progress)
    }

    /// Steps 1-3 along the straight line between two checked points.
    fn compile_line(
        &self,
        start: &BTreeMap<Symbol, Atom>,
        end: &BTreeMap<Symbol, Atom>,
        flow: &FlowOptions,
        context: &RunContext,
        progress: &dyn Fn(&str, f64),
    ) -> Result<(CompiledAlgebraicSystem, StageSeconds)> {
        let (compiled, seconds) = self.prepare_line(start, end, flow, context, progress)?;
        let precision = Precision::decimal(flow.digits + flow.guard_digits)?;
        let (zero, one) = (precision.real(0), precision.real(1));
        if compiled.singularities().iter().any(|pole| {
            pole.re >= zero
                && pole.re <= one
                && precision.norm(&Complex::new(zero.clone(), pole.im.clone()))
                    <= precision.tolerance(flow.digits + 8)
        }) {
            return Err(Error::Unsupported(
                "the straight segment meets a singularity of the system".into(),
            ));
        }
        Ok((compiled, seconds))
    }

    /// Steps 1-3 along the straight line between two points, without the test that no
    /// singularity lies between them: the real line of a bridge, which crosses a locus and is
    /// transported through a complex waypoint of its parameter
    /// ([`GeneralRoute::transport_complex_path`]).
    fn prepare_line(
        &self,
        start: &BTreeMap<Symbol, Atom>,
        end: &BTreeMap<Symbol, Atom>,
        flow: &FlowOptions,
        context: &RunContext,
        progress: &dyn Fn(&str, f64),
    ) -> Result<(CompiledAlgebraicSystem, StageSeconds)> {
        crate::symbolic_guard::enter("preparing a QCD transport")?;
        let precision = Precision::decimal(flow.digits + flow.guard_digits)?;
        let path = KinematicPath::straight_line(self.parameter, start, end)?;
        let mut seconds = StageSeconds::default();
        // The wall-clock cap and a cancellation are looked at where a stage of the segment
        // ends and the next begins: before the pullback, between the stages, and before the
        // transport. No stage is interrupted from here (the pullback has no checkpoint at
        // all), so each check stops the segment for what came during the stage before it.
        super::engine::RunControl::poll(context, "segment")?;
        let clock = Instant::now();
        let pulled = self.kinematic.pullback(&path, self.parsed.orders - 1)?;
        seconds.pullback = clock.elapsed().as_secs_f64();
        progress("pullback", seconds.pullback);
        super::engine::RunControl::poll(context, "pullback")?;
        let clock = Instant::now();
        let prepared = pulled.prepare_with_context(context)?;
        seconds.prepare = clock.elapsed().as_secs_f64();
        progress("prepare", seconds.prepare);
        super::engine::RunControl::poll(context, "prepare")?;
        let clock = Instant::now();
        let compiled = prepared.compile_with_context(precision, context)?;
        seconds.compile = clock.elapsed().as_secs_f64();
        progress("compile", seconds.compile);
        super::engine::RunControl::poll(context, "compile")?;
        Ok((compiled, seconds))
    }

    /// Step 4 on a compiled segment: transport `values` (`values[k][i]`) from the start
    /// (`lambda = 0`) to the end (`lambda = 1`).
    pub fn transport_compiled(
        &self,
        compiled: &CompiledAlgebraicSystem,
        values: &[Vec<ComplexFloat>],
        flow: &FlowOptions,
        context: &RunContext,
        seconds: StageSeconds,
    ) -> Result<Transported> {
        let seeds: BTreeMap<Symbol, RootSeed> = self
            .parsed
            .roots
            .iter()
            .map(|root| (root.symbol, RootSeed::Principal))
            .collect();
        self.transport_seeded(compiled, values, &seeds, None, true, flow, context, seconds)
            .map(|(transported, _)| transported)
    }

    /// Step 4 with the roots seeded by `seeds` at the start, from `lambda = 0` straight to
    /// `lambda = 1`, or through `via` (the real and imaginary parts of a complex waypoint)
    /// on the way; with `principal`, the roots must arrive on the principal sheet at the
    /// end. Returns the seeds of the roots' values at the end, for the next segment.
    #[allow(clippy::too_many_arguments)]
    fn transport_seeded(
        &self,
        compiled: &CompiledAlgebraicSystem,
        values: &[Vec<ComplexFloat>],
        seeds: &BTreeMap<Symbol, RootSeed>,
        via: Option<&(Rational, Rational)>,
        principal: bool,
        flow: &FlowOptions,
        context: &RunContext,
        mut seconds: StageSeconds,
    ) -> Result<(Transported, BTreeMap<Symbol, RootSeed>)> {
        crate::symbolic_guard::enter("running a QCD transport")?;
        let orders = self.parsed.orders;
        if values.len() != orders || values.iter().any(|row| row.len() != self.parsed.dimension) {
            return Err(Error::InvalidInput(format!(
                "{} boundary values need {orders} orders of {} masters",
                self.parsed.system, self.parsed.dimension
            )));
        }
        let precision = Precision::decimal(flow.digits + flow.guard_digits)?;
        let boundary = EpsilonBoundary {
            point: precision.zero(),
            leading: 0,
            coefficients: values
                .iter()
                .map(|row| row.iter().map(|v| precision.round(v)).collect())
                .collect(),
        };
        let mut waypoints = Vec::with_capacity(2);
        if let Some((re, im)) = via {
            waypoints.push(Complex::new(precision.rational(re).re, precision.rational(im).re));
        }
        waypoints.push(precision.i(1));
        let clock = Instant::now();
        let result = compiled.transport(&boundary, &waypoints, seeds, flow, context, false)?;
        seconds.transport = clock.elapsed().as_secs_f64();
        if principal {
            // The roots must arrive on the principal sheet of the destination.
            let principal_seeds: BTreeMap<Symbol, RootSeed> =
                seeds.keys().map(|&symbol| (symbol, RootSeed::Principal)).collect();
            let reference = compiled.branch_state_at(&result.branches.point, &principal_seeds)?;
            for ((_, value), (_, principal)) in result.branches.roots.iter().zip(&reference.roots) {
                let scale = precision.norm(principal);
                if precision.norm(&precision.sub(value, principal)) * 4 >= scale {
                    return Err(Error::Unsupported(
                        "the segment ends on a root sheet other than the physical one".into(),
                    ));
                }
            }
        }
        let next: BTreeMap<Symbol, RootSeed> = result
            .branches
            .roots
            .iter()
            .map(|(symbol, value)| (*symbol, RootSeed::Value(value.clone())))
            .collect();
        Ok((
            Transported {
                values: result.solution.coefficients,
                seconds,
                charts: ChartCounts::of(&result.solution.diagnostics),
                diagnostics: result.solution.diagnostics,
                bits: precision.bits,
            },
            next,
        ))
    }

    /// Transport `values` (`values[k][i]`, `eps^0..eps^5` of every master, on the physical
    /// root sheets) from `source` to `destination` along the straight segment with one
    /// series continuation at `flow.digits + flow.guard_digits` decimal digits: the four
    /// steps of the module documentation.
    ///
    /// Both points must be real and off every branch locus; the roots are seeded on the
    /// principal (`+i0`) sheet at the source and must arrive on the principal sheet at the
    /// destination, otherwise the segment is refused.
    pub fn transport(
        &self,
        source: &[Rational; 3],
        values: &[Vec<ComplexFloat>],
        destination: &[Rational; 3],
        flow: &FlowOptions,
        context: &RunContext,
    ) -> Result<Transported> {
        let (compiled, seconds) = self.compile_segment(source, destination, flow, context, &|_, _| {})?;
        self.transport_compiled(&compiled, values, flow, context, seconds)
    }

    /// Transport `values` from `source` along the straight segments through `path`
    /// (waypoints, then the destination), one [`GeneralRoute::transport`] per segment. The
    /// whole path is checked before the first segment is prepared. The stage timings and
    /// the chart counts are summed; the diagnostics are those of the last segment.
    /// `flow.max_steps` bounds the proposals of the whole path: each segment gets what the
    /// earlier ones left, and a path that uses it up fails with RustFlow's
    /// [`symbolica_amflow::Error::Limit`] "Taylor continuation step budget exhausted". (The
    /// engine's budget counts the charts built, through `context`'s progress events.)
    pub fn transport_path(
        &self,
        source: &[Rational; 3],
        values: &[Vec<ComplexFloat>],
        path: &[[Rational; 3]],
        flow: &FlowOptions,
        context: &RunContext,
    ) -> Result<Transported> {
        let Some(last) = path.last() else {
            return Err(Error::InvalidInput("an empty transport path".into()));
        };
        let mut points = vec![source.clone()];
        points.extend(path.iter().cloned());
        for pair in points.windows(2) {
            self.check_segment(&pair[0], &pair[1])?;
        }
        let mut current = values.to_vec();
        let mut seconds = StageSeconds::default();
        let mut charts = ChartCounts::default();
        let mut result = None;
        let mut segment_flow = flow.clone();
        for pair in points.windows(2) {
            let left = flow.max_steps.saturating_sub(charts.proposals);
            if left == 0 {
                return Err(Error::RustFlow(symbolica_amflow::Error::Limit(format!(
                    "Taylor continuation step budget exhausted ({} proposals over the earlier segments)",
                    charts.proposals
                ))));
            }
            segment_flow.max_steps = left;
            let step = self.transport(&pair[0], &current, &pair[1], &segment_flow, context)?;
            seconds.pullback += step.seconds.pullback;
            seconds.prepare += step.seconds.prepare;
            seconds.compile += step.seconds.compile;
            seconds.transport += step.seconds.transport;
            charts = charts.plus(step.charts);
            current = step.values.clone();
            result = Some(step);
        }
        let mut result = result.expect("at least one segment");
        debug_assert!(points.last() == Some(last));
        result.seconds = seconds;
        result.charts = charts;
        Ok(result)
    }
}

/// A point of complex kinematics: real and imaginary parts.
type ComplexPoint<'a> = (&'a [Rational; 3], &'a [Rational; 3]);

/// One preparation of a path through complex kinematics.
enum PathStep<'a> {
    /// The straight segment between two points, prepared on its own line (with Gaussian
    /// coefficients where a point is complex).
    Segment(ComplexPoint<'a>, ComplexPoint<'a>),
    /// A bridge: the real line from `w` to `w2`, through the complex waypoint `lambda` of its
    /// parameter (the bridge's vertex `w + lambda (w2 - w)`).
    Bridge(&'a [Rational; 3], (Rational, Rational), &'a [Rational; 3]),
}

/// `lambda` (real and imaginary parts) with `vertex = w + lambda (w2 - w)`, when `w` and
/// `w2` are real and distinct, `vertex` is not real, and it lies on their complex line: the
/// vertex of a bridge of [`super::singular::complex_path`].
fn bridge_parameter(w: ComplexPoint, vertex: ComplexPoint, w2: ComplexPoint) -> Option<(Rational, Rational)> {
    if w.1.iter().chain(w2.1).any(|x| !x.is_zero()) || vertex.1.iter().all(Rational::is_zero) {
        return None;
    }
    let v = (0..3).find(|&v| w2.0[v] != w.0[v])?;
    let across = &w2.0[v] - &w.0[v];
    let lambda = (&(&vertex.0[v] - &w.0[v]) / &across, &vertex.1[v] / &across);
    (0..3)
        .all(|u| {
            let across = &w2.0[u] - &w.0[u];
            vertex.0[u] == &w.0[u] + &(&lambda.0 * &across) && vertex.1[u] == &lambda.1 * &across
        })
        .then_some(lambda)
}

impl GeneralRoute {
    /// Transport `values` from the real `source` along the straight segments through
    /// `path`, whose points have the imaginary parts `imaginary` (one per point; the
    /// destination is real): a path through complex kinematics
    /// ([`super::singular::complex_path`]). The whole path is checked before the first
    /// segment is prepared; the roots start on the principal sheets, are seeded on every
    /// later segment with the values the one before arrived at, and must arrive on the
    /// principal sheets at the destination. Budget and timings as for
    /// [`GeneralRoute::transport_path`].
    ///
    /// A bridge (a complex point between two real ones, on their complex line
    /// `w + lambda (w2 - w)`, as [`super::singular::complex_path`] builds them) is prepared
    /// once on the real line from `w` to `w2`, which crosses the locus, and transported
    /// through the waypoint `lambda` of the line's parameter: the same two segments, with the
    /// exact preparation of a real line (rational coefficients) instead of that of two
    /// complex lines (Gaussian coefficients, the imaginary unit one more variable of the
    /// exact rational functions: hours for a two-loop segment). Other segments are prepared
    /// on their own lines ([`GeneralRoute::transport_complex_segments`]).
    pub fn transport_complex_path(
        &self,
        source: &[Rational; 3],
        values: &[Vec<ComplexFloat>],
        path: &[[Rational; 3]],
        imaginary: &[[Rational; 3]],
        flow: &FlowOptions,
        context: &RunContext,
    ) -> Result<Transported> {
        self.transport_complex(source, values, path, imaginary, true, flow, context)
    }

    /// [`GeneralRoute::transport_complex_path`] with every segment prepared on its own line,
    /// bridges included: complex segments with Gaussian coefficients. A check of the
    /// bridges' real lines (seconds at one loop, hours at two).
    pub fn transport_complex_segments(
        &self,
        source: &[Rational; 3],
        values: &[Vec<ComplexFloat>],
        path: &[[Rational; 3]],
        imaginary: &[[Rational; 3]],
        flow: &FlowOptions,
        context: &RunContext,
    ) -> Result<Transported> {
        self.transport_complex(source, values, path, imaginary, false, flow, context)
    }

    #[allow(clippy::too_many_arguments)]
    fn transport_complex(
        &self,
        source: &[Rational; 3],
        values: &[Vec<ComplexFloat>],
        path: &[[Rational; 3]],
        imaginary: &[[Rational; 3]],
        bridges: bool,
        flow: &FlowOptions,
        context: &RunContext,
    ) -> Result<Transported> {
        if path.is_empty() || imaginary.len() != path.len() {
            return Err(Error::InvalidInput(
                "a path through complex kinematics needs the imaginary part of every point".into(),
            ));
        }
        let zero: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
        let mut points: Vec<ComplexPoint> = vec![(source, &zero)];
        points.extend(path.iter().zip(imaginary));
        if points.last().is_some_and(|last| last.1.iter().any(|x| !x.is_zero())) {
            return Err(Error::InvalidInput("a path through complex kinematics ends at a real point".into()));
        }
        for pair in points.windows(2) {
            self.check_complex_segment(pair[0], pair[1])?;
        }
        let mut steps = Vec::new();
        let mut k = 0;
        while k + 1 < points.len() {
            match points
                .get(k + 2)
                .filter(|_| bridges)
                .and_then(|&w2| bridge_parameter(points[k], points[k + 1], w2))
            {
                Some(lambda) => {
                    steps.push(PathStep::Bridge(points[k].0, lambda, points[k + 2].0));
                    k += 2;
                }
                None => {
                    steps.push(PathStep::Segment(points[k], points[k + 1]));
                    k += 1;
                }
            }
        }
        let mut seeds: BTreeMap<Symbol, RootSeed> =
            self.parsed.roots.iter().map(|root| (root.symbol, RootSeed::Principal)).collect();
        let mut current = values.to_vec();
        let mut seconds = StageSeconds::default();
        let mut charts = ChartCounts::default();
        let mut result = None;
        let mut segment_flow = flow.clone();
        let last = steps.len() - 1;
        for (k, step) in steps.iter().enumerate() {
            let left = flow.max_steps.saturating_sub(charts.proposals);
            if left == 0 {
                return Err(Error::RustFlow(symbolica_amflow::Error::Limit(format!(
                    "Taylor continuation step budget exhausted ({} proposals over the earlier segments)",
                    charts.proposals
                ))));
            }
            segment_flow.max_steps = left;
            let (compiled, stage, via) = match step {
                PathStep::Segment(a, b) => {
                    let (compiled, stage) = self.compile_complex_segment(*a, *b, &segment_flow, context, &|_, _| {})?;
                    (compiled, stage, None)
                }
                PathStep::Bridge(w, lambda, w2) => {
                    let (start, end) = (self.coordinates(w), self.coordinates(w2));
                    let (compiled, stage) = self.prepare_line(&start, &end, &segment_flow, context, &|_, _| {})?;
                    (compiled, stage, Some(lambda))
                }
            };
            let (step, next) =
                self.transport_seeded(&compiled, &current, &seeds, via, k == last, &segment_flow, context, stage)?;
            seconds.pullback += step.seconds.pullback;
            seconds.prepare += step.seconds.prepare;
            seconds.compile += step.seconds.compile;
            seconds.transport += step.seconds.transport;
            charts = charts.plus(step.charts);
            current = step.values.clone();
            seeds = next;
            result = Some(step);
        }
        let mut result = result.expect("at least one segment");
        result.seconds = seconds;
        result.charts = charts;
        Ok(result)
    }
}

/// Agreement of two coefficient tables, `a[k][i]` against `b[k][i]`.
#[derive(Clone, Debug, Serialize)]
pub struct Agreement {
    /// `min over (k, i) of -log10(|a - b| / max(1, |b|))`: digits agreeing in the
    /// convention of verified digits.
    pub digits: f64,
    /// `min over (k, i) of -log10(|a - b| / max_k' |b_(k', i)|)`: digits relative to the
    /// size of each master.
    pub digits_master_scale: f64,
    /// The same per order `k`.
    pub digits_per_order: Vec<f64>,
    /// `(order, master)` of the worst coefficient.
    pub worst: (usize, usize),
    /// Number of coefficients compared that are not both exactly zero.
    pub compared: usize,
}

/// Compare transported values with reference values.
pub fn agreement(a: &[Vec<ComplexFloat>], b: &[Vec<ComplexFloat>], precision: Precision) -> Agreement {
    let orders = a.len().min(b.len());
    let masters = a.first().map_or(0, Vec::len);
    let norm = |x: &ComplexFloat| precision.norm(x).to_f64();
    let scale: Vec<f64> = (0..masters)
        .map(|i| (0..orders).map(|k| norm(&b[k][i])).fold(0.0, f64::max))
        .collect();
    let mut digits = f64::INFINITY;
    let mut digits_master_scale = f64::INFINITY;
    let mut digits_per_order = vec![f64::INFINITY; orders];
    let mut worst = (0, 0);
    let mut compared = 0;
    for k in 0..orders {
        for i in 0..masters {
            let reference = norm(&b[k][i]);
            let difference = norm(&precision.sub(&a[k][i], &b[k][i]));
            if reference == 0.0 && difference == 0.0 {
                continue;
            }
            compared += 1;
            let d = -(difference / reference.max(1.0)).log10();
            if d < digits {
                digits = d;
                worst = (k, i);
            }
            digits_per_order[k] = digits_per_order[k].min(d);
            if scale[i] > 0.0 {
                digits_master_scale = digits_master_scale.min(-(difference / scale[i]).log10());
            }
        }
    }
    Agreement {
        digits,
        digits_master_scale,
        digits_per_order,
        worst,
        compared,
    }
}

/// `values[i][k]` of a grid record as `out[k][i]` at `bits` binary digits.
pub fn grid_values(record: &super::grid::GridRecord, bits: u32) -> Vec<Vec<ComplexFloat>> {
    let orders = record.values.first().map_or(0, Vec::len);
    (0..orders)
        .map(|k| {
            record
                .values
                .iter()
                .map(|row| Complex::new(row[k].re.to_float(bits), row[k].im.to_float(bits)))
                .collect()
        })
        .collect()
}

/// A zero of the right precision, for callers that build tables by hand.
pub fn zero(bits: u32) -> ComplexFloat {
    Complex::new(Float::with_val(bits, 0), Float::with_val(bits, 0))
}

#[cfg(test)]
mod tests {
    use std::sync::{Arc, Mutex};

    use symbolica_amflow::{CancellationToken, Progress};

    use super::*;
    use crate::masters::banks::Mass;
    use crate::masters::release::grid_point;

    /// The stages of one one-loop segment as they end, and the checks between them
    /// ([`super::super::engine::RunControl::poll`]: the wall-clock cap, a cancelled monitor).
    /// `cancel_after`: the stage after whose end the check cancels the run.
    fn stages(cancel_after: Option<&'static str>) -> (Vec<String>, bool) {
        let route = GeneralRoute::at_mass_ratio(System::OneLoop, &Mass::Top.pp4()).unwrap();
        let log = Arc::new(Mutex::new(Vec::<String>::new()));
        let cancellation = CancellationToken::default();
        let flag = cancellation.flag();
        let checks = log.clone();
        let context = RunContext {
            cancellation,
            progress: Some(Arc::new(move |event| {
                if let Progress::Stage { name } = event {
                    let mut log = checks.lock().unwrap();
                    // a check of ours follows the end of its stage (RustFlow announces
                    // stages of its own inside them)
                    if name == "segment" || log.last().is_some_and(|last| *last == format!("end {name}")) {
                        log.push(format!("check {name}"));
                        if cancel_after == Some(name.as_str()) {
                            flag.store(true, std::sync::atomic::Ordering::Relaxed);
                        }
                    }
                }
            })),
        };
        let flow = FlowOptions {
            digits: 30,
            guard_digits: 10,
            series_order: 60,
            ..Default::default()
        };
        let ends = log.clone();
        let compiled = route.compile_segment(
            &grid_point(Mass::Top, 999, 6),
            &grid_point(Mass::Top, 1001, 6),
            &flow,
            &context,
            &|stage, _| ends.lock().unwrap().push(format!("end {stage}")),
        );
        let log = log.lock().unwrap().clone();
        (log, compiled.is_ok())
    }

    #[test]
    fn the_stages_of_a_segment_are_separated_by_checks() {
        crate::masters::test_support::symbolic(|| {
            let (log, compiled) = stages(None);
            assert!(compiled);
            let expected = ["check segment", "end pullback", "check pullback", "end prepare", "check prepare", "end compile", "check compile"];
            assert_eq!(log, expected);
            // a cap or a cancellation that comes during a stage stops the segment at the end of
            // that stage: the next stage is not started
            for (stage, last) in [("pullback", "check pullback"), ("prepare", "check prepare"), ("compile", "check compile")] {
                let (log, compiled) = stages(Some(stage));
                assert!(!compiled, "{stage}: {log:?}");
                assert_eq!(log.last().map(String::as_str), Some(last), "{log:?}");
            }
        });
    }
}
