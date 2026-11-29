//! Precision control of `MatrixElement` with mock providers whose error depends on the
//! requested tolerance: which points are asked again, the flags, the error estimates,
//! failures, the interference floor, and the input checks of the evaluator.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use pp_hj::kinematics::KinematicsBatch;
use pp_hj::matrix_element::{
    AlphaS, DEFAULT_INTERFERENCE_FLOOR, EstimatedFormFactors, FnProvider, FormFactorProvider,
    HelicitySelection, MatrixElement, PrecisionControl, Term, provider_may_parallelise,
};
use pp_hj::params::Parameters;
use pp_hj::symbolica::domains::float::Complex;
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error, FormFactors, heft};

const N: usize = 12;

/// What a mock returns at one point: the relative error for a requested tolerance and
/// the number of earlier requests of that point, or an error.
type Behaviour = dyn Fn(usize, f64, usize) -> Result<f64, String> + Send + Sync;

/// A provider with HEFT-shaped form factors (times `factor`) and a programmable error.
/// Points are identified by their `s`, so that sub-batches can be mapped back to the
/// batch. With `per_point = false` a failing point fails the whole call, as providers
/// that only implement `form_factors_estimated` do.
struct Mock {
    behaviour: Box<Behaviour>,
    factor: Complex<f64>,
    per_point: bool,
    /// Every call: the batch indices and tolerances it contained.
    calls: Mutex<Vec<Vec<(usize, f64)>>>,
    counts: Mutex<BTreeMap<usize, usize>>,
}

impl Mock {
    fn new(
        behaviour: impl Fn(usize, f64, usize) -> Result<f64, String> + Send + Sync + 'static,
    ) -> Self {
        Self {
            behaviour: Box::new(behaviour),
            factor: Complex::new(1.0, 0.0),
            per_point: true,
            calls: Mutex::new(Vec::new()),
            counts: Mutex::new(BTreeMap::new()),
        }
    }

    fn with_factor(mut self, factor: Complex<f64>) -> Self {
        self.factor = factor;
        self
    }

    fn batch_level(mut self) -> Self {
        self.per_point = false;
        self
    }

    fn calls(&self) -> Vec<Vec<(usize, f64)>> {
        self.calls.lock().unwrap().clone()
    }

    /// The batch indices of every call.
    fn requested(&self) -> Vec<Vec<usize>> {
        self.calls()
            .iter()
            .map(|call| call.iter().map(|(index, _)| *index).collect())
            .collect()
    }

    fn one(
        &self,
        points: &KinematicsBatch<f64>,
        k: usize,
        tolerance: f64,
    ) -> Result<EstimatedFormFactors<f64>, Error> {
        let index = id(points.s[k]);
        let count = {
            let mut counts = self.counts.lock().unwrap();
            let entry = counts.entry(index).or_insert(0);
            *entry += 1;
            *entry - 1
        };
        let relative_error = (self.behaviour)(index, tolerance, count).map_err(Error::Accuracy)?;
        let f = heft::form_factors(&points.get(k));
        let values = f.values.map(|z| {
            Complex::new(
                z.re * self.factor.re - z.im * self.factor.im,
                z.re * self.factor.im + z.im * self.factor.re,
            )
        });
        Ok(EstimatedFormFactors {
            form_factors: FormFactors { values },
            relative_error,
        })
    }
}

/// The batch index encoded in `s` (see [`batch`]).
fn id(s: f64) -> usize {
    ((s / 1.0e5).round() as usize) - 10
}

fn batch(parameters: &Parameters) -> KinematicsBatch<f64> {
    let mh2 = parameters.mh2();
    let s: Vec<f64> = (0..N).map(|i| 1.0e5 * (10 + i) as f64).collect();
    let t: Vec<f64> = s
        .iter()
        .enumerate()
        .map(|(i, s)| -(s - mh2) * (0.1 + 0.07 * i as f64))
        .collect();
    KinematicsBatch::from_s_t(s, t, mh2).unwrap()
}

impl FormFactorProvider for Mock {
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> pp_hj::Result<Vec<FormFactors<f64>>> {
        let tolerance = vec![1e-10; points.len()];
        Ok(self
            .form_factors_estimated(contribution, points, &tolerance)?
            .into_iter()
            .map(|e| e.form_factors)
            .collect())
    }

    fn form_factors_estimated(
        &self,
        _contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> pp_hj::Result<Vec<EstimatedFormFactors<f64>>> {
        self.calls.lock().unwrap().push(
            (0..points.len())
                .map(|k| (id(points.s[k]), tolerance[k]))
                .collect(),
        );
        (0..points.len())
            .map(|k| {
                self.one(points, k, tolerance[k])
                    .map_err(|error| Error::Accuracy(format!("point {k}: {error}")))
            })
            .collect()
    }

    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> pp_hj::Result<Vec<pp_hj::Result<EstimatedFormFactors<f64>>>> {
        if !self.per_point {
            // The trait's default: bisection over form_factors_estimated.
            return default_per_point(self, contribution, points, tolerance);
        }
        self.calls.lock().unwrap().push(
            (0..points.len())
                .map(|k| (id(points.s[k]), tolerance[k]))
                .collect(),
        );
        Ok((0..points.len())
            .map(|k| self.one(points, k, tolerance[k]))
            .collect())
    }
}

/// Calls the provided default implementation of `form_factors_estimated_per_point`.
fn default_per_point(
    mock: &Mock,
    contribution: Contribution,
    points: &KinematicsBatch<f64>,
    tolerance: &[f64],
) -> pp_hj::Result<Vec<pp_hj::Result<EstimatedFormFactors<f64>>>> {
    struct Wrapper<'a>(&'a Mock);
    impl FormFactorProvider for Wrapper<'_> {
        fn form_factors(
            &self,
            contribution: Contribution,
            points: &KinematicsBatch<f64>,
        ) -> pp_hj::Result<Vec<FormFactors<f64>>> {
            self.0.form_factors(contribution, points)
        }
        fn form_factors_estimated(
            &self,
            contribution: Contribution,
            points: &KinematicsBatch<f64>,
            tolerance: &[f64],
        ) -> pp_hj::Result<Vec<EstimatedFormFactors<f64>>> {
            self.0
                .form_factors_estimated(contribution, points, tolerance)
        }
    }
    Wrapper(mock).form_factors_estimated_per_point(contribution, points, tolerance)
}

fn engine(parameters: &Parameters, mocks: &[(Contribution, Arc<Mock>)]) -> MatrixElement {
    let mut engine = MatrixElement::new(parameters.clone());
    for (contribution, mock) in mocks {
        engine = engine.with_provider(*contribution, mock.clone());
    }
    engine
}

const TARGET: f64 = 1e-5;
/// The first tolerance: `initial_share * target`.
const FIRST: f64 = 0.25 * TARGET;

#[test]
fn providers_meeting_their_tolerance_are_asked_once() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    assert_eq!(engine.precision_target(), TARGET);
    let detailed = engine
        .evaluate_detailed(
            &[
                Term::pair(Contribution::EwW, Contribution::EwW),
                Term::heft_squared(),
            ],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.all_met());
    assert!(detailed.rounds.is_empty());
    assert_eq!(detailed.rerequested_points(), 0);
    let calls = mock.calls();
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].len(), N);
    assert!(calls[0].iter().all(|(_, tolerance)| *tolerance == FIRST));
    // Error estimate of |A|^2: 2 eps + eps^2 relative, plus rounding.
    let term = &detailed.terms[0];
    for i in 0..N {
        let relative = term.errors[i] / term.values[i];
        let eps = 0.5 * FIRST;
        assert!(
            relative >= 2.0 * eps && relative < 2.0 * eps * (1.0 + 1e-6),
            "point {i}: {relative}"
        );
        assert_eq!(term.scales[i], term.values[i]);
        assert!(term.target_met[i]);
    }
    // HEFT is exact: only rounding.
    assert!(
        detailed.terms[1]
            .relative_errors()
            .iter()
            .all(|r| *r < 1e-14)
    );
    let report = &detailed.contributions[&Contribution::EwW];
    assert!(report.rerequests.iter().all(|&n| n == 0));
    assert!(report.relative_errors.iter().all(|&e| e == 0.5 * FIRST));
}

#[test]
fn exactly_the_points_above_the_target_are_asked_again() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // Points 3 and 7 report 1e-4 at the first request (the term then misses the target by
    // a factor 20), then meet whatever they are asked.
    let mock = Arc::new(Mock::new(|index, tolerance, count| {
        Ok(if (index == 3 || index == 7) && count == 0 {
            1e-4
        } else {
            0.5 * tolerance
        })
    }));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let term = Term::pair(Contribution::EwW, Contribution::EwW);
    let detailed = engine
        .evaluate_detailed(
            std::slice::from_ref(&term),
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.all_met(), "{:?}", detailed.target_met);
    let requested = mock.requested();
    assert_eq!(requested.len(), 2);
    assert_eq!(requested[1], vec![3, 7]);
    assert_eq!(detailed.rounds.len(), 1);
    assert_eq!(detailed.rounds[0].points[&Contribution::EwW], 2);
    assert!(detailed.rounds[0].failed.is_empty());
    let report = &detailed.contributions[&Contribution::EwW];
    for i in 0..N {
        let expected = u32::from(i == 3 || i == 7);
        assert_eq!(report.rerequests[i], expected, "point {i}");
    }
    // The tolerance of the re-request: the smaller of the previous tolerance and the
    // estimate (here the tolerance, 2.5e-6, which the provider missed) times the ratio
    // that brings the term to safety * target = 5e-6, i.e. 2 eps (1 + eps) = 5e-6 to
    // first order: a strictly tighter request, scaled by the observed shortfall.
    let tolerance = mock.calls()[1][0].1;
    let expected = FIRST * (0.5 * TARGET) / (2.0 * 1e-4 * (1.0 + 1e-4));
    assert!(
        (tolerance / expected - 1.0).abs() < 1e-3,
        "{tolerance} vs {expected}"
    );
    assert_eq!(report.tolerances[3], tolerance);
    assert_eq!(report.tolerances[0], FIRST);
    let relative = detailed.terms[0].relative_errors();
    assert!(relative[3] < 0.5 * TARGET && relative[7] < 0.5 * TARGET);
    // The values API agrees with the detailed one.
    let values = engine
        .evaluate(
            std::slice::from_ref(&term),
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert_eq!(values[0], detailed.terms[0].values);
}

#[test]
fn a_point_that_needs_two_rerequests_gets_exactly_two() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // Point 5: 1e-4, then 1e-5 (better, still too large: the term is at 2e-5), then it
    // meets its tolerance.
    let mock = Arc::new(Mock::new(|index, tolerance, count| {
        Ok(match (index, count) {
            (5, 0) => 1e-4,
            (5, 1) => 1e-5,
            _ => 0.5 * tolerance,
        })
    }));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let detailed = engine
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.all_met());
    assert_eq!(mock.requested(), vec![(0..N).collect(), vec![5], vec![5]]);
    assert_eq!(detailed.rounds.len(), 2);
    let report = &detailed.contributions[&Contribution::EwW];
    assert_eq!(report.rerequests[5], 2);
    assert_eq!(report.rerequests.iter().sum::<u32>(), 2);
    let calls = mock.calls();
    assert!(calls[2][0].1 < calls[1][0].1, "the tolerance tightens");
    assert!(report.relative_errors[5] <= calls[2][0].1);
}

#[test]
fn a_point_that_cannot_meet_the_target_keeps_its_best_value_and_is_flagged() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // Point 2 never gets below 1e-3; asking again does not help (stagnation).
    let mock = Arc::new(Mock::new(|index, tolerance, _| {
        Ok(if index == 2 { 1e-3 } else { 0.5 * tolerance })
    }));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let term = Term::pair(Contribution::EwW, Contribution::EwW);
    let detailed = engine
        .evaluate_detailed(
            std::slice::from_ref(&term),
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    for i in 0..N {
        assert_eq!(detailed.target_met[i], i != 2, "point {i}");
        assert!(detailed.failures[i].is_none());
    }
    // Asked once more, then given up: no estimate improvement below 0.9 of the previous.
    assert_eq!(mock.requested(), vec![(0..N).collect(), vec![2]]);
    assert_eq!(detailed.contributions[&Contribution::EwW].rerequests[2], 1);
    let relative = detailed.terms[0].relative_errors()[2];
    assert!(
        (relative / (2e-3 * (1.0 + 5e-4)) - 1.0).abs() < 1e-6,
        "{relative}"
    );
    assert!(!detailed.terms[0].target_met[2]);
    // The values API still returns the (best) value.
    let values = engine
        .evaluate(
            &[term],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert_eq!(values[0][2], detailed.terms[0].values[2]);
    assert!(values[0][2] > 0.0);
}

#[test]
fn a_failing_point_is_isolated_by_bisection_and_reported() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // A provider that fails its whole batch whenever point 4 is in it. (The factor i
    // makes the EwW amplitude real, so that its interference with HEFT is maximal and no
    // point is asked again.)
    let mock = Arc::new(
        Mock::new(|index, tolerance, _| {
            if index == 4 {
                Err("no boundary reaches this point".into())
            } else {
                Ok(0.5 * tolerance)
            }
        })
        .with_factor(Complex::new(0.0, 1.0))
        .batch_level(),
    );
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let terms = [
        Term::pair(Contribution::EwW, Contribution::Heft),
        Term::heft_squared(),
    ];
    let detailed = engine
        .evaluate_detailed(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    for i in 0..N {
        if i == 4 {
            let failure = detailed.failures[4].as_ref().expect("point 4 failed");
            assert_eq!(failure.contribution, Some(Contribution::EwW));
            let message = failure.error.to_string();
            assert!(
                message.contains("EwW at point 4") && message.contains("no boundary"),
                "{message}"
            );
            // The mock names the point of its one-point sub-batch ("point 0: ", as the
            // electroweak provider does); the bisection removes that prefix, so the
            // message carries the caller's index only (CORE2 verifier: "EwW at point 6:
            // point 0: ...").
            assert!(!message.contains("point 0"), "{message}");
            assert!(matches!(&failure.error, Error::Accuracy(_)));
            assert!(!detailed.target_met[4]);
            assert!(detailed.terms[0].values[4].is_nan());
            // The term without the failed contribution is still evaluated.
            assert!(detailed.terms[1].values[4] > 0.0 && detailed.terms[1].target_met[4]);
        } else {
            assert!(
                detailed.failures[i].is_none() && detailed.target_met[i],
                "point {i}"
            );
        }
    }
    // Bisection: whole batch, halves, ..., down to point 4 alone; never a re-request.
    let requested = mock.requested();
    assert_eq!(requested[0], (0..N).collect::<Vec<_>>());
    assert!(requested.contains(&vec![4]));
    // Every other point was obtained exactly once, in a call that succeeded.
    let successful: Vec<usize> = requested
        .iter()
        .filter(|call| !call.contains(&4))
        .flatten()
        .copied()
        .collect();
    let mut sorted = successful.clone();
    sorted.sort_unstable();
    assert_eq!(sorted, (0..N).filter(|&i| i != 4).collect::<Vec<_>>());
    assert!(requested.len() <= 2 * (N as f64).log2().ceil() as usize + 1);
    assert!(detailed.rounds.is_empty());
    // The values API reports the failure with the contribution and the point.
    let error = engine
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap_err();
    assert!(
        matches!(&error, Error::Accuracy(m) if m.contains("EwW at point 4")),
        "{error}"
    );
}

#[test]
fn non_finite_or_invalid_provider_output_is_a_failure_naming_the_point() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // NaN form factors at point 6 (a factor NaN) are caught.
    let nan = Arc::new(
        Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)).with_factor(Complex::new(f64::NAN, 0.0)),
    );
    let engine_nan = engine(&parameters, &[(Contribution::EwZ, nan)]);
    let error = engine_nan
        .evaluate(
            &[Term::pair(Contribution::EwZ, Contribution::Heft)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap_err();
    assert!(
        matches!(&error, Error::Accuracy(m) if m.contains("EwZ at point 0") && m.contains("non-finite form factor")),
        "{error}"
    );
    // The plain form-factor entry point checks as well.
    assert!(matches!(
        engine_nan.form_factors(Contribution::EwZ, &points),
        Err(Error::Accuracy(m)) if m.contains("EwZ") && m.contains("point 0")
    ));
    // An invalid error estimate (NaN, negative) at point 9.
    let invalid = Arc::new(Mock::new(|index, tolerance, _| {
        Ok(if index == 9 {
            f64::NAN
        } else {
            0.5 * tolerance
        })
    }));
    let detailed = engine(&parameters, &[(Contribution::EwW, invalid)])
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let failure = detailed.failures[9].as_ref().unwrap();
    assert!(failure.error.to_string().contains("invalid error estimate"));
    assert_eq!(detailed.failures.iter().flatten().count(), 1);
}

#[test]
fn an_infinite_estimate_is_asked_again_with_a_blind_tightening() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    let mock = Arc::new(Mock::new(|index, tolerance, count| {
        Ok(if index == 1 && count == 0 {
            f64::INFINITY
        } else {
            0.5 * tolerance
        })
    }));
    let detailed = engine(&parameters, &[(Contribution::EwW, mock.clone())])
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.all_met());
    let calls = mock.calls();
    assert_eq!(calls.len(), 2);
    assert_eq!(calls[1], vec![(1, FIRST * 1e-3)]);
}

#[test]
fn only_the_dominant_contribution_is_asked_again() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // |EwW + EwZ|^2: at point 1 the W error dominates, at point 8 the Z error does.
    let w = Arc::new(Mock::new(|index, tolerance, count| {
        Ok(if index == 1 && count == 0 {
            1e-4
        } else {
            1e-3 * tolerance
        })
    }));
    let z = Arc::new(
        Mock::new(|index, tolerance, count| {
            Ok(if index == 8 && count == 0 {
                1e-4
            } else {
                1e-3 * tolerance
            })
        })
        .with_factor(Complex::new(0.7, 0.2)),
    );
    let engine = engine(
        &parameters,
        &[
            (Contribution::EwW, w.clone()),
            (Contribution::EwZ, z.clone()),
        ],
    );
    let detailed = engine
        .evaluate_detailed(
            &[Term::ew_squared()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.all_met());
    assert_eq!(w.requested(), vec![(0..N).collect(), vec![1]]);
    assert_eq!(z.requested(), vec![(0..N).collect(), vec![8]]);
    assert_eq!(detailed.rounds.len(), 1);
    assert_eq!(detailed.rounds[0].points[&Contribution::EwW], 1);
    assert_eq!(detailed.rounds[0].points[&Contribution::EwZ], 1);
    assert_eq!(detailed.contributions[&Contribution::EwZ].rerequests[1], 0);
    assert_eq!(detailed.contributions[&Contribution::EwW].rerequests[8], 0);
}

#[test]
fn a_vanishing_interference_is_measured_against_the_floor() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // Real HEFT-shaped form factors under the imaginary EwW prefactor: the amplitude is
    // HEFT times an imaginary constant, so 2 Re(A_W conj(A_HEFT)) vanishes.
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let term = Term::pair(Contribution::EwW, Contribution::Heft);
    let squares = [
        Term::pair(Contribution::EwW, Contribution::EwW),
        Term::heft_squared(),
    ];
    let mut all = vec![term.clone()];
    all.extend(squares.iter().cloned());
    let detailed = engine
        .evaluate_detailed(&all, &points, AlphaS::Reference, HelicitySelection::Summed)
        .unwrap();
    assert!(detailed.all_met());
    let (interference, w2, h2) = (&detailed.terms[0], &detailed.terms[1], &detailed.terms[2]);
    for i in 0..N {
        let bound = 2.0 * (w2.values[i] * h2.values[i]).sqrt();
        assert!(interference.values[i].abs() < 1e-12 * bound, "point {i}");
        // The scale is eta times the Cauchy-Schwarz bound.
        assert!(
            (interference.scales[i] / (DEFAULT_INTERFERENCE_FLOOR * bound) - 1.0).abs() < 1e-12
        );
        // The first error, 2 eps_W |A_W| |A_HEFT| = eps_W * bound with eps_W = 1.25e-6, is
        // 1.25e-4 of the scale: the point was asked again.
        assert!(interference.errors[i] <= TARGET * interference.scales[i]);
    }
    assert_eq!(mock.requested().len(), 2);
    assert_eq!(mock.requested()[1], (0..N).collect::<Vec<_>>());
    // With eta = 1 the scale is the bound itself and the first answers suffice.
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let loose = engine_with(
        &parameters,
        mock.clone(),
        PrecisionControl {
            interference_floor: 1.0,
            ..PrecisionControl::default()
        },
    );
    let detailed = loose
        .evaluate_detailed(&all, &points, AlphaS::Reference, HelicitySelection::Summed)
        .unwrap();
    assert!(detailed.all_met());
    assert_eq!(mock.requested().len(), 1);
}

fn engine_with(
    parameters: &Parameters,
    mock: Arc<Mock>,
    control: PrecisionControl,
) -> MatrixElement {
    MatrixElement::new(parameters.clone())
        .with_provider(Contribution::EwW, mock)
        .with_precision_control(control)
        .unwrap()
}

#[test]
fn per_helicity_terms_use_the_moduli_and_the_gram_bound() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    // At the suppressed class l1 = l2 = -l4 the HEFT-shaped amplitude is about
    // (mh2/s)^2 of the others, while the provider's error bound is a Gram-norm bound:
    // the per-helicity term needs a much smaller tolerance than the summed one.
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let engine = engine(&parameters, &[(Contribution::EwW, mock.clone())]);
    let suppressed = HelicityConfiguration::new(1, 1, -1).unwrap();
    let detailed = engine
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Configuration(suppressed),
        )
        .unwrap();
    assert!(detailed.all_met());
    let calls = mock.calls();
    assert_eq!(
        calls.len(),
        2,
        "the suppressed class needs a second request"
    );
    assert!(
        calls[1]
            .iter()
            .all(|(_, tolerance)| *tolerance < 1e-3 * FIRST)
    );
    // The class that carries the amplitude (+++, s^2 of s^4 + mh2^4 + t^4 + u^4) is met
    // at the first request.
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let detailed = engine_with(&parameters, mock.clone(), PrecisionControl::default())
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Configuration(HelicityConfiguration::new(1, 1, 1).unwrap()),
        )
        .unwrap();
    assert!(detailed.all_met());
    assert_eq!(mock.calls().len(), 1);
}

#[test]
fn heft_per_helicity_values_avoid_the_cancellation_at_high_energy() {
    // The suppressed HEFT class at 100 TeV: from the closed form, accurate; its error
    // estimate is rounding only.
    let parameters = Parameters::default();
    let mh2 = parameters.mh2();
    let (s, t) = (1.0e10, -3.0e9);
    let points = KinematicsBatch::from_s_t(vec![s], vec![t], mh2).unwrap();
    let engine = MatrixElement::new(parameters.clone());
    let suppressed = HelicityConfiguration::new(1, 1, -1).unwrap();
    let detailed = engine
        .evaluate_detailed(
            &[Term::heft_squared()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Configuration(suppressed),
        )
        .unwrap();
    let k = points.get(0);
    // (24/256) (stu/8) |prefactor K|^2 with K = -4 mh2^2/(stu).
    let prefactor = parameters.prefactor(Contribution::Heft);
    let stu = k.s * k.t * k.u;
    let kk = 4.0 * mh2 * mh2 / stu;
    let expected = 24.0 / 256.0 * stu / 8.0 * (prefactor.re * kk).powi(2);
    let value = detailed.terms[0].values[0];
    assert!(
        (value / expected - 1.0).abs() < 1e-14,
        "{value} vs {expected}"
    );
    assert!(detailed.terms[0].relative_errors()[0] < 1e-14);
    assert!(detailed.all_met());
    // The eight configurations still add up to the summed value.
    let summed = engine
        .evaluate(
            &[Term::heft_squared()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap()[0][0];
    let total: f64 = HelicityConfiguration::ALL
        .iter()
        .map(|h| {
            engine
                .evaluate(
                    &[Term::heft_squared()],
                    &points,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(*h),
                )
                .unwrap()[0][0]
        })
        .sum();
    assert!((total / summed - 1.0).abs() < 1e-14);
}

#[test]
fn settings_are_validated() {
    let parameters = Parameters::default();
    let engine = MatrixElement::new(parameters);
    for bad in [0.0, -1e-5, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            engine.clone().with_precision_target(bad),
            Err(Error::InvalidInput(_))
        ));
    }
    let mut changed = engine.clone().with_precision_target(1e-8).unwrap();
    assert_eq!(changed.precision_target(), 1e-8);
    changed.set_precision_target(3e-3).unwrap();
    assert_eq!(changed.precision_control().target, 3e-3);
    assert!(changed.set_precision_target(-1.0).is_err());
    assert_eq!(changed.precision_target(), 3e-3);
    for control in [
        PrecisionControl {
            interference_floor: 0.0,
            ..PrecisionControl::default()
        },
        PrecisionControl {
            safety: 1.5,
            ..PrecisionControl::default()
        },
        PrecisionControl {
            tolerance_floor: f64::NAN,
            ..PrecisionControl::default()
        },
        PrecisionControl {
            initial_share: -0.1,
            ..PrecisionControl::default()
        },
    ] {
        assert!(engine.clone().with_precision_control(control).is_err());
    }
    assert!(engine.clone().with_threads(0).is_err());
    assert_eq!(engine.clone().with_threads(3).unwrap().threads(), 3);
    assert_eq!(engine.threads(), 1);
    assert!(engine.clone().with_closure_tolerance(0.0).is_err());
}

#[test]
fn invariant_input_is_checked_for_closure_mass_and_finiteness() {
    // At MH = 125.09, whose square is typed below as a decimal.
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let mh2 = parameters.mh2();
    let engine = MatrixElement::new(parameters.clone());
    let heft = [Term::heft_squared()];
    let run = |points: &KinematicsBatch<f64>| {
        engine.evaluate(&heft, points, AlphaS::Reference, HelicitySelection::Summed)
    };
    // Closure: s + t + u = 1e6 - 3e5 - 1e5 is 0.58 s away from mh2 (verifier probe).
    let open = KinematicsBatch::from_s_t_u(vec![1.0e6], vec![-3.0e5], vec![-1.0e5], mh2).unwrap();
    assert!(
        matches!(run(&open), Err(Error::Kinematics(m)) if m.contains("point 0") && m.contains("s + t + u")),
    );
    // A looser closure tolerance accepts it.
    assert!(
        engine
            .clone()
            .with_closure_tolerance(0.6)
            .unwrap()
            .evaluate(&heft, &open, AlphaS::Reference, HelicitySelection::Summed)
            .is_ok()
    );
    // A batch at another Higgs mass than the parameters' (verifier probe: mh2 = 100).
    let other = KinematicsBatch::from_s_t(vec![1.0e6], vec![-3.0e5], 100.0).unwrap();
    assert!(matches!(run(&other), Err(Error::InvalidInput(m)) if m.contains("mh2")));
    // Rounding-level differences of mh2 are accepted.
    let typed = KinematicsBatch::from_s_t(vec![1.0e6], vec![-3.0e5], 15647.5081).unwrap();
    assert!(run(&typed).is_ok());
    // Infinite invariants are rejected (they used to give Ok(NaN)).
    let infinite =
        KinematicsBatch::from_s_t_u(vec![f64::INFINITY], vec![-3.0e5], vec![-1.0e5], mh2).unwrap();
    assert!(matches!(run(&infinite), Err(Error::Kinematics(m)) if m.contains("finite")));
    // A result that overflows (u = -1e-300 at s = 1e6 used to give Ok(inf)) is an error
    // naming the point; the detailed API flags it and evaluates the other points.
    let s = 1.0e6;
    let mut points = KinematicsBatch::from_s_t(vec![s, s], vec![-3.0e5, -3.0e5], mh2).unwrap();
    points.u[1] = -1e-300;
    points.t[1] = mh2 - s - points.u[1];
    let error = run(&points).unwrap_err();
    assert!(
        matches!(&error, Error::Kinematics(m) if m.contains("point 1") && m.contains("inf")),
        "{error}"
    );
    let detailed = engine
        .evaluate_detailed(&heft, &points, AlphaS::Reference, HelicitySelection::Summed)
        .unwrap();
    assert!(detailed.failures[0].is_none() && detailed.target_met[0]);
    assert!(
        detailed.failures[1]
            .as_ref()
            .unwrap()
            .contribution
            .is_none()
    );
    assert!(!detailed.target_met[1]);
    // The same checks apply to amplitude batches built by hand.
    assert!(
        engine
            .amplitudes(&[Contribution::Heft], &open, AlphaS::Reference)
            .is_err()
    );
    assert!(
        engine
            .amplitudes(&[Contribution::Heft], &other, AlphaS::Reference)
            .is_err()
    );
}

#[test]
fn providers_can_be_replaced_and_removed() {
    let parameters = Parameters::default();
    let engine = MatrixElement::new(parameters.clone());
    assert!(engine.has_provider(Contribution::Heft));
    assert!(engine.has_provider(Contribution::TopLoop));
    assert!(!engine.has_provider(Contribution::EwW));
    let points = batch(&parameters);
    let removed = engine.clone().without_provider(Contribution::TopLoop);
    assert!(matches!(
        removed.evaluate(&[Term::top_loop_squared()], &points, AlphaS::Reference, HelicitySelection::Summed),
        Err(Error::Unsupported(m)) if m.contains("TopLoop")
    ));
    let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
    let mut replaced = engine.clone();
    replaced.set_provider(Contribution::TopLoop, mock.clone());
    replaced
        .evaluate(
            &[Term::top_loop_squared()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert_eq!(mock.calls().len(), 1);
    assert!(replaced.remove_provider(Contribution::TopLoop).is_some());
    assert!(!replaced.has_provider(Contribution::TopLoop));
}

#[test]
fn the_first_request_respects_the_tolerance_floor() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    for (control, first) in [
        // 0.25 * 1e-300 would be far below the floor of 1e-15 (CORE2 verifier: 2.5e-301
        // reached the provider).
        (
            PrecisionControl {
                target: 1e-300,
                ..PrecisionControl::default()
            },
            1e-15,
        ),
        (
            PrecisionControl {
                target: 1e-12,
                tolerance_floor: 1e-10,
                ..PrecisionControl::default()
            },
            1e-10,
        ),
        // Above the floor the first tolerance is initial_share * target.
        (PrecisionControl::default(), FIRST),
    ] {
        let mock = Arc::new(Mock::new(|_, tolerance, _| Ok(0.5 * tolerance)));
        let detailed = engine_with(&parameters, mock.clone(), control)
            .evaluate_detailed(
                &[Term::pair(Contribution::EwW, Contribution::EwW)],
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let calls = mock.calls();
        assert!(
            calls[0].iter().all(|(_, tolerance)| *tolerance == first),
            "{control:?}: {:?}",
            calls[0]
        );
        // Re-requests never go below the floor either.
        assert!(
            calls
                .iter()
                .flatten()
                .all(|(_, tolerance)| *tolerance >= control.tolerance_floor)
        );
        assert_eq!(
            detailed.contributions[&Contribution::EwW].tolerances[0],
            calls.last().unwrap()[0].1
        );
    }
}

/// A provider that answers its first call with an estimate of 1e-3 at batch point 3 (so
/// that the point is asked again) and fails every later call as a whole.
struct FailingRerequest {
    calls: Mutex<usize>,
}

impl FormFactorProvider for FailingRerequest {
    fn form_factors(
        &self,
        _contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> pp_hj::Result<Vec<FormFactors<f64>>> {
        Ok((0..points.len())
            .map(|k| heft::form_factors(&points.get(k)))
            .collect())
    }

    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> pp_hj::Result<Vec<pp_hj::Result<EstimatedFormFactors<f64>>>> {
        let call = {
            let mut calls = self.calls.lock().unwrap();
            *calls += 1;
            *calls
        };
        if call > 1 {
            return Err(Error::Cache("the bank went offline".into()));
        }
        let values = self.form_factors(contribution, points)?;
        Ok(values
            .into_iter()
            .enumerate()
            .map(|(k, form_factors)| {
                Ok(EstimatedFormFactors {
                    form_factors,
                    relative_error: if id(points.s[k]) == 3 {
                        1e-3
                    } else {
                        0.5 * tolerance[k]
                    },
                })
            })
            .collect())
    }
}

#[test]
fn a_failed_rerequest_call_keeps_the_variant_of_the_error() {
    let parameters = Parameters::default();
    let points = batch(&parameters);
    let provider = Arc::new(FailingRerequest {
        calls: Mutex::new(0),
    });
    let engine = MatrixElement::new(parameters.clone()).with_provider(Contribution::EwW, provider);
    let detailed = engine
        .evaluate_detailed(
            &[Term::pair(Contribution::EwW, Contribution::EwW)],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    // The point keeps its first value and is flagged; nothing else is affected.
    assert_eq!(detailed.escalation_failures.len(), 1);
    let failure = &detailed.escalation_failures[0];
    assert_eq!(
        (failure.point, failure.contribution),
        (3, Contribution::EwW)
    );
    // The provider's variant survives (it used to become Error::Accuracy).
    assert!(
        matches!(failure.error.as_ref(), Error::Cache(m)
            if m == "EwW, re-request of 1 point: the bank went offline"),
        "{}",
        failure.error
    );
    assert_eq!(detailed.rounds.len(), 1);
    assert_eq!(detailed.rounds[0].failed[&Contribution::EwW], 1);
    for i in 0..N {
        assert_eq!(detailed.target_met[i], i != 3, "point {i}");
        assert!(detailed.failures[i].is_none());
    }
    assert!(detailed.terms[0].values[3] > 0.0);
}

#[test]
fn a_one_thread_evaluator_keeps_its_providers_serial() {
    let parameters = Parameters::default();
    let mh2 = parameters.mh2();
    let s: Vec<f64> = (0..100).map(|i| mh2 * (2.0 + i as f64)).collect();
    let t = s.iter().map(|s| -(s - mh2) * 0.3).collect();
    let points = KinematicsBatch::from_s_t(s, t, mh2).unwrap();
    let small = points.select(&(0..10).collect::<Vec<_>>());
    // A provider that records whether it was allowed to parallelise.
    let seen = Arc::new(Mutex::new(Vec::new()));
    let recorder = {
        let seen = seen.clone();
        FnProvider(
            move |_: Contribution,
                  p: &KinematicsBatch<f64>|
                  -> pp_hj::Result<Vec<FormFactors<f64>>> {
                seen.lock().unwrap().push(provider_may_parallelise());
                Ok((0..p.len())
                    .map(|k| heft::form_factors(&p.get(k)))
                    .collect())
            },
        )
    };
    let serial =
        MatrixElement::new(parameters.clone()).with_provider(Contribution::EwW, Arc::new(recorder));
    let term = [Term::pair(Contribution::EwW, Contribution::EwW)];
    let run = |engine: &MatrixElement, points: &KinematicsBatch<f64>| {
        engine
            .evaluate(&term, points, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap()
    };
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    // One thread, called from a worker of the caller's pool: serial (CORE2 verifier: the
    // top-loop provider used to spread over the caller's pool).
    let inside = pool.install(|| run(&serial, &points));
    // One thread, outside any pool: serial.
    let outside = run(&serial, &points);
    // A private pool, large batch: parallel; small batch: serial.
    let threaded = serial.clone().with_threads(3).unwrap();
    run(&threaded, &points);
    run(&threaded, &small);
    // The caller's pool given to the evaluator: parallel.
    run(&serial.clone().with_thread_pool(pool.clone()), &points);
    assert_eq!(*seen.lock().unwrap(), vec![false, false, true, false, true]);
    assert_eq!(inside, outside);
    // The mark is removed after the call, and plain rayon workers may parallelise.
    assert!(!provider_may_parallelise());
    assert!(pool.install(provider_may_parallelise));
}
