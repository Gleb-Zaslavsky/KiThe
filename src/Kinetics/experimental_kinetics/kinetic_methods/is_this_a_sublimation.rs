//! # Sublimation kinetics detector
//!
//! For a pure sublimation process the conversion rate follows:
//!   `dα/dt = k₀ · exp(-E/RT)`
//!
//! Taking the natural log:
//!   `ln(dα/dt) = ln(k₀) - (E/R) · (1/T)`
//!
//! i.e. a straight line in `ln(dα/dt)` vs `1/T` space.
//! This module fits that line per experiment over `[eta_min, eta_max]`,
//! stores the fitted curve, and provides helpers to aggregate results and
//! push fitted rates back into a `TGASeries`.

use crate::Kinetics::experimental_kinetics::column_provenance::{
    ColumnProvenance, KineticSourceRef,
};
use crate::Kinetics::experimental_kinetics::experiment_series_main::TGASeries;
use crate::Kinetics::experimental_kinetics::kinetic_methods::kinetic_regression::{
    LinearRegressionResult, linear_regression,
};
use crate::Kinetics::experimental_kinetics::kinetic_methods::{
    KineticDataView, KineticMethod, KineticRequirements, TGADomainError,
};
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{ColumnNature, Unit};
use ndarray::Array1;
use polars::prelude::{DataType, col};

pub const R: f64 = 8.314;

// ─── classification ───────────────────────────────────────────────────────────

/// Classification of whether the data is consistent with sublimation kinetics.
/// The wrapped `f64` is the R² of the regression.
#[derive(Debug, Clone)]
pub enum IsThisASublimationResult {
    /// R² ≥ 0.99 — very strong linear fit in ln(rate) vs 1/T.
    Yes(f64),
    /// R² < 0.90 — poor fit, unlikely sublimation.
    No(f64),
    /// 0.90 ≤ R² < 0.99 — moderate fit, inconclusive.
    MayBe(f64),
}

impl IsThisASublimationResult {
    pub fn from_r2(r2: f64) -> Self {
        if r2 >= 0.99 {
            Self::Yes(r2)
        } else if r2 >= 0.90 {
            Self::MayBe(r2)
        } else {
            Self::No(r2)
        }
    }

    pub fn r2(&self) -> f64 {
        match self {
            Self::Yes(v) | Self::No(v) | Self::MayBe(v) => *v,
        }
    }
}

// ─── per-experiment result ────────────────────────────────────────────────────

/// Result for a single experiment.
#[derive(Debug, Clone)]
pub struct SublimationResult {
    pub experiment_id: String,
    pub experiment_identity: String,
    pub fit_eta_min: f64,
    pub fit_eta_max: f64,
    pub fit_points: usize,
    pub source_refs: Vec<KineticSourceRef>,
    /// Activation energy (J/mol).
    pub ea: f64,
    /// Pre-exponential factor k₀.
    pub k: f64,
    /// OLS regression diagnostics.
    pub regression: LinearRegressionResult,
    /// Classification based on R².
    pub resume: IsThisASublimationResult,
    /// Fitted `k₀·exp(-E/RT)` evaluated over the **full** temperature vector
    /// of the experiment (same length as `ExperimentData::temperature`).
    pub conversion: Vec<f64>,
    pub fitted_conversion_rate: Vec<f64>,
}

impl Default for SublimationResult {
    fn default() -> Self {
        Self {
            experiment_id: String::new(),
            experiment_identity: String::new(),
            fit_eta_min: 0.0,
            fit_eta_max: 1.0,
            fit_points: 0,
            source_refs: Vec::new(),
            ea: 0.0,
            k: 0.0,
            regression: LinearRegressionResult::default(),
            resume: IsThisASublimationResult::MayBe(0.0),
            conversion: Vec::new(),
            fitted_conversion_rate: Vec::new(),
        }
    }
}

// ─── solver ───────────────────────────────────────────────────────────────────

/// Fits `ln(dα/dt) = A - B/T` per experiment over `[eta_min, eta_max]`.
pub struct SublimationMethod {
    pub eta_min: f64,
    pub eta_max: f64,
}

impl Default for SublimationMethod {
    fn default() -> Self {
        Self {
            eta_min: 0.05,
            eta_max: 0.95,
        }
    }
}

impl SublimationMethod {
    pub fn new(eta_min: f64, eta_max: f64) -> Self {
        Self { eta_min, eta_max }
    }

    /// Core solver — returns one [`SublimationResult`] per experiment.
    ///
    /// For each experiment:
    /// 1. Selects rows whose `conversion` values lie inside `[eta_min, eta_max]`.
    /// 2. Extracts the corresponding `temperature` and `conversion_rate`.
    /// 3. Regresses `ln(dα/dt)` vs `1/T` (OLS).
    /// 4. Recovers `k = exp(intercept)`, `E = -R · slope`.
    /// 5. Evaluates the fitted curve over the **full** temperature vector.
    pub fn solve(&self, data: &KineticDataView) -> Result<Vec<SublimationResult>, TGADomainError> {
        if !self.eta_min.is_finite() || !self.eta_max.is_finite() || self.eta_min > self.eta_max {
            return Err(TGADomainError::InvalidOperation(
                "Conversion bounds must be finite and min must not exceed max".into(),
            ));
        }

        if data.experiments.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "No experiments provided".into(),
            ));
        }

        let mut results = Vec::with_capacity(data.experiments.len());

        for exp in &data.experiments {
            let conv = &exp.conversion;
            let temp = &exp.temperature;
            let rate = &exp.conversion_rate;

            if conv.is_empty() || temp.is_empty() || rate.is_empty() {
                return Err(TGADomainError::InvalidOperation(
                    "Experiment has empty columns".into(),
                ));
            }
            if conv.len() != temp.len() || conv.len() != rate.len() {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Experiment '{}' has misaligned conversion, temperature, and rate vectors",
                    exp.meta.id
                )));
            }

            // Select by conversion value rather than assuming the matching rows are contiguous.
            let selected_indices: Vec<usize> = conv
                .iter()
                .enumerate()
                .filter_map(|(index, &eta)| {
                    (eta >= self.eta_min && eta <= self.eta_max).then_some(index)
                })
                .collect();

            if selected_indices.len() < 3 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Conversion range [{}, {}] contains fewer than three points for experiment '{}'",
                    self.eta_min, self.eta_max, exp.meta.id
                )));
            }

            // build regression vectors: x = 1/T, y = ln(dα/dt)
            let mut xs = Vec::with_capacity(selected_indices.len());
            let mut ys = Vec::with_capacity(selected_indices.len());

            for index in selected_indices {
                let t = temp[index];
                let r = rate[index];
                if !t.is_finite() || t <= 0.0 {
                    return Err(TGADomainError::InvalidOperation(
                        "Non-physical temperature".into(),
                    ));
                }
                if r.is_finite() && r > 0.0 {
                    xs.push(1.0 / t);
                    ys.push(r.ln());
                }
            }

            if xs.len() < 2 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Not enough valid points for regression in experiment '{}'",
                    exp.meta.id
                )));
            }

            let fit_points = xs.len();
            let reg = linear_regression(&Array1::from(xs), &Array1::from(ys))?;

            // ln(rate) = intercept + slope/T  →  slope = -E/R, intercept = ln(k)
            let ea = -R * reg.slope;
            let k = reg.intercept.exp();

            // fitted curve over the full temperature vector
            let fitted_conversion_rate = temp
                .iter()
                .map(|&t| k * (-ea / (R * t)).exp())
                .collect::<Vec<f64>>();

            let resume = IsThisASublimationResult::from_r2(reg.r2);

            results.push(SublimationResult {
                experiment_id: exp.meta.id.clone(),
                experiment_identity: exp.meta.identity().to_string(),
                fit_eta_min: self.eta_min,
                fit_eta_max: self.eta_max,
                fit_points,
                source_refs: Vec::new(),
                ea,
                k,
                regression: reg,
                resume,
                conversion: conv.clone(),
                fitted_conversion_rate,
            });
        }

        Ok(results)
    }

    /// Returns `(mean_ea, mean_k, overall_verdict)` aggregated over all
    /// per-experiment results.  The verdict is based on the mean R².
    pub fn mean_results(
        results: &[SublimationResult],
    ) -> Result<(f64, f64, IsThisASublimationResult), TGADomainError> {
        if results.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "No results to aggregate".into(),
            ));
        }
        let n = results.len() as f64;
        let mean_ea = results.iter().map(|r| r.ea).sum::<f64>() / n;
        let mean_k = results.iter().map(|r| r.k).sum::<f64>() / n;
        let mean_r2 = results.iter().map(|r| r.regression.r2).sum::<f64>() / n;
        Ok((mean_ea, mean_k, IsThisASublimationResult::from_r2(mean_r2)))
    }

    /// Pushes each `fitted_conversion_rate` from `results` into the
    /// corresponding experiment in `series` as a new column named
    /// `"fitted_sublim_rate"` with unit `PerSecond` and nature `ConversionRate`.
    ///
    /// The experiment is looked up by `SublimationResult::experiment_id`.
    pub fn push_fitted_rates_to_series(
        results: &[SublimationResult],
        series: &mut TGASeries,
    ) -> Result<(), TGADomainError> {
        Self::push_fitted_rates_to_series_as(results, series, "fitted_sublim_rate")
    }

    /// Publish fitted rates under an explicit, non-overwriting output-column name.
    pub fn push_fitted_rates_to_series_as(
        results: &[SublimationResult],
        series: &mut TGASeries,
        output_column: &str,
    ) -> Result<(), TGADomainError> {
        let output_column = output_column.trim();
        if output_column.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "Fitted sublimation-rate output column name cannot be empty".into(),
            ));
        }
        // Publish to a candidate so a later result failure cannot leave only part
        // of a multi-experiment fit in the user's series.
        let mut candidate = series.clone();
        for res in results {
            let exp = if res.experiment_identity.is_empty() {
                candidate.get_experiment_by_id(&res.experiment_id)?
            } else {
                candidate
                    .experiments()
                    .iter()
                    .find(|experiment| experiment.meta.identity() == res.experiment_identity)
                    .ok_or_else(|| {
                        TGADomainError::ExperimentNotFound(res.experiment_identity.clone())
                    })?
            };
            let target_identity = exp.meta.identity().to_string();
            let target_id = exp.meta.id.clone();
            let temperature_column = exp
                .dataset
                .schema
                .temperature
                .as_deref()
                .ok_or(TGADomainError::TemperatureNotBound)?;
            let temperature_unit = exp
                .dataset
                .schema
                .columns
                .get(temperature_column)
                .ok_or_else(|| TGADomainError::ColumnNotFound(temperature_column.to_string()))?
                .unit;
            let temperature_frame = exp
                .dataset
                .frame
                .clone()
                .select([col(temperature_column).cast(DataType::Float64)])
                .collect()?;
            let temperatures = temperature_frame.column(temperature_column)?.f64()?;
            let missing_indices: Vec<_> = (0..temperatures.len())
                .filter(|&index| temperatures.get(index).is_none())
                .collect();
            if !missing_indices.is_empty() {
                return Err(TGADomainError::InvalidColumnValues {
                    column: temperature_column.to_string(),
                    details: "cannot evaluate the fitted rate at missing temperatures".into(),
                    indices: missing_indices,
                });
            }

            let full_length_temperature: Vec<f64> = temperatures
                .into_no_null_iter()
                .map(|temperature| match temperature_unit {
                    Unit::Kelvin => temperature,
                    Unit::Celsius => temperature + 273.15,
                    _ => f64::NAN,
                })
                .collect();
            if let Some((index, value)) = full_length_temperature
                .iter()
                .copied()
                .enumerate()
                .find(|(_, value)| !value.is_finite() || *value <= 0.0)
            {
                return Err(TGADomainError::InvalidColumnValues {
                    column: temperature_column.to_string(),
                    details: format!(
                        "temperature must normalize to a finite positive Kelvin value; got {value}"
                    ),
                    indices: vec![index],
                });
            }

            let fitted_rates = full_length_temperature
                .iter()
                .map(|&temperature| res.k * (-res.ea / (R * temperature)).exp())
                .collect();
            let source_refs = if res.source_refs.is_empty() {
                let mut columns = vec![temperature_column.to_string()];
                for nature in [ColumnNature::Conversion, ColumnNature::ConversionRate] {
                    if let Some(column) = exp.dataset.get_column_by_nature(nature)? {
                        if !columns.contains(&column) {
                            columns.push(column);
                        }
                    }
                }
                let column_units = columns
                    .iter()
                    .map(|column| {
                        let unit = exp
                            .dataset
                            .schema
                            .columns
                            .get(column)
                            .map(|meta| format!("{:?}", meta.unit))
                            .unwrap_or_else(|| "Unknown".to_string());
                        (column.clone(), unit)
                    })
                    .collect();
                vec![KineticSourceRef {
                    experiment_identity: target_identity.clone(),
                    experiment_id_snapshot: res.experiment_id.clone(),
                    columns,
                    column_units,
                    conditions: exp
                        .meta
                        .heating_rate
                        .map(|value| vec![("heating_rate_K_per_min".to_string(), value)])
                        .unwrap_or_default(),
                }]
            } else {
                res.source_refs.clone()
            };
            let provenance = ColumnProvenance::kinetic_method(
                output_column,
                "SublimationMethod",
                Some("rate(T)=k0*exp(-Ea/(R*T))".into()),
                Some("ordinary least squares".into()),
                "s^-1",
                vec![
                    ("Ea_J_per_mol".to_string(), res.ea),
                    ("k0_per_s".to_string(), res.k),
                    ("R2".to_string(), res.regression.r2),
                ],
                source_refs,
                Some(("conversion".to_string(), res.fit_eta_min, res.fit_eta_max)),
                vec![format!("fit points: {}", res.fit_points)],
            );
            candidate.add_column_from_vec_with_provenance(
                &target_id,
                output_column,
                Unit::PerSecond,
                ColumnNature::ConversionRate,
                fitted_rates,
                provenance,
            )?;
        }
        *series = candidate;
        Ok(())
    }
}

// ─── KineticMethod impl ───────────────────────────────────────────────────────

impl KineticMethod for SublimationMethod {
    type Output = Vec<SublimationResult>;

    fn name(&self) -> &'static str {
        "SublimationMethod"
    }

    fn requirements(&self) -> KineticRequirements {
        KineticRequirements {
            min_experiments: 1,
            needs_conversion: true,
            needs_conversion_rate: true,
            needs_temperature: false,
            needs_heating_rate: false,
        }
    }

    fn required_columns_by_nature(&self) -> Vec<ColumnNature> {
        vec![
            ColumnNature::Conversion,
            ColumnNature::Temperature,
            ColumnNature::ConversionRate,
        ]
    }

    fn compute(&self, data: &KineticDataView) -> Result<Self::Output, TGADomainError> {
        self.solve(data)
    }
}

// ─── tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::column_provenance::ColumnTransformKind;
    use crate::Kinetics::experimental_kinetics::experiment_series_main::{
        ExperimentMeta, TGAExperiment,
    };
    use crate::Kinetics::experimental_kinetics::kinetic_methods::{
        ExperimentData, KineticDataView,
    };
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADataset;
    use crate::Kinetics::experimental_kinetics::testing_mod::VirtualTGA;
    use approx::assert_relative_eq;

    // ── synthetic data builder ────────────────────────────────────────────────

    /// Builds an `ExperimentData` where `dα/dt = k0 · exp(-ea / R / T)`.
    /// Temperature is linear from `t_start` to `t_end`; conversion is the
    /// trapezoidal integral of the rate, normalised to [0, 1].
    fn synthetic_experiment(
        k0: f64,
        ea: f64,
        t_start: f64,
        t_end: f64,
        n: usize,
        id: &str,
    ) -> ExperimentData {
        let temps: Vec<f64> = (0..n)
            .map(|i| t_start + (t_end - t_start) * i as f64 / (n - 1) as f64)
            .collect();

        let rates: Vec<f64> = temps.iter().map(|&t| k0 * (-ea / (R * t)).exp()).collect();

        let dt = (t_end - t_start) / (n - 1) as f64;
        let mut conv = vec![0.0_f64; n];
        for i in 1..n {
            conv[i] = conv[i - 1] + 0.5 * (rates[i - 1] + rates[i]) * dt;
        }
        let max_conv = conv[n - 1].max(1e-30);
        let conv: Vec<f64> = conv.iter().map(|&c| c / max_conv).collect();
        let rates: Vec<f64> = rates.iter().map(|&r| r / max_conv).collect();

        ExperimentData {
            meta: ExperimentMeta {
                identity: uuid::Uuid::new_v4().to_string(),
                id: id.to_string(),
                heating_rate: None,
                isothermal_temperature: None,
                thermal_mode: crate::Kinetics::experimental_kinetics::experiment_series_main::ExperimentThermalMode::Unspecified,
                comment: None,
                acquisition: Default::default(),
            },
            time: (0..n).map(|i| i as f64).collect(),
            temperature: temps,
            conversion: conv,
            conversion_rate: rates,
            mass: None,
            mass_rate: None,
        }
    }

    fn make_view(k0: f64, ea: f64, ids: &[&str]) -> KineticDataView {
        KineticDataView {
            experiments: ids
                .iter()
                .enumerate()
                .map(|(i, &id)| {
                    synthetic_experiment(
                        k0,
                        ea,
                        400.0 + i as f64 * 20.0,
                        800.0 + i as f64 * 20.0,
                        500,
                        id,
                    )
                })
                .collect(),
        }
    }

    // ── solve tests ───────────────────────────────────────────────────────────

    #[test]
    fn recovers_ea_single_experiment() {
        let true_ea = 80_000.0;
        let view = make_view(1e6, true_ea, &["exp1"]);
        let results = SublimationMethod::new(0.05, 0.95)
            .solve(&view)
            .expect("solve failed");

        assert_eq!(results.len(), 1);
        assert_relative_eq!(results[0].ea, true_ea, epsilon = true_ea * 0.01);
        assert!(
            results[0].regression.r2 > 0.999,
            "R²={}",
            results[0].regression.r2
        );
        assert!(results[0].k > 0.0);
    }

    #[test]
    fn requested_conversion_window_selects_actual_points_and_rejects_disjoint_window() {
        let view = make_view(1e6, 80_000.0, &["exp1"]);
        let result = SublimationMethod::new(0.2, 0.8).solve(&view).unwrap();
        assert_relative_eq!(result[0].ea, 80_000.0, epsilon = 800.0);

        for (min, max) in [(1.1, 1.2), (-0.2, -0.1), (0.49, 0.491)] {
            assert!(SublimationMethod::new(min, max).solve(&view).is_err());
        }

        for (min, max) in [(f64::NAN, 0.8), (0.2, f64::INFINITY), (0.8, 0.2)] {
            assert!(SublimationMethod::new(min, max).solve(&view).is_err());
        }
    }

    #[test]
    fn sublimation_rejects_misaligned_input_vectors_without_panicking() {
        let mut view = make_view(1e6, 80_000.0, &["exp1"]);
        view.experiments[0].temperature.pop();
        assert!(SublimationMethod::default().solve(&view).is_err());
    }

    #[test]
    fn fitted_curve_has_same_length_as_temperature() {
        let view = make_view(1e5, 60_000.0, &["e1"]);
        let n_temp = view.experiments[0].temperature.len();
        let results = SublimationMethod::default().solve(&view).unwrap();
        assert_eq!(results[0].fitted_conversion_rate.len(), n_temp);
    }

    #[test]
    fn fitted_curve_matches_arrhenius() {
        let true_ea = 70_000.0;
        let true_k0 = 1e5_f64;
        let view = make_view(true_k0, true_ea, &["e1"]);
        let results = SublimationMethod::new(0.05, 0.95).solve(&view).unwrap();
        let res = &results[0];

        // spot-check a mid-range temperature point
        let index = view.experiments[0]
            .temperature
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| (*a - 600.0).abs().total_cmp(&(*b - 600.0).abs()))
            .map(|(index, _)| index)
            .unwrap();
        let expected = view.experiments[0].conversion_rate[index];
        let actual = res.fitted_conversion_rate[index];
        assert_relative_eq!(expected, actual, epsilon = 1e-10);
    }

    #[test]
    fn returns_one_result_per_experiment() {
        let view = make_view(1e6, 80_000.0, &["a", "b", "c"]);
        let results = SublimationMethod::default().solve(&view).unwrap();
        assert_eq!(results.len(), 3);
        for (res, id) in results.iter().zip(["a", "b", "c"]) {
            assert_eq!(res.experiment_id, id);
        }
    }

    #[test]
    fn classify_yes_for_perfect_sublimation() {
        let view = make_view(1e5, 60_000.0, &["e1"]);
        let results = SublimationMethod::default().solve(&view).unwrap();
        assert!(
            matches!(results[0].resume, IsThisASublimationResult::Yes(_)),
            "expected Yes, got {:?}",
            results[0].resume
        );
    }

    // ── mean_results tests ────────────────────────────────────────────────────

    #[test]
    fn mean_results_averages_ea_and_k() {
        let true_ea = 100_000.0;
        let true_k0 = 1e8_f64;
        let view = make_view(true_k0, true_ea, &["e1", "e2", "e3"]);
        let results = SublimationMethod::new(0.05, 0.95).solve(&view).unwrap();
        let (mean_ea, mean_k, verdict) = SublimationMethod::mean_results(&results).unwrap();

        assert_relative_eq!(mean_ea, true_ea, epsilon = true_ea * 0.01);
        assert!(mean_k > 0.0);
        assert!(matches!(verdict, IsThisASublimationResult::Yes(_)));
    }

    #[test]
    fn mean_results_errors_on_empty() {
        assert!(SublimationMethod::mean_results(&[]).is_err());
    }

    // ── KineticMethod trait test ──────────────────────────────────────────────

    #[test]
    fn compute_returns_vec_of_results() {
        let view = make_view(1e6, 80_000.0, &["e1", "e2"]);
        let out = SublimationMethod::default().compute(&view).unwrap();
        assert_eq!(out.len(), 2);
        for r in &out {
            assert!(r.regression.r2 > 0.999);
        }
    }

    // ── push_fitted_rates_to_series test ─────────────────────────────────────

    #[test]
    fn push_fitted_rates_adds_column_to_series() {
        // build a minimal TGASeries with two experiments whose temperature
        // vectors match the synthetic data length (500 points each)
        let n = 500_usize;
        let ids = ["exp_a", "exp_b"];
        let view = make_view(1e6, 80_000.0, &ids);
        let mut results = SublimationMethod::new(0.05, 0.95).solve(&view).unwrap();

        // build TGASeries from VirtualTGA with matching length
        let mut series = TGASeries::new();
        for (exp_data, &id) in view.experiments.iter().zip(ids.iter()) {
            let v = VirtualTGA {
                time: exp_data.time.clone(),
                temperature: exp_data.temperature.clone(),
                mass: vec![1.0; n],
            };
            let ds = TGADataset::create_from_synthetic_data(&v).unwrap();
            series.push(TGAExperiment::new(ds).with_id(id)).unwrap();
        }
        for result in &mut results {
            let source = series.get_experiment_by_id(&result.experiment_id).unwrap();
            result.experiment_identity = source.meta.identity().to_string();
        }

        SublimationMethod::push_fitted_rates_to_series(&results, &mut series).unwrap();

        // verify the column was added to each experiment
        for &id in &ids {
            let cols = series.list_of_columns(id).unwrap();
            assert!(
                cols.contains(&"fitted_sublim_rate".to_string()),
                "column missing for {id}"
            );
            let exp = series.get_experiment_by_id(id).unwrap();
            assert_eq!(
                exp.dataset
                    .schema
                    .columns
                    .get("fitted_sublim_rate")
                    .unwrap()
                    .unit,
                Unit::PerSecond
            );
            let step = exp
                .dataset
                .schema
                .columns
                .get("fitted_sublim_rate")
                .unwrap()
                .provenance
                .steps
                .last()
                .unwrap();
            let ColumnTransformKind::KineticMethod {
                method,
                parameters,
                sources,
                value_range,
                ..
            } = &step.kind
            else {
                panic!("expected kinetic-method provenance on fitted rate");
            };
            assert_eq!(method, "SublimationMethod");
            assert_eq!(sources[0].experiment_identity, exp.meta.identity());
            assert_eq!(value_range.as_ref().unwrap().0, "conversion");
            assert_relative_eq!(value_range.as_ref().unwrap().1, 0.05, epsilon = 1e-12);
            assert_relative_eq!(value_range.as_ref().unwrap().2, 0.95, epsilon = 1e-12);
            assert!(parameters.iter().any(|(name, _)| name == "Ea_J_per_mol"));
        }
        let first = series.get_experiment_by_id(ids[0]).unwrap();
        let actual = first
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap()
            .column("fitted_sublim_rate")
            .unwrap()
            .f64()
            .unwrap()
            .get(0)
            .unwrap();
        assert_relative_eq!(
            actual,
            results[0].fitted_conversion_rate[0],
            epsilon = 1e-12
        );
    }

    #[test]
    fn named_rate_publication_rejects_existing_name_without_mutation_then_succeeds() {
        let ids = ["explicit_output"];
        let view = make_view(1e6, 80_000.0, &ids);
        let mut results = SublimationMethod::default().solve(&view).unwrap();
        let experiment = &view.experiments[0];
        let synthetic = VirtualTGA {
            time: experiment.time.clone(),
            temperature: experiment.temperature.clone(),
            mass: vec![1.0; experiment.time.len()],
        };
        let dataset = TGADataset::create_from_synthetic_data(&synthetic).unwrap();
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id(ids[0]))
            .unwrap();
        results[0].experiment_identity = series
            .get_experiment_by_id(ids[0])
            .unwrap()
            .meta
            .identity()
            .to_string();
        let before = series
            .get_experiment_by_id(ids[0])
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let revision = series.document_revision();

        assert!(
            SublimationMethod::push_fitted_rates_to_series_as(&results, &mut series, "mass")
                .is_err()
        );
        assert_eq!(series.document_revision(), revision);
        assert_eq!(
            series
                .get_experiment_by_id(ids[0])
                .unwrap()
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap(),
            before
        );

        SublimationMethod::push_fitted_rates_to_series_as(
            &results,
            &mut series,
            "fitted_rate_interval_a",
        )
        .unwrap();
        assert!(
            series
                .list_of_columns(ids[0])
                .unwrap()
                .contains(&"fitted_rate_interval_a".to_string())
        );
    }

    #[test]
    fn push_fitted_rates_re_evaluates_against_full_source_temperature_axis() {
        let ids = ["short_fit_view"];
        let view = make_view(1e6, 80_000.0, &ids);
        let mut results = SublimationMethod::new(0.05, 0.95).solve(&view).unwrap();
        let fitted_ea = results[0].ea;
        let fitted_k = results[0].k;
        let fit_len = view.experiments[0].temperature.len();
        let mut full_temperature = view.experiments[0].temperature.clone();
        full_temperature.extend([
            full_temperature[fit_len - 1] + 1.0,
            full_temperature[fit_len - 1] + 2.0,
        ]);
        let full_len = full_temperature.len();

        let source = VirtualTGA {
            time: (0..full_len).map(|index| index as f64).collect(),
            temperature: full_temperature.clone(),
            mass: vec![1.0; full_len],
        };
        let dataset = TGADataset::create_from_synthetic_data(&source).unwrap();
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id(ids[0]))
            .unwrap();
        results[0].experiment_identity = series
            .get_experiment_by_id(ids[0])
            .unwrap()
            .meta
            .identity()
            .to_string();

        SublimationMethod::push_fitted_rates_to_series(&results, &mut series).unwrap();

        let frame = series
            .get_experiment_by_id(ids[0])
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let fitted_rates = frame.column("fitted_sublim_rate").unwrap().f64().unwrap();
        assert_eq!(frame.height(), full_len);
        assert_eq!(fitted_rates.len(), full_len);
        assert_relative_eq!(
            fitted_rates.get(full_len - 1).unwrap(),
            fitted_k * (-fitted_ea / (R * full_temperature[full_len - 1])).exp(),
            epsilon = 1e-12
        );
    }

    #[test]
    fn publication_follows_source_identity_after_rename_and_id_reuse() {
        let view = make_view(1e6, 80_000.0, &["source-id"]);
        let mut results = SublimationMethod::default().solve(&view).unwrap();
        let source = &view.experiments[0];
        let make_dataset = |mass: Vec<f64>| {
            TGADataset::create_from_synthetic_data(&VirtualTGA {
                time: source.time.clone(),
                temperature: source.temperature.clone(),
                mass,
            })
            .unwrap()
        };
        let mut series = TGASeries::new();
        series
            .push(
                TGAExperiment::new(make_dataset(vec![1.0; source.time.len()])).with_id("source-id"),
            )
            .unwrap();
        results[0].experiment_identity = series
            .get_experiment_by_id("source-id")
            .unwrap()
            .meta
            .identity()
            .to_string();
        series.set_experiment_id(0, "renamed-source").unwrap();
        series
            .push(
                TGAExperiment::new(make_dataset(vec![2.0; source.time.len()])).with_id("source-id"),
            )
            .unwrap();

        SublimationMethod::push_fitted_rates_to_series(&results, &mut series).unwrap();

        assert!(
            series
                .list_of_columns("renamed-source")
                .unwrap()
                .contains(&"fitted_sublim_rate".to_string())
        );
        assert!(
            !series
                .list_of_columns("source-id")
                .unwrap()
                .contains(&"fitted_sublim_rate".to_string())
        );
    }

    #[test]
    fn multi_experiment_publication_is_atomic_when_a_later_identity_is_missing() {
        let ids = ["atomic-a", "atomic-b"];
        let view = make_view(1e6, 80_000.0, &ids);
        let mut results = SublimationMethod::default().solve(&view).unwrap();
        let mut series = TGASeries::new();
        for (result, source) in results.iter_mut().zip(view.experiments.iter()) {
            let dataset = TGADataset::create_from_synthetic_data(&VirtualTGA {
                time: source.time.clone(),
                temperature: source.temperature.clone(),
                mass: vec![1.0; source.time.len()],
            })
            .unwrap();
            series
                .push(TGAExperiment::new(dataset).with_id(&source.meta.id))
                .unwrap();
            result.experiment_identity = series
                .get_experiment_by_id(&source.meta.id)
                .unwrap()
                .meta
                .identity()
                .to_string();
        }
        results[1].experiment_identity = "missing-stable-identity".into();
        let revision = series.document_revision();

        assert!(SublimationMethod::push_fitted_rates_to_series(&results, &mut series).is_err());
        assert_eq!(series.document_revision(), revision);
        assert!(
            !series
                .list_of_columns(ids[0])
                .unwrap()
                .contains(&"fitted_sublim_rate".to_string())
        );
    }
}
