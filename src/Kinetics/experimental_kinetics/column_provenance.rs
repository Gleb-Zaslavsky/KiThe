//! Column provenance for experimental kinetics columns.
//!
//! The goal is to keep a readable chain of how a column was produced:
//! raw import, binding, and transformation steps such as smoothing or resampling.
//! Each step can also carry a quality report when the operation preserves
//! row alignment and a before/after comparison is meaningful.

use crate::Kinetics::experimental_kinetics::math::ndarray_statistics::FilterQualityReport;

/// Full provenance chain for one column.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ColumnProvenance {
    /// Root columns that ultimately feed this column.
    pub root_columns: Vec<String>,
    /// Ordered transformation history for the current column.
    pub steps: Vec<ColumnTransformStep>,
}

/// One provenance step together with optional quality metadata.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ColumnTransformStep {
    pub input_columns: Vec<String>,
    pub output_column: String,
    pub kind: ColumnTransformKind,
    pub quality: Option<TransformQuality>,
    pub operation_id: Option<usize>,
    pub reversible: bool,
    /// Row coverage for the operation; absent in older serialized documents.
    #[serde(default)]
    pub coverage: Option<TransformCoverage>,
}

/// Counts valid and undefined rows without conflating gaps with trimmed edges.
#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub struct TransformCoverage {
    pub input_rows: usize,
    pub input_valid_rows: usize,
    pub input_missing_leading: usize,
    pub input_missing_internal: usize,
    pub input_missing_trailing: usize,
    #[serde(default)]
    pub input_non_finite_rows: usize,
    pub output_rows: usize,
    pub output_defined_rows: usize,
    pub output_undefined_leading: usize,
    pub output_undefined_internal: usize,
    pub output_undefined_trailing: usize,
    #[serde(default)]
    pub output_non_finite_rows: usize,
    pub rows_removed: usize,
}

/// Stable reference to an experiment used by a kinetic-method result.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct KineticSourceRef {
    pub experiment_identity: String,
    pub experiment_id_snapshot: String,
    pub columns: Vec<String>,
    #[serde(default)]
    pub column_units: Vec<(String, String)>,
    pub conditions: Vec<(String, f64)>,
}

impl TransformCoverage {
    pub fn from_values(input: &[Option<f64>], output: &[Option<f64>], rows_removed: usize) -> Self {
        fn counts(values: &[Option<f64>]) -> (usize, usize, usize, usize, usize) {
            let is_finite = |value: &Option<f64>| value.is_some_and(f64::is_finite);
            let first = values.iter().position(is_finite);
            let last = values.iter().rposition(is_finite);
            let non_finite = values
                .iter()
                .filter(|value| value.is_some_and(|value| !value.is_finite()))
                .count();
            match (first, last) {
                (Some(first), Some(last)) => (
                    values.iter().filter(|value| is_finite(value)).count(),
                    first,
                    values[first..=last]
                        .iter()
                        .filter(|value| !is_finite(value))
                        .count(),
                    values.len() - last - 1,
                    non_finite,
                ),
                _ => (0, values.len(), 0, 0, non_finite),
            }
        }

        let (
            input_valid_rows,
            input_missing_leading,
            input_missing_internal,
            input_missing_trailing,
            input_non_finite_rows,
        ) = counts(input);
        let (
            output_defined_rows,
            output_undefined_leading,
            output_undefined_internal,
            output_undefined_trailing,
            output_non_finite_rows,
        ) = counts(output);
        Self {
            input_rows: input.len(),
            input_valid_rows,
            input_missing_leading,
            input_missing_internal,
            input_missing_trailing,
            input_non_finite_rows,
            output_rows: output.len(),
            output_defined_rows,
            output_undefined_leading,
            output_undefined_internal,
            output_undefined_trailing,
            output_non_finite_rows,
            rows_removed,
        }
    }

    pub fn summary(&self) -> String {
        format!(
            "Input: {}/{} finite (undefined edges {}+{}, internal {}, non-finite {}); output: {}/{} finite (undefined edges {}+{}, internal {}, non-finite {}); rows removed: {}",
            self.input_valid_rows,
            self.input_rows,
            self.input_missing_leading,
            self.input_missing_trailing,
            self.input_missing_internal,
            self.input_non_finite_rows,
            self.output_defined_rows,
            self.output_rows,
            self.output_undefined_leading,
            self.output_undefined_trailing,
            self.output_undefined_internal,
            self.output_non_finite_rows,
            self.rows_removed,
        )
    }
}

/// Comparison target used by quality reports.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum QualityReference {
    PreviousStep,
    RawRoot,
    NamedColumn(String),
}

/// Quality status for a transformation.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum QualityStatus {
    Computed,
    NotApplicable(String),
    Failed(String),
}

/// Filter quality together with the comparison target and status.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct TransformQuality {
    pub compared_to: QualityReference,
    pub report: Option<FilterQualityReport>,
    pub status: QualityStatus,
}

/// The kind of transformation applied to a column.
///
/// This is intentionally compact and human-readable so it can be shown in GUI
/// tooltips, side panels, or debug logs without extra decoding.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum ColumnTransformKind {
    Raw {
        source: String,
    },
    Import {
        source: String,
    },
    Binding {
        role: String,
        unit: String,
    },
    RollingMean {
        window: usize,
    },
    SynchronizedRollingMean {
        window: usize,
        x_column: String,
        common_mask: bool,
        output_x_column: Option<String>,
    },
    Hampel {
        window: usize,
        n_sigma: f64,
        strategy: String,
    },
    SavitzkyGolay {
        window: usize,
        poly_order: usize,
        deriv: usize,
        delta: f64,
        mode: String,
    },
    Lowess {
        frac: f64,
    },
    SplineResample {
        time_col: String,
        new_time_col: String,
        n_points: usize,
        kind: String,
    },
    LsqSplineResample {
        time_col: String,
        new_time_col: String,
        n_points: usize,
        degree: usize,
        n_internal_knots: usize,
        solver: String,
    },
    Fitting {
        model: String,
        #[serde(default)]
        equation: String,
        x_col: String,
        y_col: String,
        method: String,
        parameters: Vec<(String, f64)>,
        r2: f64,
        tolerance: f64,
        max_iter: usize,
    },
    KineticMethod {
        method: String,
        #[serde(default)]
        model: Option<String>,
        #[serde(default)]
        solver: Option<String>,
        #[serde(default)]
        output_unit: String,
        #[serde(default)]
        parameters: Vec<(String, f64)>,
        #[serde(default)]
        sources: Vec<KineticSourceRef>,
        #[serde(default)]
        value_range: Option<(String, f64, f64)>,
        #[serde(default)]
        diagnostics: Vec<String>,
    },
    Formula {
        x_column: String,
        expression: String,
    },
    FormulaFromColumns {
        variable_columns: Vec<(String, String)>,
        expression: String,
    },
    Manual {
        operation: String,
        details: Option<String>,
    },
}

impl ColumnProvenance {
    /// Create provenance that starts from raw data.
    pub fn raw(column_name: impl Into<String>) -> Self {
        let column_name = column_name.into();
        Self {
            root_columns: vec![column_name.clone()],
            steps: vec![ColumnTransformStep::new(
                vec![column_name.clone()],
                column_name.clone(),
                ColumnTransformKind::Raw {
                    source: column_name,
                },
                None,
                None,
                false,
            )],
        }
    }

    /// Create provenance for a column imported from an external file.
    pub fn imported(column_name: impl Into<String>, source: impl Into<String>) -> Self {
        let column_name = column_name.into();
        let source = source.into();
        Self {
            root_columns: vec![source.clone()],
            steps: vec![ColumnTransformStep::new(
                vec![source.clone()],
                column_name.clone(),
                ColumnTransformKind::Import { source },
                None,
                None,
                false,
            )],
        }
    }

    /// Create provenance for a column that originated from a manual or external action.
    pub fn manual(
        column_name: impl Into<String>,
        operation: impl Into<String>,
        details: Option<String>,
    ) -> Self {
        let column_name = column_name.into();
        Self {
            root_columns: vec![column_name.clone()],
            steps: vec![ColumnTransformStep::new(
                vec![column_name.clone()],
                column_name.clone(),
                ColumnTransformKind::Manual {
                    operation: operation.into(),
                    details,
                },
                None,
                None,
                true,
            )],
        }
    }

    /// Create operation-level provenance for a result computed from one or more experiments.
    /// This deliberately does not claim row-by-row lineage for resampled method outputs.
    pub fn kinetic_method(
        output_column: impl Into<String>,
        method: impl Into<String>,
        model: Option<String>,
        solver: Option<String>,
        output_unit: impl Into<String>,
        parameters: Vec<(String, f64)>,
        sources: Vec<KineticSourceRef>,
        value_range: Option<(String, f64, f64)>,
        diagnostics: Vec<String>,
    ) -> Self {
        let output_column = output_column.into();
        let method = method.into();
        let input_columns = sources
            .iter()
            .flat_map(|source| {
                source
                    .columns
                    .iter()
                    .map(|column| format!("{}::{}", source.experiment_identity, column))
            })
            .collect::<Vec<_>>();
        let root_columns = input_columns.clone();
        Self {
            root_columns,
            steps: vec![ColumnTransformStep::new(
                input_columns,
                output_column,
                ColumnTransformKind::KineticMethod {
                    method,
                    model,
                    solver,
                    output_unit: output_unit.into(),
                    parameters,
                    sources,
                    value_range,
                    diagnostics,
                },
                None,
                None,
                false,
            )],
        }
    }

    /// Clone an existing provenance chain for a new column name.
    pub fn inherited(column_name: impl Into<String>, source: &ColumnProvenance) -> Self {
        let column_name = column_name.into();
        let mut cloned = source.clone();
        cloned.rename_output(column_name);
        cloned
    }

    /// Append one new step to the chain.
    pub fn append_step(&mut self, step: ColumnTransformStep) {
        for root in &step.input_columns {
            if !self.root_columns.contains(root) {
                self.root_columns.push(root.clone());
            }
        }
        self.steps.push(step);
    }

    /// Append a new step using the common transformation parameters.
    pub fn push_step(
        &mut self,
        input_columns: Vec<String>,
        output_column: impl Into<String>,
        kind: ColumnTransformKind,
        quality: Option<TransformQuality>,
        operation_id: Option<usize>,
        reversible: bool,
    ) {
        self.append_step(ColumnTransformStep::new(
            input_columns,
            output_column,
            kind,
            quality,
            operation_id,
            reversible,
        ));
    }

    /// Rename the current column without rewriting historical output names.
    pub fn rename_output(&mut self, new_name: impl Into<String>) {
        let new_name = new_name.into();
        if let Some(last_step) = self.steps.last_mut() {
            last_step.output_column = new_name;
        }
    }

    /// Human-readable history for GUI panels and logs.
    pub fn feed_lines(&self) -> Vec<String> {
        let mut lines = vec![format!("roots: {}", self.root_columns.join(", "))];
        lines.extend(
            self.steps
                .iter()
                .enumerate()
                .map(|(idx, step)| format!("{:02}: {}", idx, step.feed_line())),
        );
        lines
    }

    /// Human-readable history as a multiline block.
    pub fn feed_text(&self) -> String {
        if self.steps.is_empty() {
            format!(
                "Column provenance is empty for roots: {}",
                self.root_columns.join(", ")
            )
        } else {
            self.feed_lines().join("\n")
        }
    }
}

impl ColumnTransformStep {
    pub fn new(
        input_columns: Vec<String>,
        output_column: impl Into<String>,
        kind: ColumnTransformKind,
        quality: Option<TransformQuality>,
        operation_id: Option<usize>,
        reversible: bool,
    ) -> Self {
        Self {
            input_columns,
            output_column: output_column.into(),
            kind,
            quality,
            operation_id,
            reversible,
            coverage: None,
        }
    }

    pub fn feed_line(&self) -> String {
        let quality = self
            .quality
            .as_ref()
            .map(|q| format!("\n{}", q.pretty_lines().join("\n")))
            .unwrap_or_default();

        let coverage = self
            .coverage
            .as_ref()
            .map(|coverage| format!("\n    coverage: {}", coverage.summary()))
            .unwrap_or_default();

        format!(
            "{} -> {} | input: [{}] | reversible: {} | op_id: {:?}{}",
            self.kind,
            self.output_column,
            self.input_columns.join(", "),
            self.reversible,
            self.operation_id,
            format!("{}{}", quality, coverage)
        )
    }
}

impl TransformQuality {
    pub fn computed(report: FilterQualityReport, compared_to: QualityReference) -> Self {
        Self {
            compared_to,
            report: Some(report),
            status: QualityStatus::Computed,
        }
    }

    pub fn unavailable(compared_to: QualityReference, reason: impl Into<String>) -> Self {
        Self {
            compared_to,
            report: None,
            status: QualityStatus::Failed(reason.into()),
        }
    }

    pub fn pretty_lines(&self) -> Vec<String> {
        let direction = match &self.compared_to {
            QualityReference::PreviousStep => "previous step".to_string(),
            QualityReference::RawRoot => "raw root".to_string(),
            QualityReference::NamedColumn(name) => format!("column {}", name),
        };
        let status = self.status.to_string();
        let mut lines = vec![format!("    quality: {} ({})", status, direction)];
        if let Some(report) = &self.report {
            lines.extend([
                format!(
                    "      comparing {} -> {}",
                    report.column_raw, report.column_filtered
                ),
                format!("      RMSE: {:.6} (lower is better)", report.rmse),
                format!(
                    "      NRMSE: {:.6} (lower is better)",
                    report.normalized_rmse
                ),
                format!("      Corr: {:.6} (higher is better)", report.correlation),
                format!(
                    "      Roughness 1st: {:.6} (lower is better)",
                    report.roughness_ratio_1st
                ),
                format!(
                    "      Roughness 2nd: {:.6} (lower is better)",
                    report.roughness_ratio_2nd
                ),
            ]);
        }
        lines
    }
}

impl std::fmt::Display for QualityReference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            QualityReference::PreviousStep => write!(f, "previous_step"),
            QualityReference::RawRoot => write!(f, "raw_root"),
            QualityReference::NamedColumn(name) => write!(f, "column({})", name),
        }
    }
}

impl std::fmt::Display for QualityStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            QualityStatus::Computed => write!(f, "computed"),
            QualityStatus::NotApplicable(reason) => write!(f, "not_applicable({})", reason),
            QualityStatus::Failed(reason) => write!(f, "failed({})", reason),
        }
    }
}

impl std::fmt::Display for TransformQuality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.report {
            Some(report) => write!(
                f,
                "comparing {} vs {} [{}] | RMSE={:.6} | NRMSE={:.6} | Corr={:.6} | Roughness 1st={:.6} | Roughness 2nd={:.6}",
                report.column_raw,
                report.column_filtered,
                self.status,
                report.rmse,
                report.normalized_rmse,
                report.correlation,
                report.roughness_ratio_1st,
                report.roughness_ratio_2nd
            ),
            None => write!(f, "quality unavailable [{}]", self.status),
        }
    }
}

impl std::fmt::Display for ColumnTransformKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ColumnTransformKind::Raw { source } => write!(f, "raw({})", source),
            ColumnTransformKind::Import { source } => write!(f, "import({})", source),
            ColumnTransformKind::Binding { role, unit } => {
                write!(f, "binding(role={}, unit={})", role, unit)
            }
            ColumnTransformKind::RollingMean { window } => {
                write!(f, "rolling_mean(window={})", window)
            }
            ColumnTransformKind::SynchronizedRollingMean {
                window,
                x_column,
                common_mask,
                output_x_column,
            } => write!(
                f,
                "synchronized_rolling_mean(window={}, x={}, common_mask={}, output_x={:?})",
                window, x_column, common_mask, output_x_column
            ),
            ColumnTransformKind::Hampel {
                window,
                n_sigma,
                strategy,
            } => write!(
                f,
                "hampel(window={}, n_sigma={}, strategy={})",
                window, n_sigma, strategy
            ),
            ColumnTransformKind::SavitzkyGolay {
                window,
                poly_order,
                deriv,
                delta,
                mode,
            } => write!(
                f,
                "savitzky_golay(window={}, poly_order={}, deriv={}, delta={}, mode={})",
                window, poly_order, deriv, delta, mode
            ),
            ColumnTransformKind::Lowess { frac } => write!(f, "lowess(frac={})", frac),
            ColumnTransformKind::SplineResample {
                time_col,
                new_time_col,
                n_points,
                kind,
            } => write!(
                f,
                "spline_resample(time={}, new_time={}, n_points={}, kind={})",
                time_col, new_time_col, n_points, kind
            ),
            ColumnTransformKind::LsqSplineResample {
                time_col,
                new_time_col,
                n_points,
                degree,
                n_internal_knots,
                solver,
            } => write!(
                f,
                "lsq_spline_resample(time={}, new_time={}, n_points={}, degree={}, knots={}, solver={})",
                time_col, new_time_col, n_points, degree, n_internal_knots, solver
            ),
            ColumnTransformKind::Fitting {
                model,
                equation,
                x_col,
                y_col,
                method,
                parameters,
                r2,
                tolerance,
                max_iter,
            } => {
                let params = parameters
                    .iter()
                    .map(|(name, value)| format!("{}={:.6}", name, value))
                    .collect::<Vec<_>>()
                    .join(", ");
                write!(
                    f,
                    "fitting(model={}, equation={}, x={}, y={}, method={}, params=[{}], R2={:.6}, tol={}, max_iter={})",
                    model, equation, x_col, y_col, method, params, r2, tolerance, max_iter
                )
            }
            ColumnTransformKind::KineticMethod {
                method,
                model,
                solver,
                output_unit,
                parameters,
                sources,
                value_range,
                diagnostics,
            } => {
                let parameters = parameters
                    .iter()
                    .map(|(name, value)| format!("{name}={value:.6}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                let source_ids = sources
                    .iter()
                    .map(|source| source.experiment_id_snapshot.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                let range = value_range
                    .as_ref()
                    .map(|(name, min, max)| format!(", {name}=[{min:.6}, {max:.6}]"))
                    .unwrap_or_default();
                write!(
                    f,
                    "kinetic_method(method={method}, model={model:?}, solver={solver:?}, output_unit={output_unit}, params=[{parameters}], sources=[{source_ids}]{range}, diagnostics={})",
                    diagnostics.join("; ")
                )
            }
            ColumnTransformKind::Formula {
                x_column,
                expression,
            } => write!(f, "formula(x={}, y={})", x_column, expression),
            ColumnTransformKind::FormulaFromColumns {
                variable_columns,
                expression,
            } => {
                let inputs = variable_columns
                    .iter()
                    .map(|(variable, column)| format!("{variable}={column}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                write!(f, "formula(inputs=[{inputs}], y={expression})")
            }
            ColumnTransformKind::Manual { operation, details } => match details {
                Some(details) => write!(f, "manual({}: {})", operation, details),
                None => write!(f, "manual({})", operation),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::math::ndarray_statistics::FilterQualityReport;

    #[test]
    fn transform_quality_display_includes_all_report_metrics() {
        let report = FilterQualityReport {
            column_raw: "raw".to_string(),
            column_filtered: "filtered".to_string(),
            roughness_ratio_1st: 0.11,
            roughness_ratio_2nd: 0.22,
            rmse: 0.33,
            normalized_rmse: 0.44,
            correlation: 0.55,
        };
        let quality = TransformQuality::computed(report, QualityReference::PreviousStep);
        let rendered = quality.to_string();

        assert!(rendered.contains("comparing raw vs filtered"));
        assert!(rendered.contains("[computed]"));
        assert!(rendered.contains("Roughness 1st=0.110000"));
        assert!(rendered.contains("Roughness 2nd=0.220000"));
        assert!(rendered.contains("RMSE=0.330000"));
        assert!(rendered.contains("NRMSE=0.440000"));
        assert!(rendered.contains("Corr=0.550000"));
    }

    #[test]
    fn transform_quality_pretty_lines_are_human_readable() {
        let report = FilterQualityReport {
            column_raw: "mass".to_string(),
            column_filtered: "sg_mass".to_string(),
            roughness_ratio_1st: 0.171947,
            roughness_ratio_2nd: 0.122832,
            rmse: 4.442255,
            normalized_rmse: 0.114925,
            correlation: 0.993374,
        };
        let quality = TransformQuality::computed(report, QualityReference::PreviousStep);
        let rendered = quality.pretty_lines().join("\n");

        assert!(rendered.contains("quality: computed (previous step)"));
        assert!(rendered.contains("comparing mass -> sg_mass"));
        assert!(rendered.contains("RMSE: 4.442255"));
        assert!(rendered.contains("NRMSE: 0.114925"));
        assert!(rendered.contains("Corr: 0.993374"));
        assert!(rendered.contains("Roughness 1st: 0.171947"));
        assert!(rendered.contains("Roughness 2nd: 0.122832"));
    }

    #[test]
    fn unavailable_quality_has_status_without_fake_numeric_values() {
        let quality = TransformQuality::unavailable(
            QualityReference::PreviousStep,
            "too few aligned samples",
        );
        let lines = quality.pretty_lines().join("\n");
        assert!(lines.contains("failed(too few aligned samples)"));
        assert!(!lines.contains("RMSE:"));
        assert!(quality.report.is_none());
    }

    #[test]
    fn renaming_current_column_preserves_historical_step_outputs() {
        let mut provenance = ColumnProvenance::raw("mass");
        provenance.push_step(
            vec!["mass".to_string()],
            "sg_mass",
            ColumnTransformKind::SavitzkyGolay {
                window: 11,
                poly_order: 3,
                deriv: 0,
                delta: 1.0,
                mode: "FirPadding".to_string(),
            },
            None,
            Some(1),
            true,
        );

        provenance.rename_output("smoothed_mass");

        assert_eq!(provenance.steps[0].output_column, "mass");
        assert_eq!(provenance.steps[1].output_column, "smoothed_mass");
        assert_eq!(provenance.steps[1].input_columns, vec!["mass"]);
    }

    #[test]
    fn coverage_distinguishes_edges_from_internal_gaps_and_roundtrips() {
        let coverage = TransformCoverage::from_values(
            &[None, Some(1.0), None, Some(3.0), None],
            &[None, Some(1.1), None, Some(2.9), None],
            0,
        );
        assert_eq!(coverage.input_valid_rows, 2);
        assert_eq!(coverage.input_missing_leading, 1);
        assert_eq!(coverage.input_missing_internal, 1);
        assert_eq!(coverage.input_missing_trailing, 1);
        assert!(coverage.summary().contains("internal 1"));

        let mut provenance = ColumnProvenance::raw("mass");
        provenance.steps[0].coverage = Some(coverage);
        let encoded = serde_json::to_value(&provenance).unwrap();
        let decoded: ColumnProvenance = serde_json::from_value(encoded.clone()).unwrap();
        assert_eq!(
            decoded.steps[0]
                .coverage
                .as_ref()
                .unwrap()
                .input_missing_internal,
            1
        );

        let mut legacy = encoded;
        legacy["steps"][0]
            .as_object_mut()
            .unwrap()
            .remove("coverage");
        let decoded_legacy: ColumnProvenance = serde_json::from_value(legacy).unwrap();
        assert!(decoded_legacy.steps[0].coverage.is_none());
    }

    #[test]
    fn coverage_counts_non_finite_samples_as_invalid() {
        let coverage = TransformCoverage::from_values(
            &[None, Some(f64::NAN), Some(1.0), Some(f64::INFINITY), None],
            &[Some(1.0), Some(f64::NEG_INFINITY), None],
            0,
        );

        assert_eq!(coverage.input_valid_rows, 1);
        assert_eq!(coverage.input_missing_leading, 2);
        assert_eq!(coverage.input_missing_trailing, 2);
        assert_eq!(coverage.input_non_finite_rows, 2);
        assert_eq!(coverage.output_defined_rows, 1);
        assert_eq!(coverage.output_non_finite_rows, 1);
        assert!(coverage.summary().contains("non-finite 2"));

        let encoded = serde_json::to_value(&coverage).unwrap();
        let decoded: TransformCoverage = serde_json::from_value(encoded).unwrap();
        assert_eq!(decoded.input_non_finite_rows, 2);
        assert_eq!(decoded.output_non_finite_rows, 1);
    }
}
