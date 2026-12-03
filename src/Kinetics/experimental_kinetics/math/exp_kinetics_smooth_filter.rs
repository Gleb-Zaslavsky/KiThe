//! Preprocessing adapters for experimental-kinetics datasets.
//!
//! KiThe owns column/schema validation, output naming, units, provenance, and
//! error context. RustedSciThe owns the numerical filter and spline primitives;
//! their behavior is guarded here by integration regression tests.

use crate::Kinetics::experimental_kinetics::column_provenance::{
    ColumnTransformKind, TransformCoverage,
};
use crate::Kinetics::experimental_kinetics::math::ndarray_statistics::{
    FilterQualityReport, filter_quality_from_arrays, filter_quality_from_segments,
};
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
    AffectedColumns, ColumnNature, TGADataset, TGADomainError, TGASchema, Unit,
};
use RustedSciThe::numerical::data_processing::LSQSplines::{
    SolverKind, make_lsq_univariate_spline,
};
use RustedSciThe::numerical::data_processing::lowess_wrapper::{
    LowessConfig, lowess_smooth_values,
};
use RustedSciThe::numerical::data_processing::savgol2::SG_filter_dyn;
use RustedSciThe::numerical::data_processing::splines::{
    SplineKind, spline_eval, spline_keys, uniform_grid_from,
};
use log::{info, warn};
use ndarray::{Array1, s};
use polars::prelude::*;
use std::any::Any;
use std::collections::HashSet;
use std::time::Instant;
/* TODO!:
SG как альтернатива derive_rate

unit-инференс для SG-deriv

SciPy-like SG (#2) как отдельный mode

lazy-реализация rolling_mean_many


*/
//====================================================================
//SPLINES
//===========================================================================
pub fn extract_f64_column(df: &DataFrame, col: &str) -> Result<Vec<f64>, TGADomainError> {
    let s = df
        .column(col)
        .map_err(|_| TGADomainError::ColumnNotFound(col.into()))?;

    let actual_type = s.dtype().to_string();
    let s = s
        .cast(&DataType::Float64)
        .map_err(|_| TGADomainError::NonNumericColumn {
            column: col.into(),
            actual_type,
        })?;
    let s = s.f64().map_err(TGADomainError::PolarsError)?;

    if s.null_count() > 0 {
        return Err(TGADomainError::InvalidOperation(format!(
            "Operation does not support nulls in column '{}'",
            col
        )));
    }

    Ok(s.into_no_null_iter().collect())
}

fn extract_optional_f64_column(
    df: &DataFrame,
    col: &str,
) -> Result<Vec<Option<f64>>, TGADomainError> {
    let series = df
        .column(col)
        .map_err(|_| TGADomainError::ColumnNotFound(col.into()))?;
    let actual_type = series.dtype().to_string();
    let casted = series
        .cast(&DataType::Float64)
        .map_err(|_| TGADomainError::NonNumericColumn {
            column: col.into(),
            actual_type,
        })?;
    let values = casted.f64().map_err(TGADomainError::PolarsError)?;
    Ok(values.iter().collect())
}

/// Split aligned optional samples into contiguous finite runs without compacting
/// columns independently. Nulls delimit runs; NaN and infinities are invalid data.
fn aligned_finite_runs(
    x: &[Option<f64>],
    y: &[Option<f64>],
    x_name: &str,
    y_name: &str,
) -> Result<Vec<std::ops::Range<usize>>, TGADomainError> {
    if x.len() != y.len() {
        return Err(TGADomainError::InvalidOperation(format!(
            "Aligned columns '{x_name}' and '{y_name}' have different lengths"
        )));
    }
    for (name, values) in [(x_name, x), (y_name, y)] {
        let indices = values
            .iter()
            .enumerate()
            .filter_map(|(i, value)| value.filter(|v| !v.is_finite()).map(|_| i))
            .collect::<Vec<_>>();
        if !indices.is_empty() {
            return Err(TGADomainError::InvalidColumnValues {
                column: name.into(),
                details: "expected finite values or nulls".into(),
                indices,
            });
        }
    }
    let mut runs = Vec::new();
    let mut start = None;
    for i in 0..x.len() {
        let valid = x[i].is_some() && y[i].is_some();
        match (start, valid) {
            (None, true) => start = Some(i),
            (Some(begin), false) => {
                runs.push(begin..i);
                start = None;
            }
            _ => {}
        }
    }
    if let Some(begin) = start {
        runs.push(begin..x.len());
    }
    Ok(runs)
}

/// Find row-aligned runs where X and every requested signal are present.
fn common_finite_runs(
    columns: &[(&str, &[Option<f64>])],
) -> Result<Vec<std::ops::Range<usize>>, TGADomainError> {
    let Some((_, first)) = columns.first() else {
        return Err(TGADomainError::InvalidOperation(
            "At least one column is required to find valid data runs".into(),
        ));
    };
    for (name, values) in columns.iter().copied() {
        if values.len() != first.len() {
            return Err(TGADomainError::ExperimentDataLengthMismatch {
                experiment_id: "<dataset>".into(),
                column: name.into(),
                expected: first.len(),
                actual: values.len(),
            });
        }
        let invalid = values
            .iter()
            .enumerate()
            .filter_map(|(index, value)| value.filter(|value| !value.is_finite()).map(|_| index))
            .collect::<Vec<_>>();
        if !invalid.is_empty() {
            return Err(TGADomainError::InvalidColumnValues {
                column: name.into(),
                details: "expected finite values or nulls".into(),
                indices: invalid,
            });
        }
    }

    let row_is_valid = |index: usize| columns.iter().all(|(_, values)| values[index].is_some());
    let mut runs = Vec::new();
    let mut start = None;
    for index in 0..first.len() {
        match (start, row_is_valid(index)) {
            (None, true) => start = Some(index),
            (Some(begin), false) => {
                runs.push(begin..index);
                start = None;
            }
            _ => {}
        }
    }
    if let Some(begin) = start {
        runs.push(begin..first.len());
    }
    Ok(runs)
}

/// Evaluate a spline only over valid segments; gaps remain null in the output.
fn spline_values_on_grid(
    x: &[f64],
    y: &[f64],
    runs: &[std::ops::Range<usize>],
    grid: &[f64],
    kind: SplineKind,
    column: &str,
    operation: &str,
) -> Result<Vec<Option<f64>>, TGADomainError> {
    let mut output = vec![None; grid.len()];
    for run in runs {
        if run.len() < 2 {
            continue;
        }
        let xs = &x[run.clone()];
        let ys = &y[run.clone()];
        if xs.windows(2).any(|pair| pair[1] <= pair[0]) {
            return Err(TGADomainError::InvalidColumnValues {
                column: column.into(),
                details: "X must be strictly increasing within each valid data segment".into(),
                indices: run.clone().collect(),
            });
        }
        let begin = grid.partition_point(|value| *value < xs[0]);
        let end = grid.partition_point(|value| *value <= xs[xs.len() - 1]);
        if begin == end {
            continue;
        }

        let keys = spline_keys(xs, ys, kind).map_err(|error| {
            contextual_backend_error(
                operation,
                column,
                format!("spline construction failed on rows {run:?}: {error}"),
            )
        })?;
        let segment_grid = &grid[begin..end];
        let interior = segment_grid
            .iter()
            .copied()
            .filter(|value| *value > xs[0] && *value < xs[xs.len() - 1])
            .collect::<Vec<_>>();
        let evaluated = if interior.is_empty() {
            Vec::new()
        } else {
            spline_eval(keys, &interior).map_err(|error| {
                contextual_backend_error(
                    operation,
                    column,
                    format!("spline evaluation failed on rows {run:?}: {error}"),
                )
            })?
        };
        validate_backend_output(operation, column, &evaluated, interior.len())?;
        let mut interior_values = evaluated.into_iter();
        for (offset, value) in segment_grid.iter().copied().enumerate() {
            let result = if value == xs[0] {
                Some(ys[0])
            } else if value == xs[xs.len() - 1] {
                Some(ys[ys.len() - 1])
            } else {
                interior_values.next()
            };
            output[begin + offset] = result;
        }
        if interior_values.next().is_some() {
            return Err(contextual_backend_error(
                operation,
                column,
                "spline returned more values than requested",
            ));
        }
    }
    Ok(output)
}
pub fn resample_all_columns(
    df: &DataFrame,
    time_col: &str,
    x_new: &[f64],
    kind: SplineKind,
) -> Result<DataFrame, TGADomainError> {
    validate_spline_kind(kind)?;
    if x_new.len() < 2
        || x_new.iter().any(|value| !value.is_finite())
        || x_new.windows(2).any(|pair| pair[1] <= pair[0])
    {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "spline resampling".into(),
            details:
                "explicit output grid must contain at least two finite, strictly increasing points"
                    .into(),
        });
    }

    let x_old = extract_optional_f64_column(df, time_col)?;
    let signal_columns = df
        .columns()
        .iter()
        .filter(|column| column.name().as_str() != time_col)
        .map(|column| {
            let name = column.name().to_string();
            extract_optional_f64_column(df, &name).map(|values| (name, values))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if signal_columns.is_empty() {
        return Err(TGADomainError::InvalidOperation(
            "Spline resampling requires at least one signal column besides X".into(),
        ));
    }
    let mut aligned = Vec::with_capacity(signal_columns.len() + 1);
    aligned.push((time_col, x_old.as_slice()));
    aligned.extend(
        signal_columns
            .iter()
            .map(|(name, values)| (name.as_str(), values.as_slice())),
    );
    let runs = common_finite_runs(&aligned)?;
    if !runs.iter().any(|run| run.len() >= 2) {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "spline resampling".into(),
            details: "no contiguous complete-case segment has at least two points".into(),
        });
    }
    let mut previous_end = None;
    for run in &runs {
        let values = run
            .clone()
            .filter_map(|index| x_old[index])
            .collect::<Vec<_>>();
        if values.windows(2).any(|pair| pair[1] <= pair[0])
            || previous_end.is_some_and(|end| values[0] <= end)
        {
            return Err(TGADomainError::InvalidColumnValues {
                column: time_col.into(),
                details: "X must increase within and between complete-case segments".into(),
                indices: run.clone().collect(),
            });
        }
        previous_end = values.last().copied();
    }
    let valid_start = runs
        .iter()
        .find(|run| run.len() >= 2)
        .and_then(|run| x_old[run.start])
        .ok_or(TGADomainError::OutOfRange)?;
    let valid_end = runs
        .iter()
        .rev()
        .find(|run| run.len() >= 2)
        .and_then(|run| x_old[run.end - 1])
        .ok_or(TGADomainError::OutOfRange)?;
    if x_new[0] < valid_start || x_new[x_new.len() - 1] > valid_end {
        return Err(TGADomainError::OutOfRange);
    }

    let x_values = x_old
        .iter()
        .map(|value| value.unwrap_or(f64::NAN))
        .collect::<Vec<_>>();
    let mut resampled = Vec::with_capacity(signal_columns.len());
    for (name, values) in &signal_columns {
        let y_values = values
            .iter()
            .map(|value| value.unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        let output = spline_values_on_grid(
            &x_values,
            &y_values,
            &runs,
            x_new,
            kind,
            name,
            "resample_all_columns",
        )?;
        resampled.push((name.as_str(), output));
    }

    let output_time = (0..x_new.len())
        .map(|index| {
            resampled
                .iter()
                .any(|(_, values)| values[index].is_some())
                .then_some(x_new[index])
        })
        .collect::<Vec<_>>();
    let mut cols = Vec::with_capacity(df.width());
    for column in df.columns() {
        let name = column.name().as_str();
        if name == time_col {
            cols.push(Series::new(name.into(), output_time.clone()).into());
        } else {
            let values = resampled
                .iter()
                .find(|(column_name, _)| *column_name == name)
                .map(|(_, values)| values.clone())
                .ok_or_else(|| TGADomainError::ColumnNotFound(name.to_string()))?;
            cols.push(Series::new(name.into(), values).into());
        }
    }
    Ok(DataFrame::new(x_new.len(), cols)?)
}

//=======================================================================
//SMOOTHING API
//=======================================================================

#[derive(Clone, Copy, Debug)]
pub enum SGMode {
    FirPadding,
    // SciPyLike, // intentionally not implemented yet
}
#[derive(Debug, Clone)]
pub enum SmoothStrategy {
    RollingMean {
        window: usize,
    },

    Hampel {
        window: usize,
        n_sigma: f64,
        strategy: HampelStrategy,
    },

    SavitzkyGolay {
        window: usize,
        poly_order: usize,
        deriv: usize,
        delta: f64,
        mode: SGMode,
    },
    // --- placeholders ---
    Lowess {
        frac: f64,
    },

    Spline {
        knots: usize,
    },
}
#[derive(Debug, Clone)]
pub enum HampelStrategy {
    ReplaceWithMedian,
    ReplaceWithNaN,
    Drop,
}

fn hampel_median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 0 {
        v[n / 2 - 1] / 2.0 + v[n / 2] / 2.0
    } else {
        v[n / 2]
    }
}
fn median_abs_deviation(v: &[f64], med: f64) -> f64 {
    let devs: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
    hampel_median(devs)
}

fn default_output_name(prefix: &str, input_col: &str, output_col: Option<&str>) -> String {
    match output_col.map(str::trim) {
        Some(name) if !name.is_empty() => name.to_string(),
        _ => format!("{}{}", prefix, input_col),
    }
}

fn validate_filter_output(
    dataset: &TGADataset,
    input: &str,
    output: &str,
) -> Result<(), TGADomainError> {
    validate_output_mapping(dataset, &[input], &[output.to_string()])
}

fn validate_output_mapping(
    dataset: &TGADataset,
    inputs: &[&str],
    outputs: &[String],
) -> Result<(), TGADomainError> {
    if inputs.len() != outputs.len() {
        return Err(TGADomainError::InvalidOperation(format!(
            "Expected one output name per input column ({} inputs, {} outputs)",
            inputs.len(),
            outputs.len()
        )));
    }

    let frame_schema = dataset.frame.clone().collect_schema()?;
    let mut seen = HashSet::with_capacity(outputs.len());
    for (index, (&input, output)) in inputs.iter().zip(outputs).enumerate() {
        if output.trim().is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "Output column names cannot be empty".into(),
            ));
        }
        if !seen.insert(output.as_str()) {
            return Err(TGADomainError::ColumnAlreadyExists(output.clone()));
        }
        if inputs
            .iter()
            .enumerate()
            .any(|(other_index, other_input)| other_index != index && *other_input == output)
        {
            return Err(TGADomainError::ColumnAlreadyExists(output.clone()));
        }
        if output != input
            && (dataset.has_column_name(output) || frame_schema.get(output).is_some())
        {
            return Err(TGADomainError::ColumnAlreadyExists(output.clone()));
        }
    }
    Ok(())
}

fn validate_hampel_parameters(window: usize, n_sigma: f64) -> Result<(), TGADomainError> {
    if window < 3 || window % 2 == 0 || !n_sigma.is_finite() || n_sigma < 0.0 {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "Hampel".into(),
            details: "window must be odd and >= 3; n_sigma must be finite and >= 0".into(),
        });
    }
    Ok(())
}

fn hampel_drop_mask(
    column: &str,
    values: &[f64],
    window: usize,
    n_sigma: f64,
) -> Result<Vec<bool>, TGADomainError> {
    validate_hampel_parameters(window, n_sigma)?;
    if window > values.len() {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "Hampel".into(),
            details: format!("window {window} exceeds column length {}", values.len()),
        });
    }
    let mut keep = vec![true; values.len()];
    let half_window = window / 2;
    for index in half_window..(values.len() - half_window) {
        let window_values = &values[(index - half_window)..=(index + half_window)];
        let median = hampel_median(window_values.to_vec());
        let mad = median_abs_deviation(window_values, median);
        if !mad.is_finite() {
            return Err(TGADomainError::InvalidColumnValues {
                column: column.into(),
                details: "Hampel deviation overflowed".into(),
                indices: vec![index],
            });
        }
        if (values[index] - median).abs() > n_sigma * 1.4826 * mad {
            keep[index] = false;
        }
    }
    Ok(keep)
}

fn validate_spline_kind(kind: SplineKind) -> Result<(), TGADomainError> {
    if matches!(kind, SplineKind::Bezier(tension) if !tension.is_finite()) {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "spline resampling".into(),
            details: "Bezier tension must be finite".into(),
        });
    }
    Ok(())
}

fn uniform_grid_for_range(
    start: f64,
    end: f64,
    n_points: usize,
) -> Result<Vec<f64>, TGADomainError> {
    if n_points < 2 || !start.is_finite() || !end.is_finite() || end <= start {
        return Err(TGADomainError::InvalidFilterParameters {
            filter: "spline resampling".into(),
            details: "grid requires at least two points and a finite, increasing range".into(),
        });
    }
    let epsilon = (end - start) * 1e-12;
    let adjusted_start = start + epsilon;
    let adjusted_end = end - epsilon;
    let step = (adjusted_end - adjusted_start) / (n_points as f64 - 1.0);
    Ok((0..n_points)
        .map(|index| match index {
            0 => adjusted_start,
            last if last == n_points - 1 => adjusted_end,
            _ => adjusted_start + index as f64 * step,
        })
        .collect())
}

fn contextual_backend_error(
    operation: &str,
    column: &str,
    details: impl Into<String>,
) -> TGADomainError {
    TGADomainError::InvalidOperation(format!("RustedSciThe: {}", details.into())).with_context(
        operation,
        None,
        Some(column),
    )
}

fn validate_backend_output(
    operation: &str,
    column: &str,
    values: &[f64],
    expected_len: usize,
) -> Result<(), TGADomainError> {
    if values.len() != expected_len || values.iter().any(|value| !value.is_finite()) {
        return Err(TGADomainError::NoConvergence {
            method: operation.into(),
            details: format!(
                "backend returned {} values (expected {}) or non-finite output for column '{}'",
                values.len(),
                expected_len,
                column
            ),
        }
        .with_context(operation, None, Some(column)));
    }
    Ok(())
}

fn validate_lowess_inputs(
    operation: &str,
    column: &str,
    x_column: &str,
    x: &[f64],
    y: &[f64],
    config: &LowessConfig,
) -> Result<(), TGADomainError> {
    let invalid_parameters = |details: String| {
        TGADomainError::InvalidFilterParameters {
            filter: "LOWESS".into(),
            details: format!("{details} (X='{x_column}', Y='{column}')"),
        }
        .with_context(operation, None, Some(column))
    };

    config.validate().map_err(invalid_parameters)?;
    if !config.delta.is_finite() {
        return Err(invalid_parameters("delta must be finite".into()));
    }
    if x.len() != y.len() {
        return Err(invalid_parameters(format!(
            "x/y length mismatch: {} vs {}",
            x.len(),
            y.len()
        )));
    }
    if x.len() < 2 {
        return Err(invalid_parameters(
            "at least two paired samples are required".into(),
        ));
    }
    if x.windows(2).any(|pair| pair[1] <= pair[0]) {
        return Err(invalid_parameters(
            "X must be strictly increasing within each valid segment".into(),
        ));
    }

    let invalid_x: Vec<_> = x
        .iter()
        .enumerate()
        .filter_map(|(index, value)| (!value.is_finite()).then_some(index))
        .collect();
    let invalid_y: Vec<_> = y
        .iter()
        .enumerate()
        .filter_map(|(index, value)| (!value.is_finite()).then_some(index))
        .collect();
    if !invalid_x.is_empty() || !invalid_y.is_empty() {
        let mut indices = invalid_x;
        indices.extend(invalid_y);
        indices.sort_unstable();
        indices.dedup();
        return Err(TGADomainError::InvalidColumnValues {
            column: column.into(),
            details: "LOWESS requires finite x and y values".into(),
            indices,
        }
        .with_context(operation, None, Some(column)));
    }
    Ok(())
}

fn panic_payload_message(payload: &(dyn Any + Send)) -> String {
    if let Some(message) = payload.downcast_ref::<String>() {
        message.clone()
    } else if let Some(message) = payload.downcast_ref::<&'static str>() {
        (*message).to_string()
    } else {
        "backend panicked with a non-string payload".into()
    }
}

fn resolved_output_names(
    prefix: &str,
    input_cols: &[&str],
    output_cols: &[Option<&str>],
) -> Result<Vec<String>, TGADomainError> {
    if output_cols.is_empty() {
        return Ok(input_cols
            .iter()
            .map(|col| default_output_name(prefix, col, None))
            .collect());
    }

    if output_cols.len() != input_cols.len() {
        return Err(TGADomainError::InvalidOperation(format!(
            "Expected {} output column names, got {}",
            input_cols.len(),
            output_cols.len()
        )));
    }

    Ok(input_cols
        .iter()
        .zip(output_cols.iter())
        .map(|(&input, &output)| default_output_name(prefix, input, output))
        .collect())
}

fn paired_finite_segments(
    raw: &[Option<f64>],
    filtered: &[Option<f64>],
    input_valid: Option<&[bool]>,
) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let mut raw_segments = Vec::new();
    let mut filtered_segments = Vec::new();
    let mut current_raw = Vec::new();
    let mut current_filtered = Vec::new();
    for index in 0..raw.len().min(filtered.len()) {
        let input_is_valid = input_valid
            .and_then(|mask| mask.get(index))
            .copied()
            .unwrap_or(true);
        match (
            input_is_valid.then_some(raw[index]).flatten(),
            filtered[index],
        ) {
            (Some(raw), Some(filtered)) if raw.is_finite() && filtered.is_finite() => {
                current_raw.push(raw);
                current_filtered.push(filtered);
            }
            _ => {
                if !current_raw.is_empty() {
                    raw_segments.push(std::mem::take(&mut current_raw));
                    filtered_segments.push(std::mem::take(&mut current_filtered));
                }
            }
        }
    }
    if !current_raw.is_empty() {
        raw_segments.push(current_raw);
        filtered_segments.push(current_filtered);
    }
    (raw_segments, filtered_segments)
}

fn maybe_filter_quality(
    raw: &[Option<f64>],
    filtered: &[Option<f64>],
    raw_name: &str,
    filtered_name: &str,
) -> Option<FilterQualityReport> {
    if raw.len() != filtered.len() {
        return None;
    }
    if raw.iter().all(|value| value.is_some_and(f64::is_finite))
        && filtered
            .iter()
            .all(|value| value.is_some_and(f64::is_finite))
    {
        let raw = Array1::from_iter(raw.iter().map(|value| value.unwrap_or_default()));
        let filtered = Array1::from_iter(filtered.iter().map(|value| value.unwrap_or_default()));
        return filter_quality_from_arrays(&raw, &filtered, raw_name, filtered_name).ok();
    }
    let (raw_segments, filtered_segments) = paired_finite_segments(raw, filtered, None);
    filter_quality_from_segments(&raw_segments, &filtered_segments, raw_name, filtered_name).ok()
}

fn filter_coverage(
    input: &[Option<f64>],
    output: &[Option<f64>],
    rows_removed: usize,
) -> TransformCoverage {
    TransformCoverage::from_values(input, output, rows_removed)
}

fn synchronized_rolling_values(
    input: &[Option<f64>],
    runs: &[std::ops::Range<usize>],
    window: usize,
    column: &str,
) -> Result<Vec<Option<f64>>, TGADomainError> {
    let mut output = vec![None; input.len()];
    for run in runs.iter().filter(|run| run.len() >= window) {
        for end in run.start + window - 1..run.end {
            let start = end + 1 - window;
            let (sum, count) = input[start..=end]
                .iter()
                .filter_map(|value| *value)
                .fold((0.0, 0usize), |(sum, count), value| {
                    (sum + value, count + 1)
                });
            if count != window {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Internal alignment failure while computing synchronized rolling mean for '{column}'"
                )));
            }
            let mean = sum / window as f64;
            if !mean.is_finite() {
                return Err(TGADomainError::InvalidColumnValues {
                    column: column.into(),
                    details: "rolling mean produced a non-finite result".into(),
                    indices: vec![end],
                });
            }
            output[end] = Some(mean);
        }
    }
    Ok(output)
}

fn log_filter_quality(
    method: &str,
    raw_name: &str,
    filtered_name: &str,
    quality: Option<
        &crate::Kinetics::experimental_kinetics::math::ndarray_statistics::FilterQualityReport,
    >,
) {
    match quality {
        Some(report) => {
            info!(
                "{} quality for '{}' -> '{}': {}",
                method, raw_name, filtered_name, report
            );
        }
        None => {
            warn!(
                "{} quality for '{}' -> '{}' could not be computed",
                method, raw_name, filtered_name
            );
        }
    }
}

impl TGADataset {
    /// Counts exactly the rows removed by Hampel `Drop`, respecting null-delimited runs.
    /// This is a read-only preflight used to obtain informed user confirmation.
    pub fn hampel_drop_count(
        &self,
        col: &str,
        window: usize,
        n_sigma: f64,
    ) -> Result<usize, TGADomainError> {
        validate_hampel_parameters(window, n_sigma)?;
        let frame = self
            .frame
            .clone()
            .select([polars::prelude::col(col)])
            .collect()?;
        let values = extract_optional_f64_column(&frame, col)?;
        if window > values.len() {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Hampel".into(),
                details: format!("window {window} exceeds column length {}", values.len()),
            });
        }
        let invalid_indices = values
            .iter()
            .enumerate()
            .filter_map(|(index, value)| value.filter(|value| !value.is_finite()).map(|_| index))
            .collect::<Vec<_>>();
        if !invalid_indices.is_empty() {
            return Err(TGADomainError::InvalidColumnValues {
                column: col.to_string(),
                details: "Hampel requires finite values".into(),
                indices: invalid_indices,
            });
        }
        let valid_x = vec![Some(0.0); values.len()];
        let runs = aligned_finite_runs(&valid_x, &values, "<row index>", col)?;
        let mut dropped = 0;
        for run in runs.into_iter().filter(|run| run.len() >= window) {
            let segment = values[run]
                .iter()
                .filter_map(|value| *value)
                .collect::<Vec<_>>();
            let keep = hampel_drop_mask(col, &segment, window, n_sigma)?;
            dropped += keep.iter().filter(|keep| !**keep).count();
        }
        Ok(dropped)
    }

    pub fn smooth_columns(
        mut self,
        cols: &[&str],
        strategy: SmoothStrategy,
    ) -> Result<Self, TGADomainError> {
        for &col in cols {
            self = match &strategy {
                SmoothStrategy::RollingMean { window } => {
                    self.rolling_mean_as(col, *window, None)?
                }

                SmoothStrategy::Hampel {
                    window,
                    n_sigma,
                    strategy,
                } => self.hampel_filter_as(col, *window, *n_sigma, strategy.clone(), None)?,

                SmoothStrategy::SavitzkyGolay {
                    window,
                    poly_order,
                    deriv,
                    delta,
                    mode,
                } => match mode {
                    SGMode::FirPadding => {
                        self.sg_filter_column_as(col, *window, *poly_order, *deriv, *delta, None)?
                    }
                },

                SmoothStrategy::Lowess { frac } => {
                    self.lowess_filter_column_as(col, *frac, None)?
                }

                SmoothStrategy::Spline { .. } => {
                    return Err(TGADomainError::NotImplemented);
                }
            };
        }
        Ok(self)
    }
    /// Apply a trailing fixed-window mean without changing frame height.
    /// The first `window - 1` outputs and windows containing nulls are null.
    /// Input nulls are accepted; unit and nature are inherited by the output.
    pub fn rolling_mean_as(
        mut self,
        col_name: &str,
        window: usize,
        out_col: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        if window == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "rolling mean".into(),
                details: "window size must be greater than zero".into(),
            });
        }
        let out_col = default_output_name("rolling_", col_name, out_col);
        if out_col != col_name {
            self.ensure_column_name_is_available(&out_col)?;
        }
        let input_df = self.frame.clone().collect()?;
        if window > input_df.height() {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "rolling mean".into(),
                details: format!(
                    "window size {window} exceeds frame height {}",
                    input_df.height()
                ),
            });
        }
        let raw_values = extract_optional_f64_column(&input_df, col_name)?;

        let new_frame = self.frame.clone().with_column(
            col(col_name)
                .rolling_mean(RollingOptionsFixedWindow {
                    window_size: window,
                    min_periods: window,
                    ..Default::default()
                })
                .alias(&out_col),
        );
        let output_df = new_frame.clone().collect()?;
        let output_series = output_df.column(&out_col)?.f64()?;
        let filtered_values = output_series.iter().collect::<Vec<_>>();

        self.push_undo_snapshot();

        info!(
            "new column with rolling averaged data {:?} has been created",
            out_col
        );
        self.schema
            .update_schema_for_numeric_transform(col_name, &out_col);
        let quality = maybe_filter_quality(&raw_values, &filtered_values, col_name, &out_col);
        let coverage = filter_coverage(&raw_values, &filtered_values, 0);
        log_filter_quality("rolling_mean", col_name, &out_col, quality.as_ref());
        self.record_column_transform_with_coverage(
            col_name,
            &out_col,
            ColumnTransformKind::RollingMean { window },
            true,
            quality,
            Some(coverage),
        );
        self.log_operation(
            "rolling_mean",
            AffectedColumns::Specific(vec![out_col.clone()]),
            None,
            format!(
                "Rolling mean on '{}' -> '{}' (window={})",
                col_name, out_col, window
            ),
            true,
        );
        self.frame = output_df.lazy();

        Ok(self)
    }

    /// Apply one trailing rolling window to several signals using one shared
    /// complete-case mask. All output signals (and optional averaged X) are
    /// defined on exactly the same rows; source columns and frame height remain.
    pub fn rolling_mean_columns_synchronized_as(
        mut self,
        x_column: &str,
        columns: &[&str],
        out_columns: &[Option<&str>],
        window: usize,
        output_x_column: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        if columns.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "Synchronized rolling mean requires at least one signal column".into(),
            ));
        }
        if window == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synchronized rolling mean".into(),
                details: "window size must be greater than zero".into(),
            });
        }
        if self.schema.time.as_deref() != Some(x_column) {
            return Err(TGADomainError::InvalidOperation(format!(
                "Synchronized rolling mean must use the active time column '{}'; got '{x_column}'",
                self.schema.time.as_deref().unwrap_or("<unbound>")
            )));
        }
        if columns.contains(&x_column) {
            return Err(TGADomainError::InvalidOperation(
                "The X column cannot also be listed as a signal; enable averaged X instead".into(),
            ));
        }
        let mut unique_inputs = HashSet::with_capacity(columns.len());
        if columns.iter().any(|column| !unique_inputs.insert(*column)) {
            return Err(TGADomainError::InvalidOperation(
                "Signal columns in synchronized rolling mean must be unique".into(),
            ));
        }

        let out_names = resolved_output_names("rolling_", columns, out_columns)?;
        validate_output_mapping(&self, columns, &out_names)?;
        if out_names.iter().any(|name| name == x_column) {
            return Err(TGADomainError::ColumnAlreadyExists(x_column.into()));
        }

        let output_x_name = match output_x_column {
            Some(name) if name.trim().is_empty() => {
                return Err(TGADomainError::InvalidOperation(
                    "Averaged X output name cannot be empty".into(),
                ));
            }
            Some(name) => {
                self.ensure_column_name_is_available(name)?;
                if out_names.iter().any(|output| output == name) {
                    return Err(TGADomainError::ColumnAlreadyExists(name.into()));
                }
                Some(name.to_string())
            }
            None => None,
        };

        let mut input_frame = self.frame.clone().collect()?;
        if window > input_frame.height() {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synchronized rolling mean".into(),
                details: format!(
                    "window size {window} exceeds frame height {}",
                    input_frame.height()
                ),
            });
        }
        let x_values = extract_optional_f64_column(&input_frame, x_column)?;
        let signal_values = columns
            .iter()
            .map(|column| {
                extract_optional_f64_column(&input_frame, column).map(|values| (*column, values))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut aligned = Vec::with_capacity(signal_values.len() + 1);
        aligned.push((x_column, x_values.as_slice()));
        aligned.extend(
            signal_values
                .iter()
                .map(|(column, values)| (*column, values.as_slice())),
        );
        let runs = common_finite_runs(&aligned)?;
        if !runs.iter().any(|run| run.len() >= window) {
            let longest_run = runs.iter().map(|run| run.len()).max().unwrap_or(0);
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synchronized rolling mean".into(),
                details: format!(
                    "no complete-case segment is long enough for window {window}; longest segment has {longest_run} rows"
                ),
            });
        }

        let mut outputs = Vec::with_capacity(columns.len());
        for ((column, values), output_name) in signal_values.iter().zip(&out_names) {
            let output = synchronized_rolling_values(values, &runs, window, column)?;
            outputs.push((column, output_name, values, output));
        }
        let averaged_x = if output_x_name.is_some() {
            Some(synchronized_rolling_values(
                &x_values, &runs, window, x_column,
            )?)
        } else {
            None
        };

        for (_, output_name, _, output) in &outputs {
            input_frame
                .with_column(Series::new(output_name.as_str().into(), output.clone()).into())?;
        }
        if let (Some(name), Some(values)) = (&output_x_name, &averaged_x) {
            input_frame.with_column(Series::new(name.as_str().into(), values.clone()).into())?;
        }

        let common_inputs = std::iter::once(x_column.to_string())
            .chain(columns.iter().map(|column| (*column).to_string()))
            .collect::<Vec<_>>();
        self.push_undo_snapshot();
        for (column, output_name, input, output) in &outputs {
            self.schema
                .update_schema_for_numeric_transform(column, output_name);
            let quality = maybe_filter_quality(input, output, column, output_name);
            let coverage = filter_coverage(input, output, 0);
            log_filter_quality(
                "synchronized_rolling_mean",
                column,
                output_name,
                quality.as_ref(),
            );
            self.record_column_transform_with_inputs_and_coverage(
                column,
                output_name,
                common_inputs.clone(),
                ColumnTransformKind::SynchronizedRollingMean {
                    window,
                    x_column: x_column.to_string(),
                    common_mask: true,
                    output_x_column: output_x_name.clone(),
                },
                true,
                quality,
                Some(coverage),
            );
        }
        if let (Some(name), Some(output)) = (&output_x_name, &averaged_x) {
            self.schema
                .update_schema_for_numeric_transform(x_column, name);
            let quality = maybe_filter_quality(&x_values, output, x_column, name);
            let coverage = filter_coverage(&x_values, output, 0);
            self.record_column_transform_with_inputs_and_coverage(
                x_column,
                name,
                common_inputs,
                ColumnTransformKind::SynchronizedRollingMean {
                    window,
                    x_column: x_column.to_string(),
                    common_mask: true,
                    output_x_column: Some(name.clone()),
                },
                true,
                quality,
                Some(coverage),
            );
        }

        let mut affected = out_names;
        if let Some(name) = &output_x_name {
            affected.push(name.clone());
        }
        self.frame = input_frame.lazy();
        self.log_operation(
            "synchronized_rolling_mean",
            AffectedColumns::Specific(affected.clone()),
            None,
            format!(
                "Synchronized rolling mean on X='{x_column}' and signals {:?} (window={window}, common complete-case mask, outputs={affected:?})",
                columns
            ),
            true,
        );

        Ok(self)
    }

    pub fn rolling_mean(self, col_name: &str, window: usize) -> Result<Self, TGADomainError> {
        self.rolling_mean_as(col_name, window, Some(col_name))
    }
    /// Apply centered Hampel independently to each finite run.
    /// Existing nulls and run edges are preserved; `Drop` removes only detected rows.
    pub fn hampel_filter_as(
        self,
        col: &str,
        window: usize,
        n_sigma: f64,
        strategy: HampelStrategy,
        out_col: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        self.hampel_filter_null_safe_as(col, window, n_sigma, strategy, out_col)
    }
    pub fn hampel_filter(
        self,
        col: &str,
        window: usize,
        n_sigma: f64,
        strategy: HampelStrategy,
    ) -> Result<Self, TGADomainError> {
        self.hampel_filter_as(col, window, n_sigma, strategy, Some(col))
    }

    pub fn hampel_filter_null_safe_as(
        mut self,
        col: &str,
        window: usize,
        n_sigma: f64,
        strategy: HampelStrategy,
        out_col: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        self.ensure_row_identity()?;
        let out_col = default_output_name("hampel_", col, out_col);
        validate_hampel_parameters(window, n_sigma)?;
        validate_filter_output(&self, col, &out_col)?;
        let mut df = self.frame.clone().collect()?;
        if matches!(&strategy, HampelStrategy::Drop) {
            let has_resampled_columns = self.schema.columns.values().any(|meta| {
                meta.provenance.steps.iter().any(|step| {
                    matches!(
                        &step.kind,
                        ColumnTransformKind::SplineResample { .. }
                            | ColumnTransformKind::LsqSplineResample { .. }
                    )
                })
            });
            let bound_time_has_nulls = match self.schema.time.as_deref() {
                Some(time_col) => df.column(time_col)?.null_count() > 0,
                None => false,
            };
            if has_resampled_columns || bound_time_has_nulls {
                return Err(TGADomainError::InvalidOperation(
                    "Hampel Drop removes complete dataframe rows, but this dataset contains resampled columns or nulls in the bound time column. Use a replacement strategy or create a separate experiment on one shared grid.".into(),
                )
                .with_context("hampel_filter", None, Some(col)));
            }
        }
        let s = df.column(col)?.f64()?;

        let values: Vec<Option<f64>> = s.iter().collect();
        let invalid_indices: Vec<usize> = values
            .iter()
            .enumerate()
            .filter_map(|(index, value)| value.filter(|value| !value.is_finite()).map(|_| index))
            .collect();
        if !invalid_indices.is_empty() {
            return Err(TGADomainError::InvalidColumnValues {
                column: col.into(),
                details: "Hampel requires finite non-null values".into(),
                indices: invalid_indices,
            });
        }
        if window > values.len() {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Hampel".into(),
                details: format!("window {window} exceeds column length {}", values.len()),
            });
        }
        let is_drop = matches!(&strategy, HampelStrategy::Drop);
        let k = window / 2;
        let mut mask = vec![true; values.len()];
        let mut out = values.clone();
        let valid_x = vec![Some(0.0); values.len()];
        let runs = aligned_finite_runs(&valid_x, &values, "<row index>", col)?;
        let usable_run_count = runs.iter().filter(|run| run.len() >= window).count();
        if usable_run_count == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Hampel".into(),
                details: format!(
                    "no contiguous non-null segment is long enough for window {window}"
                ),
            }
            .with_context("hampel_filter", None, Some(col)));
        }
        let skipped_run_count = runs.len() - usable_run_count;
        if skipped_run_count > 0 {
            warn!(
                "Hampel skipped {} segment(s) shorter than window {} for column '{}'",
                skipped_run_count, window, col
            );
        }
        for run in runs.into_iter().filter(|run| run.len() >= window) {
            let segment = values[run.clone()]
                .iter()
                .filter_map(|value| *value)
                .collect::<Vec<_>>();
            if is_drop {
                let keep = hampel_drop_mask(col, &segment, window, n_sigma)?;
                for (offset, keep) in keep.into_iter().enumerate() {
                    if !keep {
                        mask[run.start + offset] = false;
                    }
                }
                continue;
            }
            for local in k..(segment.len() - k) {
                let window_values = &segment[(local - k)..=(local + k)];
                let median = hampel_median(window_values.to_vec());
                let mad = median_abs_deviation(window_values, median);
                if !mad.is_finite() {
                    return Err(TGADomainError::InvalidColumnValues {
                        column: col.into(),
                        details: "Hampel deviation overflowed".into(),
                        indices: vec![run.start + local],
                    });
                }
                if (segment[local] - median).abs() > n_sigma * 1.4826 * mad {
                    match strategy {
                        HampelStrategy::ReplaceWithMedian => out[run.start + local] = Some(median),
                        HampelStrategy::ReplaceWithNaN => out[run.start + local] = None,
                        HampelStrategy::Drop => {}
                    }
                }
            }
        }

        self.push_undo_snapshot();
        let new_df = df
            .with_column(Series::new(out_col.clone().into(), out).into())?
            .clone();
        let new_df = if is_drop {
            let mask = BooleanChunked::from_slice("mask".into(), &mask);
            new_df.filter(&mask)?
        } else {
            new_df
        };
        let result_values = extract_optional_f64_column(&new_df, &out_col)?;
        let filtered_values = (!is_drop).then_some(&result_values);
        info!(
            "new column with Hampel filtered data named {:?} has been created",
            out_col
        );
        let list_of_cols = &new_df.get_column_names();
        info!("now list of columns is {:?}", list_of_cols);
        self.schema
            .update_schema_for_numeric_transform(col, &out_col);
        let quality = filtered_values
            .and_then(|filtered| maybe_filter_quality(&values, filtered, col, &out_col));
        let coverage = filter_coverage(
            &values,
            &result_values,
            df.height().saturating_sub(new_df.height()),
        );
        log_filter_quality("hampel", col, &out_col, quality.as_ref());
        self.record_column_transform_with_coverage(
            col,
            &out_col,
            ColumnTransformKind::Hampel {
                window,
                n_sigma,
                strategy: format!("{:?}", &strategy),
            },
            true,
            quality,
            Some(coverage),
        );
        self.log_operation(
            "hampel_filter_null_safe",
            if is_drop {
                AffectedColumns::All
            } else {
                AffectedColumns::Specific(vec![out_col.clone()])
            },
            None,
            format!(
                "Null-safe Hampel filter on '{}' -> '{}' (window={}, n_sigma={}, strategy={:?})",
                col, out_col, window, n_sigma, strategy
            ),
            true,
        );
        let lineage = if is_drop {
            self.lineage_for_frame(&new_df.clone().lazy())?
        } else {
            self.data_lineage.clone()
        };
        self.frame = new_df.clone().lazy();
        self.data_lineage = lineage;
        Ok(self)
    }
    pub fn hampel_filter_null_safe(
        self,
        col: &str,
        window: usize,
        n_sigma: f64,
        strategy: HampelStrategy,
    ) -> Result<Self, TGADomainError> {
        self.hampel_filter_null_safe_as(col, window, n_sigma, strategy, Some(col))
    }
    /*
    pub fn ewm_mean(
        mut self,
        col_name: &str,
        alpha: f64,
    ) -> Self {
        self.frame = self.frame.with_column(
            col(col_name)
                .ewm_mean(EWMOptions {
                    alpha,
                    adjust: true,
                    min_periods: 1,
                    ..Default::default()
                })
                .alias(col_name)
        );
        self
    }
    */
    /// Apply Savitzky-Golay independently to contiguous finite runs.
    /// Nearest-value padding applies at each run's edges; nulls and runs shorter
    /// than the window remain null, and no filtering crosses a gap.
    pub fn sg_filter_column_as(
        mut self,
        col: &str,
        window: usize,
        poly_order: usize,
        deriv: usize,
        delta: f64,
        out_col: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        let out_col = default_output_name("sg_", col, out_col);
        if window < 3
            || window % 2 == 0
            || poly_order > window.saturating_sub(2)
            || deriv > poly_order
            || !delta.is_finite()
            || delta <= 0.0
        {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Savitzky-Golay".into(),
                details: "window must be odd and >= poly_order + 2; deriv <= poly_order; delta must be finite and > 0".into(),
            }
            .with_context("sg_filter_column", None, Some(col)));
        }
        validate_filter_output(&self, col, &out_col)?;
        if deriv > 0 && out_col == col {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Savitzky-Golay derivative".into(),
                details: "derivatives must use a separate output column; overwriting the source would corrupt its signal role and unit".into(),
            }
            .with_context("sg_filter_column", None, Some(col)));
        }
        let mut df = self.frame.clone().collect()?;

        let raw_values = extract_optional_f64_column(&df, col)?;
        let valid_x = vec![Some(0.0); raw_values.len()];
        let runs = aligned_finite_runs(&valid_x, &raw_values, "<row index>", col)?;
        if !runs.iter().any(|run| run.len() >= window) {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "Savitzky-Golay".into(),
                details: format!(
                    "no contiguous finite segment contains the requested window of {window} points"
                ),
            }
            .with_context("sg_filter_column", None, Some(col)));
        }
        let mut filtered = vec![None; raw_values.len()];
        for run in runs.into_iter().filter(|run| run.len() >= window) {
            let segment = raw_values[run.clone()]
                .iter()
                .filter_map(|value| *value)
                .collect::<Vec<_>>();
            // The backend exposes a panic-based legacy API; contain it at this boundary.
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                SG_filter_dyn(segment.iter(), window, poly_order, Some(deriv), Some(delta))
            })).map_err(|payload| contextual_backend_error(
                "sg_filter_column", col,
                format!("Savitzky-Golay failed (window={window}, poly_order={poly_order}, deriv={deriv}, delta={delta}): {}", panic_payload_message(payload.as_ref())),
            ))?;
            validate_backend_output("sg_filter_column", col, &result, segment.len())?;
            for (offset, value) in result.into_iter().enumerate() {
                filtered[run.start + offset] = Some(value);
            }
        }
        let values = Column::new(out_col.clone().into(), filtered.clone());
        let new_df = df
            .with_column(values)
            .map_err(TGADomainError::PolarsError)?;
        let filtered_values = extract_optional_f64_column(&new_df, &out_col)?;

        self.push_undo_snapshot();
        info!(
            "new column with SG filtered data named {:?} has been created",
            out_col
        );
        let list_of_cols = &new_df.get_column_names();
        info!("now list of columns is {:?}", list_of_cols);
        self.frame = new_df.clone().lazy();
        let coverage = filter_coverage(&raw_values, &filtered_values, 0);
        let quality = if deriv == 0 {
            self.schema
                .update_schema_for_numeric_transform(col, &out_col);
            let quality = maybe_filter_quality(&raw_values, &filtered_values, col, &out_col);
            log_filter_quality("savitzky_golay", col, &out_col, quality.as_ref());
            quality
        } else {
            self.schema.add_derivative_column(col, &out_col, deriv);
            info!("Savitzky-Golay derivative output '{out_col}' is not scored as a smoother");
            None
        };
        self.record_column_transform_with_coverage(
            col,
            &out_col,
            ColumnTransformKind::SavitzkyGolay {
                window,
                poly_order,
                deriv,
                delta,
                mode: "FirPadding".to_string(),
            },
            true,
            quality,
            Some(coverage),
        );
        self.log_operation(
            "sg_filter_column",
            AffectedColumns::Specific(vec![out_col.clone()]),
            None,
            format!(
                "Savitzky-Golay filter on '{}' -> '{}' (window={}, order={}, deriv={})",
                col, out_col, window, poly_order, deriv
            ),
            true,
        );
        Ok(self)
    }
    pub fn sg_filter_column(
        self,
        col: &str,
        window: usize,
        poly_order: usize,
        deriv: usize,
        delta: f64,
    ) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        let S = self.sg_filter_column_as(col, window, poly_order, deriv, delta, Some(col))?;
        info!(
            "SG filter completed in {:?} ms",
            start.elapsed().as_millis()
        );
        Ok(S)
    }
    //===============================================================================
    /// Apply LOWESS against bound time (or row indices when time is unbound).
    /// It preserves row alignment and smooths each contiguous finite segment.
    pub fn lowess_filter_column(self, col: &str, frac: f64) -> Result<Self, TGADomainError> {
        self.lowess_filter_column_as(col, frac, Some(col))
    }

    pub fn lowess_filter_column_as(
        mut self,
        col: &str,
        frac: f64,
        out_col: Option<&str>,
    ) -> Result<Self, TGADomainError> {
        let out_col = default_output_name("lowess_", col, out_col);
        let mut df = self.frame.clone().collect()?;
        let raw_values = extract_optional_f64_column(&df, col)?;
        let (x_name, x_values) = if let Some(time_col) = self.schema.time.as_deref() {
            (
                time_col.to_string(),
                extract_optional_f64_column(&df, time_col)?,
            )
        } else {
            (
                "<row index>".to_string(),
                (0..df.height()).map(|i| Some(i as f64)).collect(),
            )
        };
        let runs = aligned_finite_runs(&x_values, &raw_values, &x_name, col)?;
        let cfg = LowessConfig {
            fraction: frac,
            ..LowessConfig::default()
        };
        validate_filter_output(&self, col, &out_col)?;
        if !runs.iter().any(|run| run.len() >= 2) {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LOWESS".into(),
                details: format!(
                    "no contiguous X/Y segment has at least two points (X='{x_name}', Y='{col}')"
                ),
            });
        }
        let mut filtered = vec![None; raw_values.len()];
        for run in runs.into_iter().filter(|run| run.len() >= 2) {
            let x = x_values[run.clone()]
                .iter()
                .filter_map(|v| *v)
                .collect::<Vec<_>>();
            let y = raw_values[run.clone()]
                .iter()
                .filter_map(|v| *v)
                .collect::<Vec<_>>();
            validate_lowess_inputs("lowess_filter_column", col, &x_name, &x, &y, &cfg)?;
            let output = lowess_smooth_values(&x, &y, &cfg).map_err(|e| {
                contextual_backend_error(
                    "lowess_filter_column",
                    col,
                    format!(
                        "LOWESS failed on rows {}..{} (config={cfg:?}): {e:?}",
                        run.start, run.end
                    ),
                )
            })?;
            validate_backend_output("lowess_filter_column", col, &output, y.len())?;
            for (offset, value) in output.into_iter().enumerate() {
                filtered[run.start + offset] = Some(value);
            }
        }
        self.push_undo_snapshot();
        df.with_column(Column::new(out_col.clone().into(), filtered.clone()))?;
        self.schema
            .update_schema_for_numeric_transform(col, &out_col);
        let quality = maybe_filter_quality(&raw_values, &filtered, col, &out_col);
        let coverage = filter_coverage(&raw_values, &filtered, 0);
        log_filter_quality("lowess", col, &out_col, quality.as_ref());
        self.frame = df.lazy();
        self.record_column_transform_with_coverage(
            col,
            &out_col,
            ColumnTransformKind::Lowess { frac },
            true,
            quality,
            Some(coverage),
        );
        self.log_operation(
            "lowess_filter",
            AffectedColumns::Specific(vec![out_col.clone()]),
            None,
            format!(
                "LOWESS filter on '{}' -> '{}' (fraction={})",
                col, out_col, frac
            ),
            true,
        );
        Ok(self)
    }

    pub fn lowess_smooth_column(
        self,
        time_col: &str,
        column: &str,
        config: LowessConfig,
    ) -> Result<Self, TGADomainError> {
        self.lowess_smooth_column_as(time_col, column, Some(column), config)
    }

    pub fn lowess_smooth_column_as(
        self,
        time_col: &str,
        column: &str,
        out_column: Option<&str>,
        config: LowessConfig,
    ) -> Result<Self, TGADomainError> {
        self.lowess_smooth_columns_as(time_col, &[column], &[out_column], config)
    }

    pub fn lowess_smooth_columns(
        self,
        time_col: &str,
        columns: &[&str],
        config: LowessConfig,
    ) -> Result<Self, TGADomainError> {
        let out_cols: Vec<Option<&str>> = columns.iter().map(|&col| Some(col)).collect();
        self.lowess_smooth_columns_as(time_col, columns, &out_cols, config)
    }

    /// Smooth multiple columns against X using one shared null mask.
    /// Frame height and row positions are preserved; nulls split independent runs.
    pub fn lowess_smooth_columns_as(
        mut self,
        time_col: &str,
        columns: &[&str],
        out_columns: &[Option<&str>],
        config: LowessConfig,
    ) -> Result<Self, TGADomainError> {
        let mut df = self.frame.clone().collect()?;
        if columns.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "LOWESS requires at least one data column".into(),
            ));
        }
        let out_names = resolved_output_names("lowess_", columns, out_columns)?;
        let x = extract_optional_f64_column(&df, time_col)?;
        validate_output_mapping(&self, columns, &out_names)?;
        let inputs = columns
            .iter()
            .map(|column| extract_optional_f64_column(&df, column).map(|values| (*column, values)))
            .collect::<Result<Vec<_>, _>>()?;
        let mut aligned = Vec::with_capacity(inputs.len() + 1);
        aligned.push((time_col, x.as_slice()));
        aligned.extend(
            inputs
                .iter()
                .map(|(column, values)| (*column, values.as_slice())),
        );
        let runs = common_finite_runs(&aligned)?;
        if !runs.iter().any(|run| run.len() >= 2) {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LOWESS".into(),
                details: format!(
                    "no contiguous segment has at least two aligned samples across X='{time_col}' and columns {columns:?}"
                ),
            }
            .with_context("lowess_smooth_columns", None, Some(time_col)));
        }

        let mut results = Vec::with_capacity(columns.len());
        for ((col, raw_values), out_name) in inputs.iter().zip(out_names.iter()) {
            let mut smoothed_values = vec![None; raw_values.len()];
            for run in runs.iter().filter(|run| run.len() >= 2) {
                let x_run = run.clone().filter_map(|index| x[index]).collect::<Vec<_>>();
                let y_run = run
                    .clone()
                    .filter_map(|index| raw_values[index])
                    .collect::<Vec<_>>();
                validate_lowess_inputs(
                    "lowess_smooth_columns",
                    col,
                    time_col,
                    &x_run,
                    &y_run,
                    &config,
                )?;
                let output = lowess_smooth_values(&x_run, &y_run, &config).map_err(|error| {
                    contextual_backend_error(
                        "lowess_smooth_columns",
                        col,
                        format!(
                            "LOWESS fit failed on rows {}..{} (config={config:?}): {error:?}",
                            run.start, run.end
                        ),
                    )
                })?;
                validate_backend_output("lowess_smooth_columns", col, &output, y_run.len())?;
                for (offset, value) in output.iter().copied().enumerate() {
                    smoothed_values[run.start + offset] = Some(value);
                }
            }
            results.push((col, out_name, smoothed_values));
        }

        for (_, out_name, values) in &results {
            df = df
                .with_column(Column::new((*out_name).clone().into(), values.clone()))?
                .clone();
        }
        self.push_undo_snapshot();
        for ((col, raw_values), (_, out_name, output)) in inputs.iter().zip(results.iter()) {
            let quality = maybe_filter_quality(raw_values, output, col, out_name);
            let coverage = filter_coverage(raw_values, output, 0);
            log_filter_quality("lowess", col, out_name, quality.as_ref());

            self.schema
                .update_schema_for_numeric_transform(col, out_name);
            self.record_column_transform_with_coverage(
                col,
                out_name,
                ColumnTransformKind::Lowess {
                    frac: config.fraction,
                },
                true,
                quality,
                Some(coverage),
            );
        }

        self.frame = df.lazy();
        self.log_operation(
            "lowess_smooth_columns",
            AffectedColumns::Specific(out_names.clone()),
            None,
            format!(
                "LOWESS smoothing of columns {:?} using '{}' (fraction={})",
                columns, time_col, config.fraction
            ),
            true,
        );
        Ok(self)
    }

    //===============================================================================

    // SPLINES

    /// Resample selected values on a new grid while preserving the frame's row count.
    ///
    /// Existing columns remain in the frame. Nulls in X or any selected signal split
    /// independent spline segments; unsupported grid points remain null in all outputs.
    /// Outputs are padded with trailing nulls when `n_points` is smaller than the source height.
    /// With explicit output names, source columns remain unchanged; omitted names
    /// overwrite the selected columns. Output metadata inherits unit and nature,
    /// records a numeric-derived origin, and the active binding follows the output.
    pub fn spline_resample_columns(
        self,
        time_col: &str,
        new_time_col: &str,
        columns: &[&str],
        n_points: usize,
        kind: SplineKind,
    ) -> Result<Self, TGADomainError> {
        let out_cols: Vec<Option<&str>> = columns.iter().map(|&col| Some(col)).collect();
        self.spline_resample_columns_as(time_col, new_time_col, columns, &out_cols, n_points, kind)
    }

    pub fn spline_resample_columns_as(
        mut self,
        time_col: &str,
        new_time_col: &str,
        columns: &[&str],
        out_columns: &[Option<&str>],
        n_points: usize,
        kind: SplineKind,
    ) -> Result<Self, TGADomainError> {
        validate_spline_kind(kind)?;
        let mut df = self.frame.clone().collect()?;
        let n = df.height();
        if n_points < 2 || n_points > n {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "spline resampling".into(),
                details: format!(
                    "n_points must be in 2..=frame height (requested {}, rows {})",
                    n_points, n
                ),
            }
            .with_context("spline_resample", None, Some(time_col)));
        }
        if columns.is_empty() || columns.contains(&time_col) {
            return Err(TGADomainError::InvalidOperation(
                "Spline resampling requires at least one non-time data column".into(),
            ));
        }
        let out_names = resolved_output_names("spline_", columns, out_columns)?;

        let t_old = extract_optional_f64_column(&df, time_col)?;
        let y_old = columns
            .iter()
            .map(|column| extract_optional_f64_column(&df, column).map(|values| (*column, values)))
            .collect::<Result<Vec<_>, _>>()?;
        let mut aligned_columns = Vec::with_capacity(y_old.len() + 1);
        aligned_columns.push((time_col, t_old.as_slice()));
        aligned_columns.extend(
            y_old
                .iter()
                .map(|(column, values)| (*column, values.as_slice())),
        );
        let runs = common_finite_runs(&aligned_columns)?;
        let usable_runs = runs.iter().filter(|run| run.len() >= 2).count();
        if usable_runs == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "spline resampling".into(),
                details: "at least one contiguous segment with two aligned X/Y samples is required"
                    .into(),
            }
            .with_context("spline_resample", None, Some(time_col)));
        }
        let mut previous_end = None;
        for run in &runs {
            let values = run
                .clone()
                .filter_map(|index| t_old[index])
                .collect::<Vec<_>>();
            if values.windows(2).any(|pair| pair[1] <= pair[0])
                || previous_end.is_some_and(|end| values[0] <= end)
            {
                return Err(TGADomainError::InvalidOperation(
                    "Spline resampling requires strictly increasing time within and between valid segments".into(),
                ));
            }
            previous_end = values.last().copied();
        }
        let valid_start = runs
            .iter()
            .find(|run| run.len() >= 2)
            .and_then(|run| t_old[run.start])
            .ok_or_else(|| TGADomainError::InvalidOperation("No usable spline segment".into()))?;
        let valid_end = runs
            .iter()
            .rev()
            .find(|run| run.len() >= 2)
            .and_then(|run| t_old[run.end - 1])
            .ok_or_else(|| TGADomainError::InvalidOperation("No usable spline segment".into()))?;
        if valid_end <= valid_start {
            return Err(TGADomainError::InvalidOperation(
                "Spline resampling requires a non-empty time range".into(),
            ));
        }
        let t_grid = uniform_grid_for_range(valid_start, valid_end, n_points)
            .map_err(|error| error.with_context("spline_resample", None, Some(time_col)))?;
        validate_backend_output("spline_resample", time_col, &t_grid, n_points)?;
        let mut all_inputs = columns.to_vec();
        all_inputs.push(time_col);
        let mut all_outputs = out_names.clone();
        all_outputs.push(new_time_col.to_string());
        validate_output_mapping(&self, &all_inputs, &all_outputs)?;
        let x_values = t_old
            .iter()
            .map(|value| value.unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        let mut computed = Vec::with_capacity(columns.len());
        for ((col, y_values), out_name) in y_old.iter().zip(out_names.iter()) {
            let y_values = y_values.iter().copied().collect::<Vec<_>>();
            let y_grid = spline_values_on_grid(
                &x_values,
                &y_values
                    .iter()
                    .map(|value| value.unwrap_or(f64::NAN))
                    .collect::<Vec<_>>(),
                &runs,
                &t_grid,
                kind,
                col,
                "spline_resample",
            )?;
            computed.push((*col, out_name.clone(), y_grid));
        }

        for (_, out_name, y_grid) in &computed {
            let mut output = y_grid.clone();
            output.resize(n, None);
            let y_series = Column::new(out_name.clone().into(), output);
            df = df.with_column(y_series)?.clone();
        }
        let mut time_values = (0..n_points)
            .map(|index| {
                computed
                    .iter()
                    .any(|(_, _, values)| values[index].is_some())
                    .then_some(t_grid[index])
            })
            .collect::<Vec<_>>();
        let time_coverage = filter_coverage(&t_old, &time_values, 0);
        time_values.resize(n, None);
        let time_column = Column::new(new_time_col.into(), time_values);
        df = df.with_column(time_column)?.clone();

        self.push_undo_snapshot();
        for (col, out_name, y_grid) in computed {
            self.schema
                .update_schema_for_numeric_transform(col, &out_name);
            let source_values = y_old
                .iter()
                .find(|(source, _)| *source == col)
                .map(|(_, values)| values.as_slice())
                .unwrap_or(&[]);
            let coverage = filter_coverage(source_values, &y_grid, 0);
            self.record_column_transform_with_coverage(
                col,
                &out_name,
                ColumnTransformKind::SplineResample {
                    time_col: time_col.to_string(),
                    new_time_col: new_time_col.to_string(),
                    n_points,
                    kind: format!("{:?}", kind),
                },
                true,
                None,
                Some(coverage),
            );
        }
        self.schema
            .update_schema_for_numeric_transform(time_col, new_time_col);
        self.record_column_transform_with_coverage(
            time_col,
            new_time_col,
            ColumnTransformKind::SplineResample {
                time_col: time_col.to_string(),
                new_time_col: new_time_col.to_string(),
                n_points,
                kind: format!("{:?}", kind),
            },
            true,
            None,
            Some(time_coverage),
        );
        let list_of_cols = &df.get_column_names();
        info!("now list of columns is {:?}", list_of_cols);
        self.frame = df.lazy();
        self.log_operation(
            "spline_resample",
            AffectedColumns::All,
            None,
            format!(
                "Spline resampling of {:?} on {} contiguous valid segment(s), time '{}' -> '{}' (points={}, kind={:?}); gaps remain null",
                columns, usable_runs, time_col, new_time_col, n_points, kind
            ),
            true,
        );
        info!(
            "new columns with splined data named {:?} have been created",
            out_columns
        );

        Ok(self)
    }

    pub fn lsq_spline_resample_column(
        self,
        time_col: &str,
        new_time_col: &str,
        column: &str,
        n_points: usize,
    ) -> Result<Self, TGADomainError> {
        self.lsq_spline_resample_column_as(
            time_col,
            new_time_col,
            column,
            Some(column),
            n_points,
            3,
            24,
            SolverKind::Banded,
        )
    }

    pub fn lsq_spline_resample_column_as(
        self,
        time_col: &str,
        new_time_col: &str,
        column: &str,
        out_column: Option<&str>,
        n_points: usize,

        degree: usize,
        n_internal_knots: usize,
        solver: SolverKind,
    ) -> Result<Self, TGADomainError> {
        self.lsq_spline_resample_columns_as(
            time_col,
            new_time_col,
            &[column],
            &[out_column],
            n_points,
            degree,
            n_internal_knots,
            solver,
        )
    }

    pub fn lsq_spline_resample_columns(
        self,
        time_col: &str,
        new_time_col: &str,
        columns: &[&str],
        n_points: usize,
    ) -> Result<Self, TGADomainError> {
        let out_cols: Vec<Option<&str>> = columns.iter().map(|&col| Some(col)).collect();
        self.lsq_spline_resample_columns_as(
            time_col,
            new_time_col,
            columns,
            &out_cols,
            n_points,
            3,
            24,
            SolverKind::Banded,
        )
    }

    /// Fit each selected signal on contiguous complete-case runs only.
    /// The shared output time and signal columns retain nulls at unsupported
    /// grid points, so a later filter can continue without bridging gaps.
    pub fn lsq_spline_resample_columns_as(
        mut self,
        time_col: &str,
        new_time_col: &str,
        columns: &[&str],
        out_columns: &[Option<&str>],
        n_points: usize,
        degree: usize,
        n_internal_knots: usize,
        solver: SolverKind,
    ) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        if n_points < 2 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LSQ spline resampling".into(),
                details: "n_points must be >= 2".into(),
            }
            .with_context("lsq_spline_resample", None, Some(time_col)));
        }
        if degree == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LSQ spline resampling".into(),
                details: "degree must be >= 1".into(),
            }
            .with_context("lsq_spline_resample", None, Some(time_col)));
        }

        let time_unit = self
            .schema
            .columns
            .get(time_col)
            .map(|metadata| metadata.unit)
            .ok_or_else(|| TGADomainError::ColumnNotFound(time_col.to_string()))?;
        if !matches!(time_unit, Unit::Second | Unit::Minute | Unit::Hour) {
            return Err(TGADomainError::InvalidUnitForBinding {
                field: "time",
                unit: time_unit,
            }
            .with_context("lsq_spline_resample", None, Some(time_col)));
        }

        let mut df = self.frame.clone().collect()?;
        let n = df.height();
        if n_points > n {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LSQ spline resampling".into(),
                details: format!(
                    "cannot preserve row alignment when n_points ({}) exceeds frame height ({})",
                    n_points, n
                ),
            }
            .with_context("lsq_spline_resample", None, Some(time_col)));
        }
        if columns.is_empty() || columns.contains(&time_col) {
            return Err(TGADomainError::InvalidOperation(
                "LSQ spline resampling requires at least one non-time data column".into(),
            ));
        }
        let mut selected_schema_natures = Vec::new();
        for &column in columns {
            let nature = self
                .schema
                .columns
                .get(column)
                .map(|metadata| metadata.nature)
                .unwrap_or(ColumnNature::Unknown);
            if nature == ColumnNature::Time {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Time column '{column}' is the resampling grid, not a signal column"
                )));
            }
            if TGASchema::has_binding_for_nature(nature) {
                if selected_schema_natures.contains(&nature) {
                    return Err(TGADomainError::InvalidOperation(format!(
                        "Select at most one LSQ input column for schema role {nature:?}"
                    )));
                }
                selected_schema_natures.push(nature);
            }
        }
        let out_names = resolved_output_names("lsq_spline_", columns, out_columns)?;
        let t_old = extract_optional_f64_column(&df, time_col)?;
        let y_old = columns
            .iter()
            .map(|column| extract_optional_f64_column(&df, column).map(|values| (*column, values)))
            .collect::<Result<Vec<_>, _>>()?;
        let mut aligned_columns = Vec::with_capacity(y_old.len() + 1);
        aligned_columns.push((time_col, t_old.as_slice()));
        aligned_columns.extend(
            y_old
                .iter()
                .map(|(column, values)| (*column, values.as_slice())),
        );
        let runs = common_finite_runs(&aligned_columns)?;
        let usable_runs = runs
            .iter()
            .filter(|run| run.len() > degree && n_internal_knots <= run.len() - degree - 1)
            .count();
        if usable_runs == 0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "LSQ spline resampling".into(),
                details: format!(
                    "no contiguous segment can support degree {degree} and {n_internal_knots} internal knots"
                ),
            }
            .with_context("lsq_spline_resample", None, Some(time_col)));
        }
        let mut previous_end = None;
        for run in &runs {
            let values = run
                .clone()
                .filter_map(|index| t_old[index])
                .collect::<Vec<_>>();
            if values.windows(2).any(|pair| pair[1] <= pair[0])
                || previous_end.is_some_and(|end| values[0] <= end)
            {
                return Err(TGADomainError::InvalidColumnValues {
                    column: time_col.into(),
                    details: "time must increase within and between valid segments".into(),
                    indices: run.clone().collect(),
                });
            }
            previous_end = values.last().copied();
        }
        let valid_start = runs
            .iter()
            .find(|run| run.len() > degree && n_internal_knots <= run.len() - degree - 1)
            .and_then(|run| t_old[run.start])
            .ok_or_else(|| TGADomainError::InvalidOperation("No usable LSQ segment".into()))?;
        let valid_end = runs
            .iter()
            .rev()
            .find(|run| run.len() > degree && n_internal_knots <= run.len() - degree - 1)
            .and_then(|run| t_old[run.end - 1])
            .ok_or_else(|| TGADomainError::InvalidOperation("No usable LSQ segment".into()))?;
        if valid_end <= valid_start {
            return Err(TGADomainError::InvalidOperation(
                "LSQ spline resampling requires a non-empty time range".into(),
            ));
        }
        let t_new = uniform_grid_from(&[valid_start, valid_end], n_points, SplineKind::Linear)
            .map_err(|error| {
                contextual_backend_error(
                    "lsq_spline_resample",
                    time_col,
                    format!("grid generation failed (points={n_points}, kind=Linear): {error}"),
                )
            })?;
        validate_backend_output("lsq_spline_resample", time_col, &t_new, n_points)?;
        if t_new.windows(2).any(|pair| pair[1] <= pair[0]) {
            warn!(
                "LSQ spline generated a non-monotonic grid for '{}' -> '{}'",
                time_col, new_time_col
            );
            return Err(contextual_backend_error(
                "lsq_spline_resample",
                time_col,
                "generated a non-monotonic time grid",
            ));
        }
        let mut all_inputs = columns.to_vec();
        all_inputs.push(time_col);
        let mut all_outputs = out_names.clone();
        all_outputs.push(new_time_col.to_string());
        validate_output_mapping(&self, &all_inputs, &all_outputs)?;
        let solver_label = match solver {
            SolverKind::DenseQR => "DenseQR".to_string(),
            SolverKind::Banded => "Banded".to_string(),
        };
        info!(
            "Starting LSQ spline resampling '{}' -> '{}' for columns {:?} | input_rows={} target_points={} degree={} internal_knots={} solver={} | usable_segments={} generated monotonic grid points={} spanning [{:.6}, {:.6}]",
            time_col,
            new_time_col,
            columns,
            n,
            n_points,
            degree,
            n_internal_knots,
            solver_label,
            usable_runs,
            t_new.len(),
            t_new.first().copied().unwrap_or(f64::NAN),
            t_new.last().copied().unwrap_or(f64::NAN)
        );
        let mut computed = Vec::with_capacity(columns.len());
        for ((col, values), out_name) in y_old.iter().zip(out_names.iter()) {
            let source_nature = self
                .schema
                .columns
                .get(*col)
                .map(|metadata| metadata.nature)
                .unwrap_or(ColumnNature::Unknown);
            let mut y_new = vec![None; n_points];
            for run in &runs {
                let run_len = run.len();
                if run_len <= degree || n_internal_knots > run_len - degree - 1 {
                    continue;
                }
                let x_segment = (run.start..run.end)
                    .filter_map(|index| t_old[index])
                    .collect::<Vec<_>>();
                let y_segment = (run.start..run.end)
                    .filter_map(|index| values[index])
                    .collect::<Vec<_>>();
                let x_segment_array = Array1::from_vec(x_segment.clone());
                let y_segment_array = Array1::from_vec(y_segment);
                let internal_knots = if n_internal_knots == 0 {
                    Array1::<f64>::zeros(0)
                } else {
                    Array1::linspace(
                        x_segment[0],
                        x_segment[x_segment.len() - 1],
                        n_internal_knots + 2,
                    )
                    .slice(s![1..n_internal_knots + 1])
                    .to_owned()
                };
                let spline = make_lsq_univariate_spline(
                    &x_segment_array,
                    &y_segment_array,
                    &internal_knots,
                    degree,
                    solver,
                )
                .map_err(|error| {
                    contextual_backend_error(
                        "lsq_spline_resample",
                        col,
                        format!(
                            "spline fit failed on rows {run:?} (degree={degree}, internal_knots={n_internal_knots}, solver={solver_label}): {error:?}"
                        ),
                    )
                })?;
                let begin = t_new.partition_point(|value| *value < x_segment[0]);
                let end = t_new.partition_point(|value| *value <= x_segment[x_segment.len() - 1]);
                if begin < end {
                    let grid_segment = Array1::from_vec(t_new[begin..end].to_vec());
                    let fitted = spline.evaluate_batch_array(&grid_segment).to_vec();
                    validate_backend_output("lsq_spline_resample", col, &fitted, end - begin)?;
                    for (offset, value) in fitted.into_iter().enumerate() {
                        y_new[begin + offset] = Some(value);
                    }
                }
            }
            computed.push((*col, out_name.clone(), source_nature, y_new));
        }

        for (_, out_name, _, values) in &computed {
            let mut values = values.clone();
            values.resize(n, None);
            df = df
                .with_column(Column::new(out_name.clone().into(), values))?
                .clone();
        }
        let mut time_values = (0..n_points)
            .map(|index| {
                computed
                    .iter()
                    .any(|(_, _, _, values)| values[index].is_some())
                    .then_some(t_new[index])
            })
            .collect::<Vec<_>>();
        let time_coverage = filter_coverage(&t_old, &time_values, 0);
        time_values.resize(n, None);
        df = df
            .with_column(Column::new(new_time_col.into(), time_values))?
            .clone();

        self.push_undo_snapshot();
        for (col, out_name, source_nature, output_values) in computed {
            self.schema
                .update_schema_for_numeric_transform(col, &out_name);
            self.schema.bind_active_nature(source_nature, &out_name);
            let source_values = y_old
                .iter()
                .find(|(source, _)| *source == col)
                .map(|(_, values)| values.as_slice())
                .unwrap_or(&[]);
            self.record_column_transform_with_coverage(
                col,
                &out_name,
                ColumnTransformKind::LsqSplineResample {
                    time_col: time_col.to_string(),
                    new_time_col: new_time_col.to_string(),
                    n_points,
                    degree,
                    n_internal_knots,
                    solver: solver_label.clone(),
                },
                true,
                None,
                Some(filter_coverage(source_values, &output_values, 0)),
            );
        }

        warn!(
            "LSQ spline resampling does not compute a direct filter-quality report because the output grid differs from the input and the frame is padded to preserve alignment"
        );
        self.schema
            .update_schema_for_numeric_transform(time_col, new_time_col);
        self.schema.time = Some(new_time_col.to_string());
        if let Some(metadata) = self.schema.columns.get_mut(new_time_col) {
            metadata.nature = ColumnNature::Time;
        }
        self.record_column_transform_with_coverage(
            time_col,
            new_time_col,
            ColumnTransformKind::LsqSplineResample {
                time_col: time_col.to_string(),
                new_time_col: new_time_col.to_string(),
                n_points,
                degree,
                n_internal_knots,
                solver: solver_label.clone(),
            },
            true,
            None,
            Some(time_coverage),
        );
        self.frame = df.lazy();
        self.log_operation(
            "lsq_spline_resample",
            AffectedColumns::All,
            None,
            format!(
                "LSQ spline resampling of {:?} and time '{}' -> '{}' (points={}, degree={}, internal_knots={}, solver={})",
                columns, time_col, new_time_col, n_points, degree, n_internal_knots, solver_label
            ),
            true,
        );
        info!(
            "LSQ spline resampling completed in {:?} ms",
            start.elapsed().as_millis()
        );
        Ok(self)
    }
}
