//! I/O слой для `TGASeries`.
//!
//! Этот модуль держит сериализацию и десериализацию серии экспериментов
//! в CSV-формате, включая метаданные, привязки колонок и восстановление
//! `TGASeries` из сохранённого файла.

use super::*;
use crate::Kinetics::experimental_kinetics::analysis_results::AnalysisResultCatalog;
use crate::Kinetics::experimental_kinetics::column_provenance::ColumnProvenance;
use crate::Kinetics::experimental_kinetics::experiment_series_main::CalibrationSnapshot;
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
    ColumnMeta, ColumnNature, ColumnOrigin, History, OperationRecord, TGADataset, TGASchema, Unit,
};
use polars::prelude::{CsvReader, SerReader, col};
use std::collections::HashSet;
use std::io::Cursor;

#[derive(Clone, Debug, Default)]
struct SeriesExperimentRecord {
    id: String,
    identity: Option<String>,
    heating_rate: Option<f64>,
    isothermal_temperature: Option<f64>,
    thermal_mode: Option<ExperimentThermalMode>,
    comment: Option<String>,
    len: usize,
    columns: Vec<SeriesColumnRecord>,
    binds: HashMap<String, Option<String>>,
    provenance: HashMap<String, ColumnProvenance>,
    history: Vec<OperationRecord>,
}

#[derive(Clone, Debug)]
struct SeriesColumnRecord {
    column_name: String,
    header_name: String,
    unit: Unit,
    origin: ColumnOrigin,
    nature: Option<ColumnNature>,
}

pub(super) fn to_csv_series_impl(
    series: &TGASeries,
    path: &Path,
    calibration: Option<CalibrationSnapshot>,
) -> Result<(), TGADomainError> {
    to_csv_series_selected_impl(series, path, None, None, calibration)
}

pub(super) fn to_csv_series_selected_impl(
    series: &TGASeries,
    path: &Path,
    experiment_ids: Option<&[String]>,
    columns_by_experiment: Option<&HashMap<String, Vec<String>>>,
    calibration: Option<CalibrationSnapshot>,
) -> Result<(), TGADomainError> {
    if experiment_ids.is_none() && columns_by_experiment.is_none() {
        series
            .analysis_results
            .validate_parent_links()
            .map_err(TGADomainError::InvalidOperation)?;
    }
    let selected_experiments = if let Some(ids) = experiment_ids {
        if ids.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "Select at least one experiment to export".to_string(),
            ));
        }
        let mut seen_ids = HashSet::with_capacity(ids.len());
        ids.iter()
            .map(|id| {
                if !seen_ids.insert(id) {
                    return Err(TGADomainError::InvalidOperation(format!(
                        "Experiment '{}' was selected more than once",
                        id
                    )));
                }
                series
                    .experiments
                    .iter()
                    .find(|experiment| experiment.meta.id == *id)
                    .ok_or_else(|| TGADomainError::ExperimentNotFound(id.clone()))
            })
            .collect::<Result<Vec<_>, _>>()?
    } else {
        series.experiments.iter().collect()
    };

    let mut collected: Vec<DataFrame> = Vec::with_capacity(selected_experiments.len());
    let mut max_height = 0usize;
    let mut selected_column_count = 0usize;
    for exp in &selected_experiments {
        let df = exp.dataset.frame.clone().collect()?;
        if let Some(columns_by_experiment) = columns_by_experiment {
            let selected_names = columns_by_experiment.get(&exp.meta.id).ok_or_else(|| {
                TGADomainError::InvalidOperation(format!(
                    "No column selection was provided for experiment '{}'",
                    exp.meta.id
                ))
            })?;
            if selected_names.is_empty() {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Select at least one column for experiment '{}'",
                    exp.meta.id
                )));
            }
            let mut seen_names = HashSet::with_capacity(selected_names.len());
            for name in selected_names {
                if !seen_names.insert(name) {
                    return Err(TGADomainError::InvalidOperation(format!(
                        "Column '{}' was selected more than once for experiment '{}'",
                        name, exp.meta.id
                    )));
                }
                if !df
                    .get_column_names()
                    .iter()
                    .any(|column| column.as_str() == name)
                {
                    return Err(TGADomainError::ColumnNotFound(name.clone()));
                }
            }
            selected_column_count += selected_names.len();
        } else {
            selected_column_count += df.width();
        }
        max_height = max_height.max(df.height());
        collected.push(df);
    }
    if columns_by_experiment.is_some() && selected_column_count == 0 {
        return Err(TGADomainError::InvalidOperation(
            "Select at least one column to export".to_string(),
        ));
    }

    let mut meta_lines: Vec<String> = vec![match calibration {
        Some(calibration) => format!("#META\tCALIBRATION\t{}\t{}", calibration.k, calibration.b),
        None => "#META\tCALIBRATION\tNONE".to_string(),
    }];
    // Selection exports are data interchange files, not complete session documents.
    if experiment_ids.is_none() && columns_by_experiment.is_none() {
        let analysis_json = serde_json::to_string(&series.analysis_results).map_err(|error| {
            TGADomainError::InvalidOperation(format!(
                "Failed to serialize analysis results: {error}"
            ))
        })?;
        meta_lines.push(format!("#META\tANALYSIS\t{analysis_json}"));
    }
    let mut export_columns: Vec<Column> = Vec::new();
    let mut header_counts: HashMap<String, usize> = HashMap::new();

    for (idx, exp) in selected_experiments.iter().enumerate() {
        let df = &collected[idx];
        let exp_id = exp.meta.id.clone();
        let selected_names = columns_by_experiment.and_then(|columns| columns.get(&exp_id));
        let exp_id_token = escape_meta_field(&exp_id);

        meta_lines.push(format!(
            "#META\tEXP\t{}\t{}\t{}\t{}\t{}\t{}",
            exp_id_token,
            escape_meta_field(&exp.meta.identity),
            encode_opt_f64(exp.meta.heating_rate),
            encode_opt_f64(exp.meta.isothermal_temperature),
            thermal_mode_tag(exp.meta.resolved_thermal_mode()),
            encode_opt_string(exp.meta.comment.as_deref()),
        ));
        meta_lines.push(format!("#META\tLEN\t{}\t{}", exp_id_token, df.height()));
        let history_json =
            serde_json::to_string(&exp.dataset.history_of_operations.vector_of_operations)
                .map_err(|error| {
                    TGADomainError::InvalidOperation(format!(
                        "Failed to serialize operation history for '{}': {}",
                        exp_id, error
                    ))
                })?;
        meta_lines.push(format!(
            "#META\tHISTORY\t{}\t{}",
            exp_id_token, history_json
        ));

        for (bind_key, bind_value) in [
            ("time", exp.dataset.schema.time.as_ref()),
            ("temperature", exp.dataset.schema.temperature.as_ref()),
            ("mass", exp.dataset.schema.mass.as_ref()),
            ("alpha", exp.dataset.schema.alpha.as_ref()),
            ("dm_dt", exp.dataset.schema.dm_dt.as_ref()),
            ("eta", exp.dataset.schema.eta.as_ref()),
            ("deta_dt", exp.dataset.schema.deta_dt.as_ref()),
            ("dalpha_dt", exp.dataset.schema.dalpha_dt.as_ref()),
            ("dT_dt", exp.dataset.schema.dT_dt.as_ref()),
            ("E", exp.dataset.schema.E.as_ref()),
            ("R2", exp.dataset.schema.R2.as_ref()),
        ] {
            let bind_value = bind_value
                .filter(|name| selected_names.is_none_or(|selected| selected.contains(name)));
            meta_lines.push(format!(
                "#META\tBIND\t{}\t{}\t{}",
                exp_id_token,
                bind_key,
                encode_opt_string(bind_value.map(String::as_str)),
            ));
        }

        for col in df.columns() {
            let col_name = col.name().to_string();
            if selected_names.is_some_and(|names| !names.contains(&col_name)) {
                continue;
            }
            let header_name =
                build_unique_series_header(&mut header_counts, &exp_id, &col_name, idx);
            let meta = exp.dataset.schema.columns.get(&col_name);
            let unit = meta.map(|m| m.unit).unwrap_or(Unit::Unknown);
            let origin = meta.map(|m| m.origin).unwrap_or(ColumnOrigin::Imported);

            meta_lines.push(format!(
                "#META\tCOL\t{}\t{}\t{}\t{}\t{}\t{}",
                exp_id_token,
                escape_meta_field(&col_name),
                escape_meta_field(&header_name),
                unit_tag(unit),
                origin_tag(origin),
                nature_tag(meta.map(|m| m.nature).unwrap_or(ColumnNature::Unknown)),
            ));
            if let Some(provenance) = meta.map(|m| &m.provenance) {
                let provenance_json = serde_json::to_string(provenance).map_err(|err| {
                    TGADomainError::InvalidOperation(format!(
                        "Failed to serialize provenance for '{}_{}': {}",
                        exp_id, col_name, err
                    ))
                })?;
                meta_lines.push(format!(
                    "#META\tPROV\t{}\t{}\t{}",
                    exp_id_token,
                    escape_meta_field(&col_name),
                    provenance_json
                ));
            }

            let casted = col.cast(&DataType::Float64)?;
            let values = casted.f64()?;
            let mut padded: Vec<Option<f64>> = Vec::with_capacity(max_height);
            for row in 0..max_height {
                if row < values.len() {
                    padded.push(values.get(row));
                } else {
                    padded.push(None);
                }
            }
            export_columns.push(Series::new(header_name.clone().into(), padded).into());
        }
    }

    let mut file = std::fs::File::create(path).map_err(|e| {
        TGADomainError::InvalidOperation(format!(
            "Failed to create series CSV '{}': {}",
            path.display(),
            e
        ))
    })?;
    writeln!(file, "# KiThe TGA Series").map_err(|e| {
        TGADomainError::InvalidOperation(format!(
            "Failed to write series CSV '{}': {}",
            path.display(),
            e
        ))
    })?;
    writeln!(file, "# format_version=7").map_err(|e| {
        TGADomainError::InvalidOperation(format!(
            "Failed to write series CSV '{}': {}",
            path.display(),
            e
        ))
    })?;
    for line in &meta_lines {
        writeln!(file, "{line}").map_err(|e| {
            TGADomainError::InvalidOperation(format!(
                "Failed to write series CSV '{}': {}",
                path.display(),
                e
            ))
        })?;
    }

    if !export_columns.is_empty() {
        let mut df = DataFrame::new(max_height, export_columns)?;
        CsvWriter::new(&mut file)
            .include_header(true)
            .finish(&mut df)?;
    }

    Ok(())
}

pub(super) fn to_plain_txt_selected_impl(
    dataset: &TGADataset,
    path: &Path,
    columns: &[String],
) -> Result<(), TGADomainError> {
    if columns.is_empty() {
        return Err(TGADomainError::InvalidOperation(
            "Select at least one column to export".to_string(),
        ));
    }

    let schema = dataset.frame.clone().collect_schema()?;
    let mut seen = HashSet::with_capacity(columns.len());
    for name in columns {
        if !seen.insert(name) {
            return Err(TGADomainError::InvalidOperation(format!(
                "Column '{}' was selected more than once",
                name
            )));
        }
        if !schema
            .iter_names()
            .any(|existing| existing.as_str() == name)
        {
            return Err(TGADomainError::ColumnNotFound(name.clone()));
        }
    }

    let expressions = columns.iter().map(|name| col(name)).collect::<Vec<_>>();
    let mut frame = dataset.frame.clone().select(expressions).collect()?;
    let mut file = std::fs::File::create(path).map_err(|error| {
        TGADomainError::InvalidOperation(format!(
            "Failed to create text export '{}': {}",
            path.display(),
            error
        ))
    })?;
    CsvWriter::new(&mut file)
        .include_header(true)
        .with_separator(b'\t')
        .finish(&mut frame)?;
    Ok(())
}

pub(super) fn from_csv_series_impl(path: &Path) -> Result<TGASeries, TGADomainError> {
    let text = std::fs::read_to_string(path).map_err(|e| {
        TGADomainError::InvalidOperation(format!(
            "Failed to read series CSV '{}': {}",
            path.display(),
            e
        ))
    })?;

    let mut records: HashMap<String, SeriesExperimentRecord> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut csv_data = String::new();
    let mut format_version = None;
    let mut calibration_snapshot = None;
    let mut calibration_metadata_seen = false;
    let mut analysis_results = AnalysisResultCatalog::default();
    let mut analysis_metadata_seen = false;

    for line in text.lines() {
        if let Some(version) = line.strip_prefix("# format_version=") {
            if format_version.is_some() {
                return Err(TGADomainError::InvalidOperation(
                    "Series CSV declares its format version more than once".to_string(),
                ));
            }
            let parsed = version.parse::<u32>().map_err(|error| {
                TGADomainError::InvalidOperation(format!(
                    "Invalid series CSV format version '{}': {}",
                    version, error
                ))
            })?;
            if !(1..=7).contains(&parsed) {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Unsupported series CSV format version '{}'",
                    parsed
                )));
            }
            format_version = Some(parsed);
            continue;
        }
        if let Some(meta_payload) = line.strip_prefix("#META\t") {
            parse_series_meta_line(
                meta_payload,
                &mut records,
                &mut order,
                &mut calibration_snapshot,
                &mut calibration_metadata_seen,
                &mut analysis_results,
                &mut analysis_metadata_seen,
            )?;
            continue;
        }
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        csv_data.push_str(line);
        csv_data.push('\n');
    }

    let data_df = if csv_data.is_empty() {
        None
    } else {
        Some(CsvReader::new(Cursor::new(csv_data.into_bytes())).finish()?)
    };

    let mut series = TGASeries::new();
    series.set_calibration_snapshot(calibration_snapshot);
    series.analysis_results = analysis_results;
    series
        .analysis_results
        .validate_parent_links()
        .map_err(TGADomainError::InvalidOperation)?;
    for id in order {
        let rec = records.get(&id).cloned().ok_or_else(|| {
            TGADomainError::InvalidOperation(format!(
                "Series metadata is inconsistent for experiment id '{}'",
                id
            ))
        })?;

        let mut exp_columns: Vec<Column> = Vec::new();
        if let Some(df) = data_df.as_ref() {
            for c in &rec.columns {
                let column = df.column(&c.header_name).map_err(|_| {
                    TGADomainError::InvalidOperation(format!(
                        "Series CSV is missing expected header '{}'",
                        c.header_name
                    ))
                })?;
                let mut owned = column.clone();
                owned.rename(c.column_name.clone().into());
                exp_columns.push(owned);
            }
        }

        let mut exp_df = if exp_columns.is_empty() {
            DataFrame::default()
        } else {
            let height = exp_columns.iter().map(|c| c.len()).max().unwrap_or(0);
            DataFrame::new(height, exp_columns)?
        };
        if rec.len < exp_df.height() {
            exp_df = exp_df.slice(0, rec.len);
        }
        if rec.len > exp_df.height() {
            return Err(TGADomainError::InvalidOperation(format!(
                "Series CSV for experiment '{}' has less data rows than declared length {}",
                id, rec.len
            )));
        }

        let mut schema_columns: HashMap<String, ColumnMeta> = HashMap::new();
        for c in &rec.columns {
            schema_columns.insert(
                c.column_name.clone(),
                ColumnMeta::new(
                    c.column_name.clone(),
                    c.unit,
                    c.origin,
                    c.nature.unwrap_or(ColumnNature::Unknown),
                    rec.provenance
                        .get(&c.column_name)
                        .cloned()
                        .unwrap_or_else(|| {
                            ColumnProvenance::manual(
                                c.column_name.clone(),
                                "from_csv_series",
                                Some("restored from legacy series csv".to_string()),
                            )
                        }),
                ),
            );
        }

        let mut dataset = TGADataset {
            frame: exp_df.lazy(),
            schema: TGASchema {
                columns: schema_columns,
                time: rec.binds.get("time").cloned().flatten(),
                temperature: rec.binds.get("temperature").cloned().flatten(),
                mass: rec.binds.get("mass").cloned().flatten(),
                alpha: rec.binds.get("alpha").cloned().flatten(),
                dm_dt: rec.binds.get("dm_dt").cloned().flatten(),
                eta: rec.binds.get("eta").cloned().flatten(),
                deta_dt: rec.binds.get("deta_dt").cloned().flatten(),
                dalpha_dt: rec.binds.get("dalpha_dt").cloned().flatten(),
                dT_dt: rec.binds.get("dT_dt").cloned().flatten(),
                E: rec.binds.get("E").cloned().flatten(),
                R2: rec.binds.get("R2").cloned().flatten(),
            },
            oneframeplot: None,
            history_of_operations: History {
                vector_of_operations: rec.history.clone(),
                columns_has_changed: Vec::new(),
            },
            undo_stack: Default::default(),
            undo_snapshot_latch: false,
        };
        dataset
            .schema
            .refresh_active_column_natures()
            .map_err(TGADomainError::PolarsError)?;
        dataset.initialize_column_provenance();
        dataset.log_operation(
            "from_csv_series",
            crate::Kinetics::experimental_kinetics::one_experiment_dataset::AffectedColumns::All,
            None,
            format!(
                "Restored experiment '{}' from series CSV '{}'",
                rec.id,
                path.display()
            ),
            false,
        );
        for operation in &mut dataset.history_of_operations.vector_of_operations {
            operation.expr = None;
            operation.reversible = false;
        }
        let experiment = TGAExperiment {
            dataset,
            meta: ExperimentMeta {
                identity: rec
                    .identity
                    .unwrap_or_else(|| uuid::Uuid::new_v4().to_string()),
                id: rec.id,
                heating_rate: rec.heating_rate,
                isothermal_temperature: rec.isothermal_temperature,
                thermal_mode: rec
                    .thermal_mode
                    .unwrap_or(ExperimentThermalMode::Unspecified),
                comment: rec.comment,
            },
        };
        series.push(experiment)?;
    }

    Ok(series)
}

fn parse_series_meta_line(
    payload: &str,
    records: &mut HashMap<String, SeriesExperimentRecord>,
    order: &mut Vec<String>,
    calibration_snapshot: &mut Option<CalibrationSnapshot>,
    calibration_metadata_seen: &mut bool,
    analysis_results: &mut AnalysisResultCatalog,
    analysis_metadata_seen: &mut bool,
) -> Result<(), TGADomainError> {
    let parts: Vec<&str> = payload.split('\t').collect();
    if parts.is_empty() {
        return Ok(());
    }

    match parts[0] {
        "ANALYSIS" => {
            if *analysis_metadata_seen || parts.len() != 2 {
                return Err(TGADomainError::InvalidOperation(
                    "Invalid or duplicate ANALYSIS metadata".to_string(),
                ));
            }
            *analysis_metadata_seen = true;
            *analysis_results = serde_json::from_str(parts[1]).map_err(|error| {
                TGADomainError::InvalidOperation(format!(
                    "Invalid analysis result metadata: {error}"
                ))
            })?;
        }
        "CALIBRATION" => {
            if *calibration_metadata_seen {
                return Err(TGADomainError::InvalidOperation(
                    "Series CSV contains duplicate calibration metadata".to_string(),
                ));
            }
            *calibration_metadata_seen = true;
            match parts.as_slice() {
                ["CALIBRATION", "NONE"] => *calibration_snapshot = None,
                ["CALIBRATION", k, b] => {
                    let k = k.parse::<f64>().map_err(|error| {
                        TGADomainError::InvalidOperation(format!(
                            "Invalid calibration slope '{}': {}",
                            k, error
                        ))
                    })?;
                    let b = b.parse::<f64>().map_err(|error| {
                        TGADomainError::InvalidOperation(format!(
                            "Invalid calibration intercept '{}': {}",
                            b, error
                        ))
                    })?;
                    *calibration_snapshot = Some(CalibrationSnapshot::new(k, b));
                }
                _ => {
                    return Err(TGADomainError::InvalidOperation(format!(
                        "Invalid CALIBRATION metadata line: '{}'",
                        payload
                    )));
                }
            }
        }
        "EXP" => {
            if parts.len() != 5 && parts.len() != 6 && parts.len() != 7 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Invalid EXP metadata line: '{}'",
                    payload
                )));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id: id.clone(),
                    ..Default::default()
                });
            rec.id = id;
            let metadata_offset = if parts.len() == 7 {
                rec.identity = Some(unescape_meta_field(parts[2])?);
                1
            } else {
                0
            };
            rec.heating_rate = decode_opt_f64(parts[2 + metadata_offset])?;
            rec.isothermal_temperature = decode_opt_f64(parts[3 + metadata_offset])?;
            if parts.len() - metadata_offset == 6 {
                rec.thermal_mode = Some(parse_thermal_mode(parts[4 + metadata_offset])?);
                rec.comment = decode_opt_string(parts[5 + metadata_offset])?;
            } else {
                rec.comment = decode_opt_string(parts[4])?;
            }
        }
        "LEN" => {
            if parts.len() != 3 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Invalid LEN metadata line: '{}'",
                    payload
                )));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id,
                    ..Default::default()
                });
            rec.len = parts[2].parse::<usize>().map_err(|e| {
                TGADomainError::InvalidOperation(format!(
                    "Invalid LEN value '{}' in metadata: {}",
                    parts[2], e
                ))
            })?;
        }
        "BIND" => {
            if parts.len() != 4 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Invalid BIND metadata line: '{}'",
                    payload
                )));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id,
                    ..Default::default()
                });
            rec.binds
                .insert(parts[2].to_string(), decode_opt_string(parts[3])?);
        }
        "COL" => {
            if parts.len() != 6 && parts.len() != 7 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Invalid COL metadata line: '{}'",
                    payload
                )));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id,
                    ..Default::default()
                });
            rec.columns.push(SeriesColumnRecord {
                column_name: unescape_meta_field(parts[2])?,
                header_name: unescape_meta_field(parts[3])?,
                unit: parse_unit_tag(parts[4])?,
                origin: parse_origin_tag(parts[5])?,
                nature: parts.get(6).map(|tag| parse_nature_tag(tag)).transpose()?,
            });
        }
        "PROV" => {
            if parts.len() != 4 {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Invalid PROV metadata line: '{}'",
                    payload
                )));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id,
                    ..Default::default()
                });
            let column_name = unescape_meta_field(parts[2])?;
            let provenance = serde_json::from_str(parts[3]).map_err(|err| {
                TGADomainError::InvalidOperation(format!(
                    "Invalid provenance metadata for column '{}': {}",
                    column_name, err
                ))
            })?;
            rec.provenance.insert(column_name, provenance);
        }
        "HISTORY" => {
            if parts.len() != 3 {
                return Err(TGADomainError::InvalidOperation(
                    "Invalid HISTORY metadata line".to_string(),
                ));
            }
            let id = unescape_meta_field(parts[1])?;
            if !records.contains_key(&id) {
                order.push(id.clone());
            }
            let rec = records
                .entry(id.clone())
                .or_insert_with(|| SeriesExperimentRecord {
                    id,
                    ..Default::default()
                });
            rec.history = serde_json::from_str(parts[2]).map_err(|error| {
                TGADomainError::InvalidOperation(format!(
                    "Invalid operation history metadata for '{}': {}",
                    rec.id, error
                ))
            })?;
        }
        _ => {}
    }

    Ok(())
}

fn build_unique_series_header(
    header_counts: &mut HashMap<String, usize>,
    exp_id: &str,
    col_name: &str,
    exp_idx: usize,
) -> String {
    let left = sanitize_for_header(exp_id);
    let right = sanitize_for_header(col_name);
    let mut base = format!("{left}_{right}");
    if left == "unnamed" {
        base = format!("exp{exp_idx}_{right}");
    }

    let count = header_counts.entry(base.clone()).or_insert(0);
    *count += 1;
    if *count == 1 {
        base
    } else {
        format!("{}_{}", base, count)
    }
}

fn sanitize_for_header(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        if ch.is_ascii_alphanumeric() || ch == '_' {
            out.push(ch);
        } else {
            out.push('_');
        }
    }
    let out = out.trim_matches('_').to_string();
    if out.is_empty() {
        "unnamed".to_string()
    } else {
        out
    }
}

fn unit_tag(unit: Unit) -> &'static str {
    match unit {
        Unit::Second => "Second",
        Unit::Minute => "Minute",
        Unit::Hour => "Hour",
        Unit::Kelvin => "Kelvin",
        Unit::Celsius => "Celsius",
        Unit::MilliVolt => "MilliVolt",
        Unit::Milligram => "Milligram",
        Unit::MolePerCubicMeter => "MolePerCubicMeter",
        Unit::MilligramPerSecond => "MilligramPerSecond",
        Unit::MilligramPerMinute => "MilligramPerMinute",
        Unit::MilligramPerHour => "MilligramPerHour",
        Unit::KelvinPerSecond => "KelvinPerSecond",
        Unit::KelvinPerMinute => "KelvinPerMinute",
        Unit::KelvinPerHour => "KelvinPerHour",
        Unit::CelsiusPerSecond => "CelsiusPerSecond",
        Unit::CelsiusPerMinute => "CelsiusPerMinute",
        Unit::CelsiusPerHour => "CelsiusPerHour",
        Unit::PerSecond => "PerSecond",
        Unit::PerMinute => "PerMinute",
        Unit::PerHour => "PerHour",
        Unit::Gram => "Gram",
        Unit::Dimensionless => "Dimensionless",
        Unit::Unknown => "Unknown",
    }
}

fn parse_unit_tag(tag: &str) -> Result<Unit, TGADomainError> {
    match tag {
        "Second" => Ok(Unit::Second),
        "Minute" => Ok(Unit::Minute),
        "Hour" => Ok(Unit::Hour),
        "Kelvin" => Ok(Unit::Kelvin),
        "Celsius" => Ok(Unit::Celsius),
        "MilliVolt" => Ok(Unit::MilliVolt),
        "Milligram" => Ok(Unit::Milligram),
        "MolePerCubicMeter" => Ok(Unit::MolePerCubicMeter),
        "MilligramPerSecond" => Ok(Unit::MilligramPerSecond),
        "MilligramPerMinute" => Ok(Unit::MilligramPerMinute),
        "MilligramPerHour" => Ok(Unit::MilligramPerHour),
        "KelvinPerSecond" => Ok(Unit::KelvinPerSecond),
        "KelvinPerMinute" => Ok(Unit::KelvinPerMinute),
        "KelvinPerHour" => Ok(Unit::KelvinPerHour),
        "CelsiusPerSecond" => Ok(Unit::CelsiusPerSecond),
        "CelsiusPerMinute" => Ok(Unit::CelsiusPerMinute),
        "CelsiusPerHour" => Ok(Unit::CelsiusPerHour),
        "PerSecond" => Ok(Unit::PerSecond),
        "PerMinute" => Ok(Unit::PerMinute),
        "PerHour" => Ok(Unit::PerHour),
        "Gram" => Ok(Unit::Gram),
        "Dimensionless" => Ok(Unit::Dimensionless),
        "Unknown" => Ok(Unit::Unknown),
        "-" => Ok(Unit::Dimensionless),
        _ => Err(TGADomainError::InvalidOperation(format!(
            "Unknown unit tag '{}'",
            tag
        ))),
    }
}

fn origin_tag(origin: ColumnOrigin) -> &'static str {
    match origin {
        ColumnOrigin::Raw => "Raw",
        ColumnOrigin::PolarsDerived => "PolarsDerived",
        ColumnOrigin::NumericDerived => "NumericDerived",
        ColumnOrigin::Imported => "Imported",
        ColumnOrigin::Simulated => "Simulated",
    }
}

fn parse_origin_tag(tag: &str) -> Result<ColumnOrigin, TGADomainError> {
    match tag {
        "Raw" => Ok(ColumnOrigin::Raw),
        "PolarsDerived" => Ok(ColumnOrigin::PolarsDerived),
        "NumericDerived" => Ok(ColumnOrigin::NumericDerived),
        "Imported" => Ok(ColumnOrigin::Imported),
        "Simulated" => Ok(ColumnOrigin::Simulated),
        _ => Err(TGADomainError::InvalidOperation(format!(
            "Unknown column origin tag '{}'",
            tag
        ))),
    }
}

fn nature_tag(nature: ColumnNature) -> &'static str {
    match nature {
        ColumnNature::Time => "Time",
        ColumnNature::Temperature => "Temperature",
        ColumnNature::Mass => "Mass",
        ColumnNature::Concentration => "Concentration",
        ColumnNature::Conversion => "Conversion",
        ColumnNature::DimensionlessMass => "DimensionlessMass",
        ColumnNature::MassRate => "MassRate",
        ColumnNature::ConversionRate => "ConversionRate",
        ColumnNature::TemperatureRate => "TemperatureRate",
        ColumnNature::DimensionlessMassRate => "DimensionlessMassRate",
        ColumnNature::Unknown => "Unknown",
        ColumnNature::ActivationEnergy => "ActivationEnergy",
        ColumnNature::PredexFactor => "PredexFactor",
        ColumnNature::R2 => "R2",
        ColumnNature::FittedCurve => "FittedCurve",
    }
}

fn parse_nature_tag(tag: &str) -> Result<ColumnNature, TGADomainError> {
    match tag {
        "Time" => Ok(ColumnNature::Time),
        "Temperature" => Ok(ColumnNature::Temperature),
        "Mass" => Ok(ColumnNature::Mass),
        "Concentration" => Ok(ColumnNature::Concentration),
        "Conversion" => Ok(ColumnNature::Conversion),
        "DimensionlessMass" => Ok(ColumnNature::DimensionlessMass),
        "MassRate" => Ok(ColumnNature::MassRate),
        "ConversionRate" => Ok(ColumnNature::ConversionRate),
        "TemperatureRate" => Ok(ColumnNature::TemperatureRate),
        "DimensionlessMassRate" => Ok(ColumnNature::DimensionlessMassRate),
        "Unknown" => Ok(ColumnNature::Unknown),
        "ActivationEnergy" => Ok(ColumnNature::ActivationEnergy),
        "PredexFactor" => Ok(ColumnNature::PredexFactor),
        "R2" => Ok(ColumnNature::R2),
        "FittedCurve" => Ok(ColumnNature::FittedCurve),
        _ => Err(TGADomainError::InvalidOperation(format!(
            "Unknown column nature tag '{}'",
            tag
        ))),
    }
}

fn encode_opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("1:{x}"),
        None => "0".to_string(),
    }
}

fn decode_opt_f64(token: &str) -> Result<Option<f64>, TGADomainError> {
    if token == "0" {
        return Ok(None);
    }
    let raw = token.strip_prefix("1:").ok_or_else(|| {
        TGADomainError::InvalidOperation(format!("Invalid optional-f64 token '{}'", token))
    })?;
    raw.parse::<f64>().map(Some).map_err(|e| {
        TGADomainError::InvalidOperation(format!("Invalid optional-f64 value '{}': {}", raw, e))
    })
}

fn thermal_mode_tag(mode: ExperimentThermalMode) -> &'static str {
    match mode {
        ExperimentThermalMode::Unspecified => "unspecified",
        ExperimentThermalMode::Isothermal => "isothermal",
        ExperimentThermalMode::NonIsothermal => "non_isothermal",
    }
}

fn parse_thermal_mode(token: &str) -> Result<ExperimentThermalMode, TGADomainError> {
    match token {
        "unspecified" => Ok(ExperimentThermalMode::Unspecified),
        "isothermal" => Ok(ExperimentThermalMode::Isothermal),
        "non_isothermal" => Ok(ExperimentThermalMode::NonIsothermal),
        _ => Err(TGADomainError::InvalidOperation(format!(
            "Unknown experiment thermal mode '{token}'"
        ))),
    }
}

fn encode_opt_string(v: Option<&str>) -> String {
    match v {
        Some(x) => format!("1:{}", escape_meta_field(x)),
        None => "0".to_string(),
    }
}

fn decode_opt_string(token: &str) -> Result<Option<String>, TGADomainError> {
    if token == "0" {
        return Ok(None);
    }
    let raw = token.strip_prefix("1:").ok_or_else(|| {
        TGADomainError::InvalidOperation(format!("Invalid optional-string token '{}'", token))
    })?;
    Ok(Some(unescape_meta_field(raw)?))
}

fn escape_meta_field(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            _ => out.push(ch),
        }
    }
    out
}

fn unescape_meta_field(raw: &str) -> Result<String, TGADomainError> {
    let mut out = String::with_capacity(raw.len());
    let mut chars = raw.chars();
    while let Some(ch) = chars.next() {
        if ch != '\\' {
            out.push(ch);
            continue;
        }

        let next = chars.next().ok_or_else(|| {
            TGADomainError::InvalidOperation(format!("Invalid escaped metadata token '{}'", raw))
        })?;
        match next {
            '\\' => out.push('\\'),
            't' => out.push('\t'),
            'n' => out.push('\n'),
            'r' => out.push('\r'),
            _ => {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Unsupported escape sequence '\\{}' in metadata token '{}'",
                    next, raw
                )));
            }
        }
    }
    Ok(out)
}
