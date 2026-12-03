use crate::Kinetics::experimental_kinetics::exp_engine_api::GoldenPipelineConfig;
use crate::Kinetics::experimental_kinetics::experiment_series_main::{
    ExperimentMeta, TGAExperiment, TGASeries,
};
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
    ColumnNature, TGADataset, TGADomainError, TGASchema, TimeMonotonicityReport, Unit,
};
use crate::Kinetics::experimental_kinetics::row_identity::ROW_ID_COLUMN;

use polars::prelude::*;
use std::collections::HashMap;
//=================================================================================
/// INTERFACE FOR KINETIC METHODS
#[derive(Clone)]
pub struct UnitedDataset {
    pub frame: LazyFrame,
    pub meta: Vec<ExperimentMeta>,
    /// Source units for semantic columns, keyed by experiment id.
    pub units: HashMap<String, KineticColumnUnits>,
}

#[derive(Debug, Clone, Copy)]
pub struct KineticColumnUnits {
    pub time: Unit,
    pub temperature: Unit,
    pub conversion_rate: Unit,
    pub mass: Unit,
    pub mass_rate: Unit,
}

impl Default for KineticColumnUnits {
    fn default() -> Self {
        Self {
            time: Unit::Second,
            temperature: Unit::Kelvin,
            conversion_rate: Unit::PerSecond,
            mass: Unit::Unknown,
            mass_rate: Unit::Unknown,
        }
    }
}

impl KineticColumnUnits {
    pub fn from_dataset(dataset: &TGADataset) -> Self {
        let unit_for = |name: Option<&String>, fallback| {
            name.and_then(|name| dataset.schema.columns.get(name))
                .map(|meta| meta.unit)
                .unwrap_or(fallback)
        };
        let conversion_rate = unit_for(
            dataset
                .schema
                .deta_dt
                .as_ref()
                .or(dataset.schema.dalpha_dt.as_ref()),
            Unit::Unknown,
        );
        Self {
            time: unit_for(dataset.schema.time.as_ref(), Unit::Unknown),
            temperature: unit_for(dataset.schema.temperature.as_ref(), Unit::Unknown),
            conversion_rate,
            mass: unit_for(dataset.schema.mass.as_ref(), Unit::Unknown),
            mass_rate: unit_for(dataset.schema.dm_dt.as_ref(), Unit::Unknown),
        }
    }
}

impl UnitedDataset {
    /// Canonical output column names used by united datasets created from
    /// `ColumnNature`-based selection in series-level APIs.
    pub fn canonical_column_name(nature: ColumnNature) -> &'static str {
        match nature {
            ColumnNature::Time => "time",
            ColumnNature::Temperature => "temperature",
            ColumnNature::Mass => "mass",
            ColumnNature::Concentration => "concentration",
            ColumnNature::Conversion => "conversion",
            ColumnNature::DimensionlessMass => "dimensionless_mass",
            ColumnNature::MassRate => "mass_rate",
            ColumnNature::ConversionRate => "conversion_rate",
            ColumnNature::TemperatureRate => "temperature_rate",
            ColumnNature::DimensionlessMassRate => "dimensionless_mass_rate",
            ColumnNature::Unknown => "unknown",
            ColumnNature::ActivationEnergy => "activation_energy",
            ColumnNature::PredexFactor => "predex_factor",
            ColumnNature::R2 => "r2",
            ColumnNature::FittedCurve => "fitted_curve",
        }
    }

    pub fn empty() -> Self {
        Self {
            frame: DataFrame::default().lazy(),
            meta: Vec::new(),
            units: HashMap::new(),
        }
    }

    pub fn new(frame: LazyFrame, meta: Vec<ExperimentMeta>) -> Self {
        Self {
            frame,
            meta,
            units: HashMap::new(),
        }
    }

    pub fn with_units(mut self, units: HashMap<String, KineticColumnUnits>) -> Self {
        self.units = units;
        self
    }

    pub fn units_for(&self, id: &str) -> KineticColumnUnits {
        self.units.get(id).copied().unwrap_or_default()
    }

    pub fn frame(&self) -> &LazyFrame {
        &self.frame
    }

    pub fn frame_mut(&mut self) -> &mut LazyFrame {
        &mut self.frame
    }

    pub fn set_frame(&mut self, frame: LazyFrame) {
        self.frame = frame;
    }

    pub fn meta(&self) -> &[ExperimentMeta] {
        &self.meta
    }

    pub fn set_meta(&mut self, meta: Vec<ExperimentMeta>) {
        self.meta = meta;
    }

    pub fn push_meta(&mut self, meta: ExperimentMeta) {
        self.meta.push(meta);
    }

    pub fn write_united_dataset_to_csv(&self, path: &str) -> PolarsResult<()> {
        let df = &mut self.frame.clone().collect()?;
        let mut file = std::fs::File::create(path)?;
        CsvWriter::new(&mut file).include_header(true).finish(df)?;
        Ok(())
    }
    pub fn write_united_dataset_to_parquet(&self, path: &str) -> PolarsResult<()> {
        let df = &mut self.frame.clone().collect()?;
        let mut file = std::fs::File::create(path)?;
        ParquetWriter::new(&mut file).finish(df)?;
        Ok(())
    }

    /// Materialize one numeric column from a vertical-stack united dataset
    /// for one experiment (`exp_id`).
    pub fn materialize_vertical_column_by_name(
        &self,
        id: &str,
        column_name: &str,
    ) -> Result<Vec<f64>, TGADomainError> {
        let df = self
            .frame
            .clone()
            .filter(col("exp_id").eq(lit(id)))
            .select([col(column_name)])
            .collect()?;

        if df.height() == 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "No rows for experiment id '{}'",
                id
            )));
        }

        let series = df.column(column_name)?.f64()?;
        if series.null_count() > 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "Column '{column_name}' for experiment '{id}' contains nulls; use a row-aligned materialization API to preserve X/Y correspondence"
            )));
        }
        let out = series.into_no_null_iter().collect::<Vec<f64>>();
        Ok(out)
    }

    /// Materialize one numeric column from a vertical-stack united dataset
    /// by semantic `ColumnNature`.
    pub fn materialize_vertical_column_by_nature(
        &self,
        id: &str,
        nature: ColumnNature,
    ) -> Result<Vec<f64>, TGADomainError> {
        self.materialize_vertical_column_by_name(id, Self::canonical_column_name(nature))
    }

    /// Materialize one numeric field from a struct-based united dataset
    /// for one experiment (`exp_id`), where points are stored in `data: List<Struct>`.
    pub fn materialize_struct_field_by_name(
        &self,
        id: &str,
        field_name: &str,
    ) -> Result<Vec<f64>, TGADomainError> {
        let df = self
            .frame
            .clone()
            .filter(col("exp_id").eq(lit(id)))
            .select([col("data")])
            .collect()?;

        if df.height() == 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "No rows for experiment id '{}'",
                id
            )));
        }

        let list_col = df.column("data")?.list()?;
        let struct_series = list_col.get_as_series(0).ok_or_else(|| {
            TGADomainError::InvalidOperation(
                "Struct dataset contains no list payload for selected experiment".to_string(),
            )
        })?;

        let field = struct_series.struct_()?.field_by_name(field_name)?;
        let series = field.f64()?;
        if series.null_count() > 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "Struct field '{field_name}' for experiment '{id}' contains nulls; use a row-aligned materialization API to preserve X/Y correspondence"
            )));
        }
        let out = series.into_no_null_iter().collect::<Vec<f64>>();
        Ok(out)
    }

    /// Materialize one numeric field from a struct-based united dataset
    /// by semantic `ColumnNature`.
    pub fn materialize_struct_field_by_nature(
        &self,
        id: &str,
        nature: ColumnNature,
    ) -> Result<Vec<f64>, TGADomainError> {
        self.materialize_struct_field_by_name(id, Self::canonical_column_name(nature))
    }
}
pub fn write_lazy_frame_eagerly(lf: LazyFrame, path: &str) -> PolarsResult<()> {
    let df = &mut lf.clone().collect()?;
    let mut file = std::fs::File::create(path)?;
    CsvWriter::new(&mut file).include_header(true).finish(df)?;
    Ok(())
}
//====================================================================================
//=========================================================
pub struct SampledColumns {
    cols: Vec<Vec<f64>>,
    names: Vec<String>,
}
impl SampledColumns {
    pub fn new(cols: Vec<Vec<f64>>, names: Vec<String>) -> Self {
        Self { cols, names }
    }

    pub fn new_empty() -> Self {
        Self {
            cols: Vec::new(),
            names: Vec::new(),
        }
    }

    pub fn push_column(&mut self, col: Vec<f64>, name: String) {
        self.cols.push(col);
        self.names.push(name);
    }

    pub fn column(&self, name: &str) -> Option<Vec<f64>> {
        self.names
            .iter()
            .position(|n| n == name)
            .map(|idx| self.cols[idx].clone())
    }

    pub fn column_names(&self) -> Vec<String> {
        self.names.clone()
    }

    pub fn len(&self) -> usize {
        self.cols.first().map(|c| c.len()).unwrap_or(0)
    }
}

impl TGAExperiment {
    /// Thin wrapper for dataset monotonicity diagnostics on bound time column.
    pub fn monotony_of_time_check(&self) -> Result<Vec<f64>, TGADomainError> {
        self.dataset.monotony_of_time_check()
    }

    /// Structured diagnostics for the active time column.
    pub fn time_monotonicity_report(&self) -> Result<TimeMonotonicityReport, TGADomainError> {
        self.dataset.time_monotonicity_report()
    }
}

impl TGASeries {
    /// Thin wrapper for per-experiment time monotonicity diagnostics.
    pub fn monotony_of_time_check(&self, id: &str) -> Result<Vec<f64>, TGADomainError> {
        self.try_apply_by_id(id, |exp| exp.monotony_of_time_check())
    }

    /// Structured per-experiment time diagnostics.
    pub fn time_monotonicity_report(
        &self,
        id: &str,
    ) -> Result<TimeMonotonicityReport, TGADomainError> {
        self.try_apply_by_id(id, |exp| exp.time_monotonicity_report())
    }

    /// Sort one experiment by the active time column while preserving row alignment.
    pub fn sort_experiment_by_time(&mut self, id: &str) -> Result<&mut Self, TGADomainError> {
        self.try_mutate_by_id_in_place(id, |exp| exp.dataset.sort_by_bound_time_inplace())?;
        Ok(self)
    }

    pub fn unite_datasets(&self) -> Result<UnitedDataset, TGADomainError> {
        if self.is_empty() {
            return Ok(UnitedDataset::empty());
        }

        let mut united_df = DataFrame::default();
        let mut expected_height: Option<usize> = None;
        let mut metas: Vec<ExperimentMeta> = Vec::with_capacity(self.len());
        let mut units = HashMap::with_capacity(self.len());

        for (idx, exp) in self.experiments().iter().enumerate() {
            let df = exp.dataset.frame.clone().collect()?;

            if let Some(height) = expected_height {
                if df.height() != height {
                    return Err(TGADomainError::InvalidOperation(format!(
                        "Cannot unite datasets with different row counts: '{}' has {}, expected {}",
                        exp.meta.id,
                        df.height(),
                        height
                    )));
                }
            } else {
                expected_height = Some(df.height());
            }

            let prefix = if exp.meta.id.is_empty() {
                format!("exp{}", idx)
            } else {
                exp.meta.id.clone()
            };

            let mut renamed_columns = Vec::with_capacity(df.width());
            for old_name in df.get_column_names() {
                let mut column = df.column(old_name.as_str())?.clone();
                let new_name = format!("{}_{}", prefix, old_name.as_str());
                column.rename(new_name.into());
                renamed_columns.push(column);
            }

            if united_df.width() == 0 {
                let height = renamed_columns.iter().map(|c| c.len()).max().unwrap_or(0);
                united_df = DataFrame::new(height, renamed_columns)?;
            } else {
                united_df.hstack_mut(&renamed_columns)?;
            }

            metas.push(exp.meta.clone());
            units.insert(
                exp.meta.id.clone(),
                KineticColumnUnits::from_dataset(&exp.dataset),
            );
        }

        Ok(UnitedDataset::new(united_df.lazy(), metas).with_units(units))
    }

    /// Create a new experiment from an existing one by selecting specific columns.
    ///
    /// # What happens:
    /// 1. Selects specified columns from parent experiment's LazyFrame using Polars `select()`
    /// 2. Filters schema to include only metadata for selected columns
    /// 3. Updates semantic fields (time, temperature, mass, etc.) - keeps only if column is selected
    /// 4. Clones parent metadata (heating_rate, isothermal_temperature, comment) but assigns new ID
    /// 5. Creates fresh history (no operations carried over)
    /// 6. Pushes new experiment to the series
    ///
    /// # Use case:
    /// When you need a subset of columns from an experiment as a separate entity,
    /// e.g., extracting only time and smoothed mass for further processing.
    ///
    /// # Arguments:
    /// * `parent_idx` - Index of parent experiment in the series
    /// * `new_id` - Identifier for the new experiment
    /// * `columns` - Slice of column names to extract
    ///
    /// # Errors:
    /// Returns error if parent index is out of bounds, column list is empty, or column not found.
    pub fn create_experiment_from_columns(
        &mut self,
        parent_idx: usize,
        new_id: String,
        columns: &[&str],
    ) -> Result<(), TGADomainError> {
        let parent = self.get_experiment(parent_idx).ok_or_else(|| {
            TGADomainError::InvalidOperation(format!(
                "Experiment index {} out of bounds",
                parent_idx
            ))
        })?;

        let new_exp = Self::extract_columns_to_new_experiment(parent, new_id, columns)?;
        self.push(new_exp)?;
        Ok(())
    }

    /// Core extraction logic: creates new TGAExperiment from parent by selecting columns.
    ///
    /// # Implementation details:
    /// - Uses Polars `select()` to create new LazyFrame with only requested columns
    /// - Clones ColumnMeta for each selected column from parent schema
    /// - Semantic fields are filtered: preserved only if their column is in selection
    /// - New experiment gets empty operation history
    /// - Parent metadata cloned except for ID which is replaced
    fn extract_columns_to_new_experiment(
        parent: &TGAExperiment,
        new_id: String,
        columns: &[&str],
    ) -> Result<TGAExperiment, TGADomainError> {
        if columns.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "Column list cannot be empty".to_string(),
            ));
        }

        let mut select_exprs: Vec<Expr> = columns.iter().map(|&c| col(c)).collect();
        select_exprs.push(col(ROW_ID_COLUMN));
        let new_frame = parent.dataset.frame.clone().select(select_exprs);

        let mut new_schema_columns = HashMap::new();
        for &col_name in columns {
            if let Some(meta) = parent.dataset.schema.columns.get(col_name) {
                new_schema_columns.insert(col_name.to_string(), meta.clone());
            } else {
                return Err(TGADomainError::ColumnNotFound(col_name.to_string()));
            }
        }

        let new_schema = TGASchema {
            columns: new_schema_columns,
            time: Self::filter_semantic_field(&parent.dataset.schema.time, columns),
            temperature: Self::filter_semantic_field(&parent.dataset.schema.temperature, columns),
            mass: Self::filter_semantic_field(&parent.dataset.schema.mass, columns),
            alpha: Self::filter_semantic_field(&parent.dataset.schema.alpha, columns),
            dm_dt: Self::filter_semantic_field(&parent.dataset.schema.dm_dt, columns),
            eta: Self::filter_semantic_field(&parent.dataset.schema.eta, columns),
            deta_dt: Self::filter_semantic_field(&parent.dataset.schema.deta_dt, columns),
            dalpha_dt: Self::filter_semantic_field(&parent.dataset.schema.dalpha_dt, columns),
            dT_dt: Self::filter_semantic_field(&parent.dataset.schema.dT_dt, columns),
            E: Self::filter_semantic_field(&parent.dataset.schema.E, columns),
            R2: Self::filter_semantic_field(&parent.dataset.schema.R2, columns),
        };

        let mut new_dataset = TGADataset {
            frame: new_frame,
            schema: new_schema,
            data_lineage: parent.dataset.data_lineage.clone(),
            oneframeplot: None,
            history_of_operations: parent.dataset.history_of_operations.archived_clone(),
            undo_stack: Default::default(),
            undo_snapshot_latch: false,
        };
        new_dataset.data_lineage.retain_columns(columns);
        new_dataset.initialize_column_provenance();
        new_dataset.log_operation(
            "create_experiment_from_columns",
            crate::Kinetics::experimental_kinetics::one_experiment_dataset::AffectedColumns::Specific(
                columns.iter().map(|c| c.to_string()).collect(),
            ),
            None,
            format!(
                "Created experiment '{}' from parent '{}' using {} columns",
                new_id,
                parent.meta.id,
                columns.len()
            ),
            false,
        );

        let mut new_meta = parent.meta.clone();
        new_meta.id = new_id;
        new_meta.identity = uuid::Uuid::new_v4().to_string();

        Ok(TGAExperiment {
            dataset: new_dataset,
            meta: new_meta,
        })
    }

    /// Helper to filter semantic field references.
    /// Returns Some(name) only if the field exists and its column is in the selection.
    fn filter_semantic_field(field: &Option<String>, columns: &[&str]) -> Option<String> {
        field.as_ref().and_then(|name| {
            if columns.contains(&name.as_str()) {
                Some(name.clone())
            } else {
                None
            }
        })
    }

    //=======================================================================================
    //  GOLDEN PIPELINE
    //================================================================================
    pub fn drop_nulls(&mut self, id: &str) -> Result<(), TGADomainError> {
        self.try_mutate_by_id_in_place(id, |exp| exp.dataset.drop_nulls())
    }

    pub fn apply_golden_pipeline_inner(
        &mut self,
        id: &str,
        config: GoldenPipelineConfig,
    ) -> Result<Vec<String>, TGADomainError> {
        let mut new_columns = None;
        self.try_transform_by_id(id, |exp| {
            let (new_exp, cols) = exp.apply_golden_pipeline(config)?;
            new_columns = Some(cols);
            Ok(new_exp)
        })?;
        new_columns.ok_or_else(|| {
            TGADomainError::InvalidOperation(format!(
                "Golden Pipeline for experiment '{id}' completed without returning its output columns"
            ))
        })
    }
    pub fn apply_golden_pipeline(
        &mut self,
        id: &str,
        config: GoldenPipelineConfig,
    ) -> Result<(), TGADomainError> {
        let save_to_new = config.save_to_new_experiment;
        let drop_source = config.del_old_experiment;
        let source_index = self.index_by_id(id)?;
        let original_source = self.experiments()[source_index].clone();
        let mut candidate = self.clone();

        let new_columns = candidate.apply_golden_pipeline_inner(id, config)?;
        if save_to_new {
            let processed_index = candidate.index_by_id(id)?;
            let new_id = format!("proceeded_{id}");
            let selected: Vec<&str> = new_columns.iter().map(String::as_str).collect();
            let new_experiment = Self::extract_columns_to_new_experiment(
                &candidate.experiments()[processed_index],
                new_id.clone(),
                &selected,
            )?;
            candidate.push(new_experiment)?;
            candidate.drop_nulls(&new_id)?;
            candidate.assert_no_nulls(&new_id, "final")?;

            if drop_source {
                candidate.drop_experiment_by_id(id)?;
            } else {
                // Save-as-new must not silently rewrite the retained source.
                candidate.commit_experiment_update(source_index, original_source)?;
            }
        }

        *self = candidate;
        Ok(())
    }

    pub fn column_samples_for_all_experiment_for_plotting(
        &mut self,
        n_points: usize,
    ) -> Result<(HashMap<String, Vec<f64>>, SampledColumns), TGADomainError> {
        let mut data_map: HashMap<String, Vec<f64>> = HashMap::new();
        let mut sampled_cols = SampledColumns::new_empty();

        for id in self.ids() {
            let idx = self.index_by_id(&id)?;
            let frame = self.experiments()[idx].dataset.frame.clone().collect()?;
            for col in self.list_of_columns(&id)? {
                let short_name = format!("{}_{}", id, col);
                let eager_col: Vec<f64> = frame.column(&col)?.f64()?.into_no_null_iter().collect();
                let sampled_col = if n_points < eager_col.len() {
                    self.sample_column(&id, &col, None, n_points)?
                } else {
                    eager_col
                };
                sampled_cols.push_column(sampled_col.clone(), short_name.clone());
                data_map.insert(short_name, sampled_col);
            }
        }
        Ok((data_map, sampled_cols))
    }
}

/// Standalone function to create a new TGAExperiment from an existing one by selecting columns.
///
/// # What happens:
/// 1. Validates column list is non-empty
/// 2. Creates new LazyFrame with selected columns using Polars `select()`
/// 3. Builds new schema containing only metadata for selected columns
/// 4. Filters semantic bindings (time, mass, etc.) - keeps only if column selected
/// 5. Clones parent ExperimentMeta but replaces ID with new_id
/// 6. Returns new TGAExperiment with fresh history
///
/// # Difference from TGASeries method:
/// This version doesn't require mutable access to TGASeries. Use when you want
/// to create a derived experiment without immediately adding it to a series.
///
/// # Arguments:
/// * `parent` - Reference to parent experiment
/// * `new_id` - Identifier for new experiment
/// * `columns` - Column names to extract
///
/// # Returns:
/// New TGAExperiment containing only selected columns with properly filtered schema.
///
/// # Errors:
/// Returns error if column list is empty or any column not found in parent.
///
/// # Example:
/// ```ignore
/// let parent_exp = series.experiments[0];
/// let new_exp = create_experiment_from_columns(
///     &parent_exp,
///     "smoothed_data".to_string(),
///     &["time", "mass_smooth", "temperature"]
/// )?;
/// ```
pub fn create_experiment_from_columns(
    parent: &TGAExperiment,
    new_id: String,
    columns: &[&str],
) -> Result<TGAExperiment, TGADomainError> {
    if columns.is_empty() {
        return Err(TGADomainError::InvalidOperation(
            "Column list cannot be empty".to_string(),
        ));
    }

    let mut select_exprs: Vec<Expr> = columns.iter().map(|&c| col(c)).collect();
    select_exprs.push(col(ROW_ID_COLUMN));
    let new_frame = parent.dataset.frame.clone().select(select_exprs);

    let mut new_schema_columns = HashMap::new();
    for &col_name in columns {
        if let Some(meta) = parent.dataset.schema.columns.get(col_name) {
            new_schema_columns.insert(col_name.to_string(), meta.clone());
        } else {
            return Err(TGADomainError::ColumnNotFound(col_name.to_string()));
        }
    }

    let new_schema = TGASchema {
        columns: new_schema_columns,
        time: TGASeries::filter_semantic_field(&parent.dataset.schema.time, columns),
        temperature: TGASeries::filter_semantic_field(&parent.dataset.schema.temperature, columns),
        mass: TGASeries::filter_semantic_field(&parent.dataset.schema.mass, columns),
        alpha: TGASeries::filter_semantic_field(&parent.dataset.schema.alpha, columns),
        dm_dt: TGASeries::filter_semantic_field(&parent.dataset.schema.dm_dt, columns),
        eta: TGASeries::filter_semantic_field(&parent.dataset.schema.eta, columns),
        deta_dt: TGASeries::filter_semantic_field(&parent.dataset.schema.deta_dt, columns),
        dalpha_dt: TGASeries::filter_semantic_field(&parent.dataset.schema.dalpha_dt, columns),
        dT_dt: TGASeries::filter_semantic_field(&parent.dataset.schema.dT_dt, columns),
        E: TGASeries::filter_semantic_field(&parent.dataset.schema.E, columns),
        R2: TGASeries::filter_semantic_field(&parent.dataset.schema.R2, columns),
    };

    let mut new_dataset = TGADataset {
        frame: new_frame,
        schema: new_schema,
        data_lineage: parent.dataset.data_lineage.clone(),
        oneframeplot: None,
        history_of_operations:
            crate::Kinetics::experimental_kinetics::one_experiment_dataset::History::new(),
        undo_stack: Default::default(),
        undo_snapshot_latch: false,
    };
    new_dataset.data_lineage.retain_columns(columns);
    new_dataset.initialize_column_provenance();
    new_dataset.log_operation(
        "create_experiment_from_columns",
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::AffectedColumns::Specific(
            columns.iter().map(|c| c.to_string()).collect(),
        ),
        None,
        format!(
            "Created experiment '{}' from parent '{}' using {} columns",
            new_id,
            parent.meta.id,
            columns.len()
        ),
        false,
    );

    let mut new_meta = parent.meta.clone();
    new_meta.id = new_id;
    new_meta.identity = uuid::Uuid::new_v4().to_string();

    Ok(TGAExperiment {
        dataset: new_dataset,
        meta: new_meta,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::column_provenance::ColumnProvenance;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
        ColumnMeta, ColumnOrigin, History, Unit,
    };

    fn make_mock_dataset() -> TGADataset {
        let df = df! {
            "time" => &[0.0, 1.0, 2.0, 3.0, 4.0],
            "temperature" => &[300.0, 310.0, 320.0, 330.0, 340.0],
            "mass" => &[10.0, 9.8, 9.5, 9.2, 9.0],
            "mass_smooth" => &[10.0, 9.85, 9.55, 9.25, 9.0],
        }
        .unwrap();

        let mut columns = HashMap::new();
        columns.insert(
            "time".to_string(),
            ColumnMeta::raw("time".to_string(), Unit::Second, ColumnNature::Time),
        );
        columns.insert(
            "temperature".to_string(),
            ColumnMeta::raw(
                "temperature".to_string(),
                Unit::Kelvin,
                ColumnNature::Temperature,
            ),
        );
        columns.insert(
            "mass".to_string(),
            ColumnMeta::raw("mass".to_string(), Unit::Milligram, ColumnNature::Mass),
        );
        columns.insert(
            "mass_smooth".to_string(),
            ColumnMeta::new(
                "mass_smooth".to_string(),
                Unit::Milligram,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Mass,
                ColumnProvenance::manual(
                    "mass_smooth",
                    "create_experiment_from_columns",
                    Some("smoothed mass".to_string()),
                ),
            ),
        );

        let schema = TGASchema {
            columns,
            time: Some("time".to_string()),
            temperature: Some("temperature".to_string()),
            mass: Some("mass".to_string()),
            ..TGASchema::default()
        };

        let mut dataset = TGADataset {
            frame: df.lazy(),
            schema,
            data_lineage: Default::default(),
            oneframeplot: None,
            history_of_operations: History::new(),
            undo_stack: Default::default(),
            undo_snapshot_latch: false,
        };
        dataset.initialize_row_identity().unwrap();
        dataset.initialize_column_provenance();
        dataset
    }

    #[test]
    fn test_create_experiment_from_columns_basic() {
        let dataset = make_mock_dataset();
        let mut meta = ExperimentMeta::new();
        meta.id = "parent".to_string();
        meta.heating_rate = Some(10.0);
        let parent = TGAExperiment { dataset, meta };

        let new_exp =
            create_experiment_from_columns(&parent, "child".to_string(), &["time", "mass_smooth"])
                .unwrap();

        assert_eq!(new_exp.meta.id, "child");
        assert_eq!(new_exp.meta.heating_rate, Some(10.0));
        assert!(
            new_exp
                .dataset
                .history_of_operations
                .feed_text()
                .contains("create_experiment_from_columns")
        );
        assert!(
            new_exp
                .dataset
                .history_of_operations
                .vector_of_operations
                .len()
                > parent
                    .dataset
                    .history_of_operations
                    .vector_of_operations
                    .len()
        );
        assert!(
            new_exp.dataset.history_of_operations.vector_of_operations[..new_exp
                .dataset
                .history_of_operations
                .vector_of_operations
                .len()
                - 1]
                .iter()
                .all(|operation| !operation.reversible && operation.expr.is_none())
        );

        let df = new_exp.dataset.frame().collect().unwrap();
        assert_eq!(df.width(), 2);
        assert!(df.column("time").is_ok());
        assert!(df.column("mass_smooth").is_ok());
        assert!(df.column("temperature").is_err());
    }

    #[test]
    fn test_schema_filtered_correctly() {
        let dataset = make_mock_dataset();
        let parent = TGAExperiment {
            dataset,
            meta: ExperimentMeta::new(),
        };

        let new_exp =
            create_experiment_from_columns(&parent, "test".to_string(), &["time", "temperature"])
                .unwrap();

        assert_eq!(new_exp.dataset.schema.columns.len(), 2);
        assert!(new_exp.dataset.schema.columns.contains_key("time"));
        assert!(new_exp.dataset.schema.columns.contains_key("temperature"));
        assert!(!new_exp.dataset.schema.columns.contains_key("mass"));
    }

    #[test]
    fn test_semantic_fields_filtered() {
        let dataset = make_mock_dataset();
        let parent = TGAExperiment {
            dataset,
            meta: ExperimentMeta::new(),
        };

        let new_exp =
            create_experiment_from_columns(&parent, "test".to_string(), &["time", "mass_smooth"])
                .unwrap();

        assert_eq!(new_exp.dataset.schema.time, Some("time".to_string()));
        assert_eq!(new_exp.dataset.schema.temperature, None);
        assert_eq!(new_exp.dataset.schema.mass, None);
    }

    #[test]
    fn test_empty_columns_error() {
        let dataset = make_mock_dataset();
        let parent = TGAExperiment {
            dataset,
            meta: ExperimentMeta::new(),
        };

        let result = create_experiment_from_columns(&parent, "test".to_string(), &[]);

        assert!(result.is_err());
    }

    #[test]
    fn test_nonexistent_column_error() {
        let dataset = make_mock_dataset();
        let parent = TGAExperiment {
            dataset,
            meta: ExperimentMeta::new(),
        };

        let result =
            create_experiment_from_columns(&parent, "test".to_string(), &["time", "nonexistent"]);

        assert!(result.is_err());
    }

    #[test]
    fn test_series_method_adds_to_experiments() {
        let dataset = make_mock_dataset();
        let exp = TGAExperiment {
            dataset,
            meta: ExperimentMeta {
                identity: uuid::Uuid::new_v4().to_string(),
                id: "exp1".to_string(),
                heating_rate: Some(5.0),
                isothermal_temperature: None,
                thermal_mode: crate::Kinetics::experimental_kinetics::experiment_series_main::ExperimentThermalMode::NonIsothermal,
                comment: Some("test".to_string()),
                acquisition: Default::default(),
            },
        };

        let mut series = TGASeries::new();
        series.push(exp).unwrap();

        series
            .create_experiment_from_columns(0, "exp2".to_string(), &["time", "temperature"])
            .unwrap();

        assert_eq!(series.len(), 2);
        assert_eq!(series.experiments()[1].meta.id, "exp2");
        assert_eq!(series.experiments()[1].meta.heating_rate, Some(5.0));
        assert_eq!(
            series.experiments()[1].meta.comment,
            Some("test".to_string())
        );
    }

    #[test]
    fn test_series_method_invalid_index() {
        let mut series = TGASeries::new();

        let result = series.create_experiment_from_columns(0, "test".to_string(), &["time"]);

        assert!(result.is_err());
    }

    #[test]
    fn test_column_metadata_preserved() {
        let dataset = make_mock_dataset();
        let parent = TGAExperiment {
            dataset,
            meta: ExperimentMeta::new(),
        };

        let new_exp =
            create_experiment_from_columns(&parent, "test".to_string(), &["mass_smooth"]).unwrap();

        let meta = new_exp.dataset.schema.columns.get("mass_smooth").unwrap();
        assert_eq!(meta.unit, Unit::Milligram);
        assert_eq!(meta.origin, ColumnOrigin::PolarsDerived);
    }
}
