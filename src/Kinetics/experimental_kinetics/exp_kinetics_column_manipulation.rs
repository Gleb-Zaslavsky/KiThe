/*
Basic Transformations:

✅ with_column_expr - logs new column addition

✅ filter_rows - logs row filtering (irreversible)

✅ cut_interval - logs interval cutting (irreversible)

✅ trim_edges - logs edge trimming (irreversible)

✅ trim_null_edges - logs null edge trimming (irreversible)

✅ trim_null_edges_for_columns - logs selective null trimming (irreversible)

✅ rename_column - logs column renaming (reversible)

✅ drop_column - logs column deletion (irreversible)

Unit Transformations:

✅ celsius_to_kelvin - logs temperature unit conversion (reversible)

✅ seconds_to_hours - logs time unit conversion (reversible)

Algebraic Transformations:

✅ scale_columns - logs multi-column scaling (reversible)

✅ scale_column - logs single column scaling (reversible)

✅ scale_column_in_range_by_reference - logs conditional scaling (reversible)

✅ offset_column - logs column offset (reversible)

✅ offset_column_in_range_by_reference - logs conditional offset (reversible)

Calibration:

✅ calibrate_mass_from_voltage - logs mass calibration (reversible)

✅ calibrate_mass - logs mass calibration to new column (reversible)

✅ unary_column_op - logs generic unary operations (reversible)

Mathematical Operations:

✅ exp_column - logs exponential transformation (reversible)

✅ ln_column - logs logarithmic transformation (reversible)

Dimensionless Transformations:

✅ derive_dimensionless_mass - logs alpha calculation (reversible)

✅ dimensionless_mass - logs alpha calculation to custom column (reversible)

✅ derive_conversion - logs eta calculation (reversible)

✅ conversion - logs eta calculation to custom column (reversible)

*/

use crate::Kinetics::experimental_kinetics::column_provenance::{
    ColumnProvenance, ColumnTransformKind,
};
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
    AffectedColumns, ColumnMeta, ColumnNature, ColumnOrigin, ColumnTypes, TGADataset,
    TGADomainError, TimeMonotonicityReport, TimeOrderViolation, UnaryOp, Unit,
};
use crate::Kinetics::experimental_kinetics::row_identity::ROW_ID_COLUMN;
use log::{info, warn};
use polars::prelude::DataType;
use polars::prelude::Expr;
use polars::prelude::*;
use std::time::Instant;
use tabled::builder::Builder;
use tabled::settings::Style;

fn adjacent_finite_differences(values: &[Option<f64>]) -> Vec<f64> {
    values
        .windows(2)
        .filter_map(|pair| match pair {
            [Some(left), Some(right)] if left.is_finite() && right.is_finite() => {
                Some(right - left)
            }
            _ => None,
        })
        .collect()
}

impl TGADataset {
    //================================================================
    // GETTERS

    fn collect_bound_column_without_nulls(&self, column: &str) -> Result<Vec<f64>, TGADomainError> {
        Ok(self.column_as_array1(column)?.to_vec())
    }

    /// Получение значений времени
    pub fn get_time(&self) -> Result<Vec<f64>, TGADomainError> {
        let time_col = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?;
        self.collect_bound_column_without_nulls(time_col)
    }

    /// Получение значений массы
    pub fn get_mass(&self) -> Result<Vec<f64>, TGADomainError> {
        let mass_col = self
            .schema
            .mass
            .as_ref()
            .ok_or(TGADomainError::MassNotBound)?;
        self.collect_bound_column_without_nulls(mass_col)
    }

    /// Получение значений температуры
    pub fn get_temperature(&self) -> Result<Vec<f64>, TGADomainError> {
        let temp_col = self
            .schema
            .temperature
            .as_ref()
            .ok_or(TGADomainError::TemperatureNotBound)?;
        self.collect_bound_column_without_nulls(temp_col)
    }

    /// Получение значений указанной колонки
    pub fn get_column(&self, name: &str) -> Result<Vec<f64>, TGADomainError> {
        self.collect_bound_column_without_nulls(name)
    }
    /// Получение значений производной температуры
    pub fn get_dT_dt(&self) -> Result<Vec<f64>, TGADomainError> {
        let dT_dt_col = self
            .schema
            .dT_dt
            .as_ref()
            .ok_or(TGADomainError::DtDtNotFound)?;
        self.collect_bound_column_without_nulls(dT_dt_col)
    }
    /// Получение значений производной массы
    pub fn get_dm_dt(&self) -> Result<Vec<f64>, TGADomainError> {
        let dm_dt_col = self
            .schema
            .dm_dt
            .as_ref()
            .ok_or(TGADomainError::DmDtNotFound)?;
        self.collect_bound_column_without_nulls(dm_dt_col)
    }
    /// Получение значений безразмерной массы
    pub fn get_alpha(&self) -> Result<Vec<f64>, TGADomainError> {
        let alpha_col = self
            .schema
            .alpha
            .as_ref()
            .ok_or(TGADomainError::AlphaNotFound)?;
        self.collect_bound_column_without_nulls(alpha_col)
    }
    /// Получение значений производной безразмерной массы
    pub fn get_dalpha_dt(&self) -> Result<Vec<f64>, TGADomainError> {
        let dalpha_dt_col = self
            .schema
            .dalpha_dt
            .as_ref()
            .ok_or(TGADomainError::DalphaDtNotFound)?;
        self.collect_bound_column_without_nulls(dalpha_dt_col)
    }

    /// Получение значений степени превращения
    pub fn get_eta(&self) -> Result<Vec<f64>, TGADomainError> {
        let eta_col = self
            .schema
            .eta
            .as_ref()
            .ok_or(TGADomainError::EtaNotFound)?;
        self.collect_bound_column_without_nulls(eta_col)
    }
    /// Получение значений производной степени превращения
    pub fn get_deta_dt(&self) -> Result<Vec<f64>, TGADomainError> {
        let deta_dt_col = self
            .schema
            .deta_dt
            .as_ref()
            .ok_or(TGADomainError::DetaDtNotFound)?;
        self.collect_bound_column_without_nulls(deta_dt_col)
    }

    //================================================================
    // BASIC TRANSFORMATIONS: COLUMN CUT AND FILTER
    /// Добавление новой колонки с заданным выражением
    pub fn with_column_expr(
        mut self,
        meta: ColumnMeta,
        expr: Expr,
    ) -> Result<Self, TGADomainError> {
        println!("\n column: {} ", meta.name);
        let col_name = meta.name.clone();
        self.ensure_column_name_is_available(&col_name)?;
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone().alias(&meta.name));
        self.schema.columns.insert(meta.name.clone(), meta);

        self.log_operation(
            "with_column_expr",
            AffectedColumns::Specific(vec![col_name.clone()]),
            Some(expr),
            format!("Added column {}", col_name),
            true,
        );

        Ok(self)
    }
    /// Works on all columns at once
    ///✔ Zero copy
    /// ✔ Lazy
    /// Фильтрация строк по заданному предикату
    pub fn filter_rows(self, predicate: Expr) -> Result<Self, TGADomainError> {
        let mut dataset = self;
        dataset.filter_rows_inplace(predicate)?;
        Ok(dataset)
    }

    /// Deletes complete rows by their current zero-based row indices.
    /// The frame remains lazy; the operation is undoable through the normal snapshot stack.
    pub fn delete_rows_by_index(&mut self, row_indices: &[usize]) -> Result<(), TGADomainError> {
        if row_indices.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "No source rows were selected for deletion".to_string(),
            ));
        }
        self.ensure_row_identity()?;

        let mut indices = row_indices.to_vec();
        indices.sort_unstable();
        if indices.windows(2).any(|pair| pair[0] == pair[1]) {
            return Err(TGADomainError::InvalidOperation(
                "A source row index was selected more than once".to_string(),
            ));
        }

        let row_count_frame = self
            .frame
            .clone()
            .select([len().cast(DataType::UInt64).alias("row_count")])
            .collect()?;
        let row_count = row_count_frame
            .column("row_count")?
            .u64()?
            .get(0)
            .ok_or_else(|| {
                TGADomainError::InvalidOperation(
                    "Could not determine the source row count".to_string(),
                )
            })?;
        let invalid_indices = indices
            .iter()
            .filter_map(|index| {
                u64::try_from(*index)
                    .ok()
                    .filter(|index| *index >= row_count)
                    .map(|_| *index)
            })
            .collect::<Vec<_>>();
        if indices.iter().any(|index| u64::try_from(*index).is_err()) || !invalid_indices.is_empty()
        {
            return Err(TGADomainError::OutOfRange);
        }

        let mut row_index_name = "__deleted_source_row_index".to_string();
        while self.schema.columns.contains_key(&row_index_name) {
            row_index_name.push('_');
        }
        let row_index = col(&row_index_name).cast(DataType::UInt64);
        let deleted_indices = indices
            .iter()
            .map(|index| u64::try_from(*index).map_err(|_| TGADomainError::OutOfRange))
            .collect::<Result<Vec<_>, _>>()?;
        let deleted_indices = lit(Series::new("deleted_row_indices".into(), deleted_indices));
        let keep_row = row_index.is_in(deleted_indices, false).eq(lit(false));
        let frame = self
            .frame
            .clone()
            .clone()
            .with_row_index(row_index_name.clone(), None)
            .filter(keep_row)
            .drop(cols([row_index_name.as_str()]));
        let lineage = self.lineage_for_frame(&frame)?;

        self.push_undo_snapshot();
        self.data_lineage = lineage;
        self.log_operation(
            "delete_rows_by_index",
            AffectedColumns::All,
            None,
            format!("Deleted {} source row(s): {:?}", indices.len(), indices),
            false,
        );
        self.frame = frame;
        Ok(())
    }

    /// Replaces one numeric cell at a source-row index without materializing the frame.
    /// The expected value guards against applying a stale search result to another cell.
    pub fn replace_numeric_cell_at_row(
        &mut self,
        column: &str,
        row_index: usize,
        expected_value: f64,
        replacement_value: f64,
    ) -> Result<(), TGADomainError> {
        if !expected_value.is_finite() || !replacement_value.is_finite() {
            return Err(TGADomainError::InvalidOperation(
                "Cell values must be finite numbers".to_string(),
            ));
        }
        if !self.schema.columns.contains_key(column) {
            return Err(TGADomainError::ColumnNotFound(column.to_string()));
        }

        let row_index_u64 = u64::try_from(row_index).map_err(|_| TGADomainError::OutOfRange)?;
        let mut row_index_name = "__replace_source_row_index".to_string();
        while self.schema.columns.contains_key(&row_index_name) {
            row_index_name.push('_');
        }
        let row_index_expr = col(&row_index_name).cast(DataType::UInt64);
        let current_cell = self
            .frame
            .clone()
            .with_row_index(row_index_name.clone(), None)
            .filter(row_index_expr.clone().eq(lit(row_index_u64)))
            .select([col(column).first().alias("current_value")])
            .collect()?;
        let current_value = current_cell
            .column("current_value")?
            .f64()?
            .get(0)
            .ok_or(TGADomainError::OutOfRange)?;
        if !current_value.is_finite() || current_value.to_bits() != expected_value.to_bits() {
            return Err(TGADomainError::InvalidOperation(format!(
                "Cell '{column}' at source row {row_index} no longer contains the searched value"
            )));
        }

        let replacement_expr = when(row_index_expr.eq(lit(row_index_u64)))
            .then(lit(replacement_value))
            .otherwise(col(column))
            .alias(column);
        let frame = self
            .frame
            .clone()
            .clone()
            .with_row_index(row_index_name.clone(), None)
            .with_column(replacement_expr.clone())
            .drop(cols([row_index_name.as_str()]));

        self.push_undo_snapshot();
        self.log_operation(
            "replace_numeric_cell_at_row",
            AffectedColumns::Specific(vec![column.to_string()]),
            Some(replacement_expr),
            format!("Replaced {column}[{row_index}] from {expected_value} to {replacement_value}",),
            false,
        );
        self.frame = frame;
        Ok(())
    }

    pub(crate) fn filter_rows_inplace(&mut self, predicate: Expr) -> Result<(), TGADomainError> {
        self.filter_rows_with_operation(
            predicate,
            "filter_rows",
            AffectedColumns::All,
            "Filtered rows by predicate".to_string(),
        )
    }

    fn filter_rows_with_operation(
        &mut self,
        predicate: Expr,
        operation_name: &str,
        affected: AffectedColumns,
        description: String,
    ) -> Result<(), TGADomainError> {
        self.ensure_row_identity()?;
        let pred_clone = predicate.clone();
        let filtered = self.frame.clone().filter(predicate);
        let (frame, lineage) = if self.data_lineage.contributions.is_empty() {
            (filtered, self.data_lineage.clone())
        } else {
            // Row-scoped lineage must be clipped to the surviving IDs. Collect the
            // filtered frame once and reuse it, rather than evaluating the plan once
            // for IDs and again later when the lazy frame is consumed.
            let frame = filtered.collect()?;
            let row_ids = frame.column(ROW_ID_COLUMN)?.u64()?;
            let row_ids = (0..row_ids.len())
                .map(|index| {
                    row_ids.get(index).ok_or_else(|| {
                        TGADomainError::InvalidOperation(format!(
                            "Internal row ID is null at filtered row {index}"
                        ))
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut lineage = self.data_lineage.clone();
            lineage.retain_current_rows(&row_ids);
            (frame.lazy(), lineage)
        };
        self.push_undo_snapshot();

        self.log_operation(
            operation_name,
            affected,
            Some(pred_clone),
            description,
            false,
        );

        self.frame = frame;
        self.data_lineage = lineage;
        Ok(())
    }
    /// Фильтрация строк по маске
    pub fn filter_by_mask(self, mask: Expr) -> Result<Self, TGADomainError> {
        let mut dataset = self;
        dataset.filter_by_mask_inplace(mask)?;
        Ok(dataset)
    }

    pub(crate) fn filter_by_mask_inplace(&mut self, mask: Expr) -> Result<(), TGADomainError> {
        self.filter_rows_inplace(mask)
    }
    /// Handy helper: cut interval
    /// Обрезка данных вне заданного интервала
    pub fn cut_interval(self, colmn: &str, from: f64, to: f64) -> Result<Self, TGADomainError> {
        let mut dataset = self;
        dataset.cut_interval_inplace(colmn, from, to)?;
        Ok(dataset)
    }

    pub(crate) fn cut_interval_inplace(
        &mut self,
        colmn: &str,
        from: f64,
        to: f64,
    ) -> Result<(), TGADomainError> {
        println!("\n column: {} ", colmn);
        let pred = (col(colmn).gt(lit(from)).and(col(colmn).lt(lit(to)))).not();
        self.filter_rows_with_operation(
            pred,
            "cut_interval",
            AffectedColumns::All,
            format!("Cut interval ({}, {}) from column {}", from, to, colmn),
        )
    }
    /// Обрезка данных по времени вне заданного интервала
    pub fn cut_time_interval(self, from: f64, to: f64) -> Result<Self, TGADomainError> {
        let time_col = self
            .schema
            .time
            .clone()
            .ok_or(TGADomainError::TimeNotBound)?;
        println!("\n column: {} ", time_col);
        self.cut_interval(&time_col, from, to)
    }
    /// Обрезка данных по температуре вне заданного интервала
    pub fn cut_temperature_interval(self, from: f64, to: f64) -> Result<Self, TGADomainError> {
        let temp_col = self
            .schema
            .temperature
            .clone()
            .ok_or(TGADomainError::TemperatureNotBound)?;
        println!("\n column: {} ", temp_col);
        self.cut_interval(&temp_col, from, to)
    }
    /// Обрезка данных по массе вне заданного интервала
    pub fn cut_mass_interval(self, from: f64, to: f64) -> Result<Self, TGADomainError> {
        let mass_col = self
            .schema
            .mass
            .clone()
            .ok_or(TGADomainError::MassNotBound)?;
        println!("\n column: {} ", mass_col);
        self.cut_interval(&mass_col, from, to)
    }
    /// Обрезка данных до времени t_end
    /// Обрезка данных до времени t_start
    pub fn cut_before_time(self, t_start: f64) -> Result<Self, TGADomainError> {
        let time_col = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();
        println!("\n column: {} ", time_col);

        self.filter_rows(col(&time_col).gt_eq(lit(t_start)))
    }

    pub fn cut_after_time(self, t_after: f64) -> Result<Self, TGADomainError> {
        let time_col = self
            .schema
            .time
            .clone()
            .ok_or(TGADomainError::TimeNotBound)?;
        println!("\n column: {} ", time_col);

        self.filter_rows(col(&time_col).lt_eq(lit(t_after)))
    }
    /// trim edges
    /// Обрезка данных в заданном диапазоне
    pub fn trim_range(self, column: &str, from: f64, to: f64) -> Result<Self, TGADomainError> {
        let mut dataset = self;
        dataset.trim_range_inplace(column, from, to)?;
        Ok(dataset)
    }

    pub(crate) fn trim_range_inplace(
        &mut self,
        column: &str,
        from: f64,
        to: f64,
    ) -> Result<(), TGADomainError> {
        println!("\n column: {} ", column);
        self.filter_rows_inplace(
            // from ≤ x ≤ to
            col(column).gt_eq(lit(from)).and(col(column).lt_eq(lit(to))),
        )
    }
    /// Removes rows inside the closed interval `[from, to]` and keeps the rest.
    pub fn trim_range_inverse(
        self,
        column: &str,
        from: f64,
        to: f64,
    ) -> Result<Self, TGADomainError> {
        println!("\n column: {} ", column);
        self.filter_rows(col(column).lt(lit(from)).or(col(column).gt(lit(to))))
    }
    // When differentiation is used the last and the first
    // points of the rate column is nill
    /// Обрезка краев данных
    pub fn trim_edges(mut self, left: usize, right: usize) -> Result<Self, TGADomainError> {
        self.ensure_row_identity()?;
        let df = self.frame.clone().collect()?;
        let total = df.height();
        let length = total.saturating_sub(left.saturating_add(right));
        let sliced_df = df.slice(left as i64, length);
        let frame = sliced_df.lazy();
        let lineage = self.lineage_for_frame(&frame)?;
        self.push_undo_snapshot();

        self.log_operation(
            "trim_edges",
            AffectedColumns::All,
            None,
            format!("Trimmed {} rows from left, {} from right", left, right),
            false,
        );

        self.frame = frame;
        self.data_lineage = lineage;
        self.oneframeplot = None;
        Ok(self)
    }

    /// Обрезка краев с нулевыми значениями
    pub fn trim_null_edges(mut self) -> Result<Self, TGADomainError> {
        self.ensure_row_identity()?;
        let start = Instant::now();
        let df = self.frame.clone().collect()?;

        let mut left = 0usize;
        let mut right = 0usize;

        for col in df
            .columns()
            .iter()
            .filter(|column| column.name().as_str() != ROW_ID_COLUMN)
        {
            let s = col;
            let n = s.len();
            let mut l = 0;
            while l < n && s.is_null().get(l).unwrap_or(false) {
                l += 1;
            }
            let mut r = 0;
            while r < n && s.is_null().get(n - 1 - r).unwrap_or(false) {
                r += 1;
            }
            left = left.max(l);
            right = right.max(r);
        }

        if left.saturating_add(right) >= df.height() && df.height() > 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "Cannot trim null edges: no rows remain ({} leading + {} trailing null rows in a frame of {})",
                left,
                right,
                df.height()
            )));
        }

        let frame = self
            .frame
            .clone()
            .slice(left as i64, df.height().saturating_sub(left + right) as u32);
        let lineage = self.lineage_for_frame(&frame)?;
        self.push_undo_snapshot();
        self.frame = frame;
        self.data_lineage = lineage;

        self.log_operation(
            "trim_null_edges",
            AffectedColumns::All,
            None,
            format!("Trimmed {} null rows from left, {} from right", left, right),
            false,
        );
        info!("null trim finished in {} ms", start.elapsed().as_millis());
        Ok(self)
    }

    /// Обрезка краев с нулевыми значениями для указанных колонок
    pub fn trim_null_edges_for_columns(
        mut self,
        cols_to_trim: &[&str],
    ) -> Result<Self, TGADomainError> {
        self.ensure_row_identity()?;
        if cols_to_trim.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "At least one column is required to trim null edges".into(),
            ));
        }
        let df = self.frame.clone().collect()?;

        let mut left = 0usize;
        let mut right = 0usize;

        for &col_name in cols_to_trim {
            let s = df
                .column(col_name)
                .map_err(|_| TGADomainError::ColumnNotFound((*col_name).to_string()))?;
            let n = s.len();
            let mut l = 0;
            while l < n && s.is_null().get(l).unwrap_or(false) {
                l += 1;
            }
            let mut r = 0;
            while r < n && s.is_null().get(n - 1 - r).unwrap_or(false) {
                r += 1;
            }
            left = left.max(l);
            right = right.max(r);
        }

        if left.saturating_add(right) >= df.height() && df.height() > 0 {
            return Err(TGADomainError::InvalidOperation(format!(
                "Cannot trim null edges for columns {:?}: no rows remain ({} leading + {} trailing null rows in a frame of {})",
                cols_to_trim,
                left,
                right,
                df.height()
            )));
        }

        let frame = self
            .frame
            .clone()
            .slice(left as i64, df.height().saturating_sub(left + right) as u32);
        let lineage = self.lineage_for_frame(&frame)?;
        self.push_undo_snapshot();
        self.frame = frame;
        self.data_lineage = lineage;

        self.log_operation(
            "trim_null_edges_for_columns",
            AffectedColumns::All,
            None,
            format!(
                "Trimmed {} null rows from left, {} from right for {} columns",
                left,
                right,
                cols_to_trim.len()
            ),
            false,
        );

        Ok(self)
    }
    /// Переименование колонки
    pub fn rename_column(mut self, old: &str, new: &str) -> Result<Self, TGADomainError> {
        if old == ROW_ID_COLUMN || new == ROW_ID_COLUMN {
            return Err(TGADomainError::InvalidOperation(
                "The reserved row-identity column cannot be renamed".into(),
            ));
        }
        println!("\n column: {} ", old);
        println!("\n column: {} ", new);
        if old != new {
            self.ensure_column_name_is_available(new)?;
        }
        self.push_undo_snapshot();
        self.frame = self.frame.rename([old], [new], false);

        if old != new {
            self.schema.update_schema(old, new);
            self.schema.columns.remove(old);
            self.data_lineage.rename_column(old, new);
        }

        self.log_operation(
            "rename_column",
            AffectedColumns::Specific(vec![new.to_string()]),
            None,
            format!("Renamed column {} to {}", old, new),
            true,
        );

        Ok(self)
    }

    /// Drop a column by name from the dataset. This removes the column from the frame and metadata.
    /// If the column is currently bound as time, temperature, or mass, the corresponding binding is set to None.
    /// Удаление колонки
    pub fn drop_column(mut self, col_name: &str) -> Result<Self, TGADomainError> {
        if col_name == ROW_ID_COLUMN {
            return Err(TGADomainError::InvalidOperation(
                "The reserved row-identity column cannot be dropped".into(),
            ));
        }
        println!("\n column: {} ", col_name);
        let exists_in_meta = self.schema.columns.contains_key(col_name);
        let exists_in_frame = self
            .frame
            .clone()
            .collect_schema()?
            .iter_names()
            .any(|n| n == col_name);
        if !exists_in_meta && !exists_in_frame {
            return Err(TGADomainError::ColumnNotFound(col_name.into()));
        }

        let schema = self.frame.clone().collect_schema()?;
        let remaining_cols: Vec<Expr> = schema
            .iter_names()
            .filter(|&name| name != col_name)
            .map(|name| col(name.as_str()))
            .collect();
        self.push_undo_snapshot();
        self.frame = self.frame.select(remaining_cols);

        self.schema.drop_schema_record(col_name);
        self.data_lineage.retain_columns(
            &self
                .schema
                .columns
                .keys()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        );

        self.log_operation(
            "drop_column",
            AffectedColumns::Specific(vec![col_name.to_string()]),
            None,
            format!("Dropped column {}", col_name),
            false,
        );

        Ok(self)
    }

    /// Remove several columns as one validated, undoable schema operation.
    pub fn drop_columns_inplace(&mut self, col_names: &[String]) -> Result<(), TGADomainError> {
        if col_names.is_empty() {
            return Err(TGADomainError::InvalidOperation(
                "At least one column must be selected for deletion".into(),
            ));
        }

        let mut unique_names = Vec::with_capacity(col_names.len());
        for name in col_names {
            if !unique_names.contains(name) {
                unique_names.push(name.clone());
            }
        }

        let schema = self.frame.clone().collect_schema()?;
        for name in &unique_names {
            if !self.schema.columns.contains_key(name)
                && !schema.iter_names().any(|frame_name| frame_name == name)
            {
                return Err(TGADomainError::ColumnNotFound(name.clone()));
            }
        }

        let dropped = unique_names
            .iter()
            .cloned()
            .collect::<std::collections::HashSet<_>>();
        let remaining = schema
            .iter_names()
            .filter(|name| !dropped.contains(name.as_str()))
            .map(|name| col(name.as_str()))
            .collect::<Vec<_>>();

        self.push_undo_snapshot();
        self.frame = self.frame.clone().select(remaining);
        for name in &unique_names {
            self.schema.drop_schema_record(name);
        }
        self.data_lineage.retain_columns(
            &self
                .schema
                .columns
                .keys()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        );
        self.data_lineage.retain_columns(
            &self
                .schema
                .columns
                .keys()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        );
        self.log_operation(
            "drop_columns",
            AffectedColumns::Specific(unique_names.clone()),
            None,
            format!("Dropped columns: {}", unique_names.join(", ")),
            false,
        );
        Ok(())
    }

    /// Consuming wrapper around [`TGADataset::drop_columns_inplace`].
    pub fn drop_columns(mut self, col_names: &[String]) -> Result<Self, TGADomainError> {
        self.drop_columns_inplace(col_names)?;
        Ok(self)
    }
    //======================================================================
    // UNIT TRANSFORMATIONS
    /// Это не просто offset, это семантическая операция, меняющая единицы.
    pub fn celsius_to_kelvin_inplace(&mut self) -> Result<(), TGADomainError> {
        let col_name = self
            .schema
            .temperature
            .clone()
            .ok_or(TGADomainError::TemperatureNotBound)?;
        println!("\n column: {} ", col_name);
        if let Some(meta) = self.schema.columns.get(&col_name) {
            if meta.unit == Unit::Kelvin {
                return Ok(());
            }
        }
        let expr = (col(&col_name) + lit(273.15)).alias(&col_name);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        if let Some(meta) = self.schema.columns.get_mut(&col_name) {
            meta.unit = Unit::Kelvin;
            meta.origin = ColumnOrigin::PolarsDerived;
        }

        self.log_operation(
            "celsius_to_kelvin",
            AffectedColumns::Semantic(vec![ColumnTypes::Temperature]),
            Some(expr),
            format!("Converted {} from Celsius to Kelvin", col_name),
            true,
        );
        Ok(())
    }
    pub fn celsius_to_kelvin(mut self) -> Result<Self, TGADomainError> {
        self.celsius_to_kelvin_inplace()?;
        Ok(self)
    }
    /// Делим время на 3600 и меняем единицы на Hour
    pub fn seconds_to_hours_inplace(&mut self) -> Result<(), TGADomainError> {
        let col_name = self
            .schema
            .time
            .clone()
            .ok_or(TGADomainError::TimeNotBound)?;
        println!("\n column: {} ", col_name);
        if let Some(meta) = self.schema.columns.get(&col_name) {
            if meta.unit == Unit::Hour {
                return Ok(());
            }
        }
        let expr = (col(&col_name) / lit(3600.0)).alias(&col_name);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        if let Some(meta) = self.schema.columns.get_mut(&col_name) {
            meta.unit = Unit::Hour;
            meta.origin = ColumnOrigin::PolarsDerived;
        }

        self.log_operation(
            "seconds_to_hours",
            AffectedColumns::Semantic(vec![ColumnTypes::Time]),
            Some(expr),
            format!("Converted {} from seconds to hours", col_name),
            true,
        );
        Ok(())
    }
    pub fn seconds_to_hours(mut self) -> Result<Self, TGADomainError> {
        self.seconds_to_hours_inplace()?;
        Ok(self)
    }
    //=======================================================================
    // ARBITRARY ALGEBRAIC TRANSFORMATIONS ON COLUMN DATA
    /// Scale specified columns by factor
    /// Unit handling is not implemented yet
    pub fn scale_columns(mut self, cols: &[&str], factor: f64) -> Self {
        self.scale_columns_inplace(cols, factor);
        self
    }

    pub(crate) fn scale_columns_inplace(&mut self, cols: &[&str], factor: f64) {
        for &c in cols {
            println!("\n column: {} ", c);
        }
        let exprs: Vec<Expr> = cols
            .iter()
            .map(|&c| (col(c) * lit(factor)).alias(c))
            .collect();
        self.push_undo_snapshot();

        self.frame = self.frame.clone().with_columns(exprs);

        for &c in cols {
            if let Some(meta) = self.schema.columns.get_mut(c) {
                meta.origin = ColumnOrigin::PolarsDerived;
            }
        }

        self.log_operation(
            "scale_columns",
            AffectedColumns::Specific(cols.iter().map(|s| s.to_string()).collect()),
            None,
            format!("Scaled {} columns by factor {}", cols.len(), factor),
            true,
        );
    }

    pub fn scale_column(self, colmn: &str, factor: f64) -> Self {
        let mut dataset = self;
        dataset.scale_column_inplace(colmn, factor);
        dataset
    }

    pub(crate) fn scale_column_inplace(&mut self, colmn: &str, factor: f64) {
        let expr = (col(colmn) * lit(factor)).alias(colmn);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        self.log_operation(
            "scale_column",
            AffectedColumns::Specific(vec![colmn.to_string()]),
            Some(expr),
            format!("Scaled column {} by factor {}", colmn, factor),
            true,
        );
    }

    /// Scale values in `target_col` only where `reference_col` is inside closed interval `[from, to]`.
    pub fn scale_column_in_range_by_reference(
        mut self,
        target_col: &str,
        reference_col: &str,
        factor: f64,
        from: f64,
        to: f64,
    ) -> Self {
        self.scale_column_in_range_by_reference_inplace(
            target_col,
            reference_col,
            factor,
            from,
            to,
        );
        self
    }

    pub(crate) fn scale_column_in_range_by_reference_inplace(
        &mut self,
        target_col: &str,
        reference_col: &str,
        factor: f64,
        from: f64,
        to: f64,
    ) {
        println!("\n column: {} ", target_col);
        println!("\n column: {} ", reference_col);
        let expr = when(
            col(reference_col)
                .gt_eq(lit(from))
                .and(col(reference_col).lt_eq(lit(to))),
        )
        .then(col(target_col) * lit(factor))
        .otherwise(col(target_col))
        .alias(target_col);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        self.log_operation(
            "scale_column_in_range_by_reference",
            AffectedColumns::Specific(vec![target_col.to_string()]),
            Some(expr),
            format!(
                "Scaled {} by {} in range [{}, {}] of {}",
                target_col, factor, from, to, reference_col
            ),
            true,
        );
    }

    /// Scale values in `colmn` only where the same column is inside closed interval `[from, to]`.
    pub fn scale_column_in_its_range(self, colmn: &str, factor: f64, from: f64, to: f64) -> Self {
        self.scale_column_in_range_by_reference(colmn, colmn, factor, from, to)
    }

    pub(crate) fn scale_column_in_its_range_inplace(
        &mut self,
        colmn: &str,
        factor: f64,
        from: f64,
        to: f64,
    ) {
        self.scale_column_in_range_by_reference_inplace(colmn, colmn, factor, from, to);
    }

    //
    /// Сдвиг времени к нулю
    pub fn move_time_to_zero_inplace(&mut self) -> Result<(), TGADomainError> {
        let time = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();

        // Materialize the very first time value t0
        let df = self.frame.clone().select([col(&time)]).limit(1).collect()?;
        let t0 = df.column(&time)?.f64()?.get(0).ok_or_else(|| {
            TGADomainError::InvalidOperation("Time column is empty; cannot offset".into())
        })?;

        // Offset the time column by -t0
        self.offset_column_inplace(&time, -t0);
        Ok(())
    }
    pub fn move_time_to_zero(mut self) -> Result<Self, TGADomainError> {
        self.move_time_to_zero_inplace()?;
        Ok(self)
    }
    /// прибавление константы ко всем значениям в колонке
    /// Смещение значений в колонке на константу
    pub fn offset_column_inplace(&mut self, colmn: &str, offset: f64) {
        println!("\n column: {} ", colmn);
        let expr = (col(colmn) + lit(offset)).alias(colmn);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        self.log_operation(
            "offset_column",
            AffectedColumns::Specific(vec![colmn.to_string()]),
            Some(expr),
            format!("Offset column {} by {}", colmn, offset),
            true,
        );
    }
    pub fn offset_column(self, colmn: &str, offset: f64) -> Self {
        let mut dataset = self;
        dataset.offset_column_inplace(colmn, offset);
        dataset
    }

    /// Offset values in `target_col` only where `reference_col` is inside closed interval `[from, to]`.
    pub fn offset_column_in_range_by_reference(
        mut self,
        target_col: &str,
        reference_col: &str,
        offset: f64,
        from: f64,
        to: f64,
    ) -> Self {
        self.offset_column_in_range_by_reference_inplace(
            target_col,
            reference_col,
            offset,
            from,
            to,
        );
        self
    }

    pub(crate) fn offset_column_in_range_by_reference_inplace(
        &mut self,
        target_col: &str,
        reference_col: &str,
        offset: f64,
        from: f64,
        to: f64,
    ) {
        println!("\n column: {} ", target_col);
        println!("\n column: {} ", reference_col);
        let expr = when(
            col(reference_col)
                .gt_eq(lit(from))
                .and(col(reference_col).lt_eq(lit(to))),
        )
        .then(col(target_col) + lit(offset))
        .otherwise(col(target_col))
        .alias(target_col);
        self.push_undo_snapshot();
        self.frame = self.frame.clone().with_column(expr.clone());

        self.log_operation(
            "offset_column_in_range_by_reference",
            AffectedColumns::Specific(vec![target_col.to_string()]),
            Some(expr),
            format!(
                "Offset {} by {} in range [{}, {}] of {}",
                target_col, offset, from, to, reference_col
            ),
            true,
        );
    }

    /// Offset values in `colmn` only where the same column is inside closed interval `[from, to]`.
    pub fn offset_column_in_its_range(self, colmn: &str, offset: f64, from: f64, to: f64) -> Self {
        self.offset_column_in_range_by_reference(colmn, colmn, offset, from, to)
    }

    pub(crate) fn offset_column_in_its_range_inplace(
        &mut self,
        colmn: &str,
        offset: f64,
        from: f64,
        to: f64,
    ) {
        self.offset_column_in_range_by_reference_inplace(colmn, colmn, offset, from, to);
    }

    /// калибровочная прямая, от милливольт прибора к мг массы
    pub fn calibrate_mass_from_voltage(mut self, k: f64, b: f64) -> Result<Self, TGADomainError> {
        let col_name = self
            .schema
            .mass
            .clone()
            .ok_or(TGADomainError::MassNotBound)?;
        println!("\n column: {} ", col_name);

        let expr = (col(&col_name) * lit(k) + lit(b)).alias(&col_name);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        if let Some(meta) = self.schema.columns.get_mut(&col_name) {
            meta.unit = Unit::Milligram;
            meta.origin = ColumnOrigin::PolarsDerived;
        }

        self.log_operation(
            "calibrate_mass_from_voltage",
            AffectedColumns::Semantic(vec![ColumnTypes::Mass]),
            Some(expr),
            format!("Calibrated mass from voltage: {}*x + {}", k, b),
            true,
        );

        Ok(self)
    }

    /// Калибровка массы с заданными параметрами
    pub fn calibrate_mass(mut self, k: f64, b: f64, new_col: &str) -> Result<Self, TGADomainError> {
        let src = self
            .schema
            .mass
            .as_ref()
            .ok_or(TGADomainError::MassNotBound)?
            .clone();
        println!("\n column: {} ", src);
        if new_col != src {
            self.ensure_column_name_is_available(new_col)?;
        }
        let k = k.clone();
        let b = b.clone();
        let func = Box::new(move |u| k.clone() * u + b.clone());
        self.push_undo_snapshot();
        if new_col == src {
            let expr = (col(&src) * lit(k) + lit(b)).alias(&src);
            self.frame = self.frame.with_column(expr.clone());
            if let Some(meta) = self.schema.columns.get_mut(&src) {
                meta.unit = Unit::Milligram;
                meta.origin = ColumnOrigin::PolarsDerived;
                meta.provenance.push_step(
                    vec![src.clone()],
                    src.clone(),
                    ColumnTransformKind::Manual {
                        operation: "calibrate_mass".to_string(),
                        details: Some(format!("{}*x + {}", k, b)),
                    },
                    None,
                    Some(self.history_of_operations.vector_of_operations.len()),
                    true,
                );
            } else {
                self.schema.columns.insert(
                    src.clone(),
                    ColumnMeta::new(
                        src.clone(),
                        Unit::Milligram,
                        ColumnOrigin::PolarsDerived,
                        ColumnNature::Mass,
                        ColumnProvenance::manual(
                            src.clone(),
                            "calibrate_mass",
                            Some(format!("{}*x + {}", k, b)),
                        ),
                    ),
                );
            }
            self.log_operation(
                "calibrate_mass",
                AffectedColumns::Specific(vec![src.clone()]),
                Some(expr),
                format!("Calibrated mass in-place on {}: {}*x + {}", src, k, b),
                true,
            );
        } else {
            self.suppress_next_undo_snapshot();
            let updated = self.unary_column_op(
                &src,
                new_col,
                UnaryOp {
                    func: func,
                    output_unit: Unit::Milligram,
                    domain_check: None,
                },
            );
            self = updated?;
            self.schema.mass = Some(new_col.into());

            self.log_operation(
                "calibrate_mass",
                AffectedColumns::Specific(vec![new_col.to_string()]),
                None,
                format!("Calibrated mass to new column {}: {}*x + {}", new_col, k, b),
                true,
            );
        }

        self.schema.mass = Some(new_col.into());

        Ok(self)
    }

    /// Унарная операция над колонкой
    pub fn unary_column_op(
        mut self,
        src: &str,
        dst: &str,
        op: UnaryOp,
    ) -> Result<Self, TGADomainError> {
        println!("\n column: {} ", src);
        self.ensure_column_name_is_available(dst)?;
        if let Some(check) = op.domain_check {
            check(&self, src)?;
        }

        let dt = |_schema: &Schema, field: &Field| {
            Ok(Field::new(field.name().clone(), DataType::Float64))
        };

        let out_unit = op.output_unit;
        let func = op.func;

        self.push_undo_snapshot();
        self.frame = self.frame.with_column(
            col(src)
                .map(
                    move |s| {
                        let f = &func;
                        let out_series = s.f64()?.apply_values(|x| f(x)).into_series();
                        Ok(out_series.into())
                    },
                    dt,
                )
                .alias(dst),
        );

        self.schema.columns.insert(
            dst.to_string(),
            ColumnMeta::new(
                dst.to_string(),
                out_unit,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Unknown,
                ColumnProvenance::manual(
                    dst,
                    "unary_column_op",
                    Some(format!("applied unary op from {}", src)),
                ),
            ),
        );

        self.log_operation(
            "unary_column_op",
            AffectedColumns::Specific(vec![dst.to_string()]),
            None,
            format!(
                "Applied unary operation: {} -> {} (unit: {:?})",
                src, dst, out_unit
            ),
            true,
        );

        Ok(self)
    }

    /// Экспонента колонки
    pub fn exp_column(mut self, col_name: &str) -> Result<Self, TGADomainError> {
        println!("\n column: {} ", col_name);
        let df = self
            .frame
            .clone()
            .select([col(col_name).max().alias("max")])
            .collect()?;

        let max_val = Self::aggregate_value(&df, "max", col_name)?;

        if max_val > f64::MAX.ln() {
            return Err(TGADomainError::InvalidColumnValues {
                column: col_name.to_string(),
                details: "exponential would overflow f64".into(),
                indices: Vec::new(),
            });
        }
        let dt = |_schema: &Schema, field: &Field| {
            Ok(Field::new(field.name().clone(), DataType::Float64))
        };
        let new_name = format!("exp_{}", col_name);
        self.ensure_column_name_is_available(&new_name)?;
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(
            col(col_name)
                .map(
                    |s| Ok(s.f64()?.apply_values(|x| x.exp()).into_series().into()),
                    dt,
                )
                .alias(&new_name),
        );

        self.schema.columns.insert(
            new_name.clone(),
            ColumnMeta::new(
                new_name.clone(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Unknown,
                ColumnProvenance::manual(
                    new_name.clone(),
                    "exp_column",
                    Some(format!("exp({})", col_name)),
                ),
            ),
        );

        self.log_operation(
            "exp_column",
            AffectedColumns::Specific(vec![new_name.clone()]),
            None,
            format!("Computed exp({}) -> {}", col_name, new_name),
            true,
        );

        Ok(self)
    }

    /// Логарифмическая операция
    pub fn ln_op() -> Result<UnaryOp, TGADomainError> {
        let uo = UnaryOp {
            func: Box::new(|x| x.ln()),
            output_unit: Unit::Dimensionless,
            domain_check: Some(|ds, column| {
                let min_df = ds.frame.clone().select([col(column).min()]).collect()?;
                let min = Self::aggregate_value(&min_df, column, column)?;

                if !min.is_finite() || min <= 0.0 {
                    Err(TGADomainError::NonPositiveValues {
                        column: column.to_string(),
                    })
                } else {
                    Ok(())
                }
            }),
        };
        Ok(uo)
    }
    /// логарифмирование колонок с проверкой на неотрицательность
    pub fn ln_column(mut self, col_name: &str) -> Result<Self, TGADomainError> {
        println!("\n column: {} ", col_name);
        let df = self
            .frame
            .clone()
            .select([col(col_name).min().alias("min")])
            .collect()?;

        let min_val = Self::aggregate_value(&df, "min", col_name)?;

        if min_val <= 0.0 {
            return Err(TGADomainError::NonPositiveValues {
                column: col_name.to_string(),
            });
        }
        let dt = |_schema: &Schema, field: &Field| {
            Ok(Field::new(field.name().clone(), DataType::Float64))
        };
        let new_name = format!("ln_{}", col_name);
        self.ensure_column_name_is_available(&new_name)?;
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(
            col(col_name)
                .map(
                    |s| Ok(s.f64()?.apply_values(|x| x.ln()).into_series().into()),
                    dt,
                )
                .alias(&new_name),
        );

        self.schema.columns.insert(
            new_name.clone(),
            ColumnMeta::new(
                new_name.clone(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Unknown,
                ColumnProvenance::manual(
                    new_name.clone(),
                    "ln_column",
                    Some(format!("ln({})", col_name)),
                ),
            ),
        );

        self.log_operation(
            "ln_column",
            AffectedColumns::Specific(vec![new_name.clone()]),
            None,
            format!("Computed ln({}) -> {}", col_name, new_name),
            true,
        );

        Ok(self)
    }
    /// среднее по интервалу
    /// Вычисление среднего значения по интервалу
    pub fn mean_on_interval(
        &self,
        value_col: &str,
        time_col: &str,
        from: f64,
        to: f64,
    ) -> Result<f64, TGADomainError> {
        println!("\n column: {} ", value_col);
        println!("\n column: {} ", time_col);
        let df = self
            .frame
            .clone()
            .filter(
                col(time_col)
                    .gt_eq(lit(from))
                    .and(col(time_col).lt_eq(lit(to))),
            )
            .select([col(value_col).mean()])
            .collect()?;

        Self::aggregate_value(&df, value_col, value_col)
    }

    /// Compute mean of `col` restricted to its own value range `[from, to]`.
    /// This is just a thin wrapper around `mean_on_interval` using the same
    /// column for values and the range filter.
    pub fn mean_on_interval_on_own_range(
        &self,
        colmn: &str,
        from: f64,
        to: f64,
    ) -> Result<f64, TGADomainError> {
        let df = self
            .frame
            .clone()
            .filter(col(colmn).gt_eq(lit(from)).and(col(colmn).lt_eq(lit(to))))
            .select([col(colmn).mean()])
            .collect()?;

        Self::aggregate_value(&df, colmn, colmn)
    }

    /// Compute the average of all entries in the specified column.
    pub fn mean_on_column(&self, col_name: &str) -> Result<f64, TGADomainError> {
        let df = self
            .frame
            .clone()
            .select([col(col_name).mean()])
            .collect()?;
        Self::aggregate_value(&df, col_name, col_name)
    }

    fn aggregate_value(
        df: &DataFrame,
        result_column: &str,
        source_column: &str,
    ) -> Result<f64, TGADomainError> {
        let value = df
            .column(result_column)?
            .f64()?
            .get(0)
            .ok_or_else(|| TGADomainError::EmptyColumn(source_column.to_string()))?;
        if !value.is_finite() {
            return Err(TGADomainError::InvalidColumnValues {
                column: source_column.to_string(),
                details: "aggregate produced a non-finite value".into(),
                indices: Vec::new(),
            });
        }
        Ok(value)
    }
    //======================================================================
    // DIMENSIONLESS
    /// dimensionless mass
    /// Получение безразмерной массы
    pub fn derive_dimensionless_mass(mut self, from: f64, to: f64) -> Result<Self, TGADomainError> {
        if !from.is_finite() || !to.is_finite() || to <= from {
            return Err(TGADomainError::InvalidConversionRange);
        }
        let mass_col = self
            .schema
            .mass
            .clone()
            .ok_or(TGADomainError::MassNotBound)?;
        println!("\n column: {} ", mass_col);
        let time_col = self
            .schema
            .time
            .clone()
            .ok_or(TGADomainError::TimeNotBound)?;
        println!("\n column: {} ", time_col);

        let m0 = self.mean_on_interval(&mass_col, &time_col, from, to)?;
        if m0 <= 0.0 {
            return Err(TGADomainError::InvalidReferenceMass);
        }

        let new_name = "alpha".to_string();
        self.ensure_column_name_is_available(&new_name)?;

        let expr = (col(&mass_col) / lit(m0)).alias(&new_name);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_name.clone(),
            ColumnMeta::new(
                new_name.clone(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::DimensionlessMass,
                ColumnProvenance::manual(
                    new_name.clone(),
                    "derive_dimensionless_mass",
                    Some(format!("derived from {}", mass_col)),
                ),
            ),
        );

        self.schema.alpha = Some("alpha".to_string());

        self.log_operation(
            "derive_dimensionless_mass",
            AffectedColumns::Specific(vec!["alpha".to_string()]),
            Some(expr),
            format!(
                "Computed dimensionless mass alpha from {} (m0={:.4})",
                mass_col, m0
            ),
            true,
        );

        Ok(self)
    }

    /// Relative mass `alpha = m / m0`.
    /// Получение безразмерной массы.
    /// Relative mass `alpha = m / m0` from an explicitly chosen source column.
    /// The legacy wrapper below still uses the bound mass column.
    pub fn dimensionless_mass_from_column(
        mut self,
        source_col: &str,
        from: f64,
        to: f64,
        new_col: &str,
    ) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        let mass = source_col.to_string();
        println!("\n column: {} ", mass);

        let time = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();
        println!("\n column: {} ", time);

        let baseline = self
            .frame
            .clone()
            .filter(col(&time).gt_eq(lit(from)).and(col(&time).lt_eq(lit(to))))
            .select([col(&mass).mean()])
            .collect()?;
        let m0 = Self::aggregate_value(&baseline, &mass, &mass)?;

        if m0 <= 0.0 {
            return Err(TGADomainError::InvalidReferenceMass);
        }

        self.ensure_column_name_is_available(new_col)?;
        let expr = (col(&mass) / lit(m0)).alias(new_col);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_col.into(),
            ColumnMeta::new(
                new_col.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::DimensionlessMass,
                ColumnProvenance::manual(
                    new_col,
                    "dimensionless_mass_from_column",
                    Some(format!("derived from {}", mass)),
                ),
            ),
        );

        self.schema.alpha = Some(new_col.to_string());

        self.log_operation(
            "derive_dimensionless_mass",
            AffectedColumns::Specific(vec!["alpha".to_string()]),
            Some(expr),
            format!(
                "Computed dimensionless mass alpha from {} (m0={:.4})",
                mass, m0
            ),
            true,
        );

        info!(
            "dimensionless_mass_from_column completed in {:?} ms",
            start.elapsed().as_millis()
        );

        Ok(self)
    }

    pub fn dimensionless_mass(
        mut self,
        from: f64,
        to: f64,
        new_col: &str,
    ) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        let mass = self
            .schema
            .mass
            .as_ref()
            .ok_or(TGADomainError::MassNotBound)?
            .clone();
        println!("\n column: {} ", mass);

        let time = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();
        println!("\n column: {} ", time);

        let baseline = self
            .frame
            .clone()
            .filter(col(&time).gt_eq(lit(from)).and(col(&time).lt_eq(lit(to))))
            .select([col(&mass).mean()])
            .collect()?;
        let m0 = Self::aggregate_value(&baseline, &mass, &mass)?;

        if m0 <= 0.0 {
            return Err(TGADomainError::InvalidReferenceMass);
        }
        self.ensure_column_name_is_available(new_col)?;

        let expr = (col(&mass) / lit(m0)).alias(new_col);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_col.into(),
            ColumnMeta::new(
                new_col.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::DimensionlessMass,
                ColumnProvenance::manual(
                    new_col,
                    "dimensionless_mass",
                    Some(format!("derived from {}", mass)),
                ),
            ),
        );
        self.schema.alpha = Some(new_col.to_string());

        self.log_operation(
            "dimensionless_mass",
            AffectedColumns::Specific(vec![new_col.to_string()]),
            Some(expr),
            format!(
                "Computed dimensionless mass {} from {} (m0={:.4})",
                new_col, mass, m0
            ),
            true,
        );
        info!(
            "dimensionless_mass completed in {:?} ms",
            start.elapsed().as_millis()
        );
        Ok(self)
    }
    /// Conversion `eta = 1 - alpha`.
    /// Получение конверсии.
    pub fn derive_conversion(mut self) -> Result<Self, TGADomainError> {
        let src = "alpha";
        println!("\n column: {} ", src);
        let dst = "eta";
        self.ensure_column_name_is_available(dst)?;

        let expr = (lit(1.0) - col(src)).alias(dst);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            dst.into(),
            ColumnMeta::new(
                dst.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Conversion,
                ColumnProvenance::manual(
                    dst,
                    "derive_conversion",
                    Some("eta = 1 - alpha".to_string()),
                ),
            ),
        );
        self.schema.eta = Some(dst.to_string());

        self.log_operation(
            "derive_conversion",
            AffectedColumns::Specific(vec!["eta".to_string()]),
            Some(expr),
            "Computed conversion eta = 1 - alpha".to_string(),
            true,
        );

        Ok(self)
    }

    /// Conversion `eta = 1 - m/m0` from an explicitly chosen source column.
    pub fn conversion_from_column(
        mut self,
        source_col: &str,
        from: f64,
        to: f64,
        new_col: &str,
    ) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        if !from.is_finite() || !to.is_finite() || to <= from {
            return Err(TGADomainError::InvalidConversionRange);
        }
        let mass = source_col.to_string();
        println!("\n column: {} ", mass);

        let time = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();
        println!("\n column: {} ", time);

        let m0 = self
            .frame
            .clone()
            .filter(col(&time).gt_eq(lit(from)).and(col(&time).lt_eq(lit(to))))
            .select([col(&mass).mean()])
            .collect()?
            .column(&mass)?
            .f64()?
            .get(0)
            .ok_or(TGADomainError::InvalidReferenceMass)?;

        if m0 <= 0.0 {
            return Err(TGADomainError::InvalidReferenceMass);
        }

        self.ensure_column_name_is_available(new_col)?;

        let expr = (lit(1.0) - col(&mass) / lit(m0)).alias(new_col);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_col.into(),
            ColumnMeta::new(
                new_col.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Conversion,
                ColumnProvenance::manual(
                    new_col,
                    "conversion",
                    Some(format!("derived from {}", mass)),
                ),
            ),
        );
        self.schema.eta = Some(new_col.to_string());

        self.log_operation(
            "conversion",
            AffectedColumns::Specific(vec![new_col.to_string()]),
            Some(expr),
            format!(
                "Computed conversion {} from {} (m0={:.4})",
                new_col, mass, m0
            ),
            true,
        );
        info!(
            "conversion_from_column completed in {:?} ms",
            start.elapsed().as_millis()
        );
        Ok(self)
    }

    /// Конверсия
    pub fn conversion(mut self, from: f64, to: f64, new_col: &str) -> Result<Self, TGADomainError> {
        let start = Instant::now();
        if !from.is_finite() || !to.is_finite() || to <= from {
            return Err(TGADomainError::InvalidConversionRange);
        }
        self.ensure_column_name_is_available(new_col)?;
        let mass = self
            .schema
            .mass
            .as_ref()
            .ok_or(TGADomainError::MassNotBound)?
            .clone();
        println!("\n column: {} ", mass);

        let time = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();
        println!("\n column: {} ", time);

        let m0 = self
            .frame
            .clone()
            .filter(col(&time).gt_eq(lit(from)).and(col(&time).lt_eq(lit(to))))
            .select([col(&mass).mean()])
            .collect()?
            .column(&mass)?
            .f64()?
            .get(0)
            .ok_or(TGADomainError::InvalidReferenceMass)?;

        if m0 <= 0.0 {
            return Err(TGADomainError::InvalidReferenceMass);
        }

        let expr = (lit(1.0) - col(&mass) / lit(m0)).alias(new_col);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_col.into(),
            ColumnMeta::new(
                new_col.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Conversion,
                ColumnProvenance::manual(
                    new_col,
                    "conversion_with_m0",
                    Some(format!("derived from {}", mass)),
                ),
            ),
        );
        self.schema.eta = Some(new_col.to_string());

        self.log_operation(
            "conversion",
            AffectedColumns::Specific(vec![new_col.to_string()]),
            Some(expr),
            format!(
                "Computed conversion {} from {} (m0={:.4})",
                new_col, mass, m0
            ),
            true,
        );
        info!(
            "conversion completed in {:?} ms",
            start.elapsed().as_millis()
        );
        Ok(self)
    }

    /// Conversion `eta = 1 - alpha` with a fixed reference mass `m0`.
    /// Useful for synthetic data where the true initial mass is known.
    pub fn conversion_with_m0(mut self, m0: f64, new_col: &str) -> Result<Self, TGADomainError> {
        let mass = self
            .schema
            .mass
            .as_ref()
            .ok_or(TGADomainError::MassNotBound)?
            .clone();
        println!("\n column: {} ", mass);

        if m0 <= 0.0 || !m0.is_finite() {
            return Err(TGADomainError::InvalidReferenceMass);
        }
        self.ensure_column_name_is_available(new_col)?;

        let expr = (lit(1.0) - col(&mass) / lit(m0)).alias(new_col);
        self.push_undo_snapshot();
        self.frame = self.frame.with_column(expr.clone());

        self.schema.columns.insert(
            new_col.into(),
            ColumnMeta::new(
                new_col.to_string(),
                Unit::Dimensionless,
                ColumnOrigin::PolarsDerived,
                ColumnNature::Conversion,
                ColumnProvenance::manual(
                    new_col,
                    "conversion_with_m0",
                    Some(format!("derived from {}", mass)),
                ),
            ),
        );
        self.schema.eta = Some(new_col.to_string());

        self.log_operation(
            "conversion_with_m0",
            AffectedColumns::Specific(vec![new_col.to_string()]),
            Some(expr),
            format!(
                "Computed conversion {} from {} (m0={:.4})",
                new_col, mass, m0
            ),
            true,
        );

        Ok(self)
    }
    //================================================================================================
    //      DIAGNOSTICS AND TESTING
    /// Check for null values in all columns and print information
    /// Проверка на наличие null значений
    pub fn check_nulls(self) -> Result<Self, TGADomainError> {
        let df = self.frame.clone().collect()?;
        for col_name in df.get_column_names() {
            let null_count = df.column(col_name)?.null_count();
            println!("Column '{}': {} null values", col_name, null_count);
        }
        Ok(self)
    }

    /// Проверка на наличие null значений для операции
    pub fn check_nulls_for_operation(self, operation: &str) -> Result<Self, TGADomainError> {
        let df = self.frame.clone().collect()?;
        for col_name in df.get_column_names() {
            let null_count = df.column(col_name)?.null_count();
            if null_count > 0 {
                println!(
                    "Opaeration {}. Column '{}': {} null values",
                    operation, col_name, null_count
                )
            };
        }
        Ok(self)
    }

    /// Проверка на наличие null значений для операции (заимствованная версия)
    pub fn check_nulls_for_operation_borrowed(
        &self,
        operation: &str,
    ) -> Result<(), TGADomainError> {
        let df = self.frame.clone().collect()?;
        for col_name in df.get_column_names() {
            let null_count = df.column(col_name)?.null_count();
            if null_count > 0 {
                println!(
                    "Opaeration {}. Column '{}': {} null values",
                    operation, col_name, null_count
                )
            };
        }
        Ok(())
    }
    /// Проверка отсутствия null значений
    /// Checks that time values are strictly increasing: t[i] > t[i-1].
    /// Returns each offending time value t[i] where monotonicity fails.
    /// Build a structured report for the currently bound time column.
    ///
    /// The report separates invalid values from ordering problems so the GUI
    /// can render human-readable diagnostics instead of a bare `FAILED`.
    pub fn time_monotonicity_report(&self) -> Result<TimeMonotonicityReport, TGADomainError> {
        let time_col = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?;
        let df = self.frame.clone().collect()?;
        let series = df.column(&time_col)?;
        let time = series.f64()?;

        let mut null_indices = Vec::new();
        let mut nan_indices = Vec::new();
        let mut infinite_indices = Vec::new();
        let mut duplicate_pairs = Vec::new();
        let mut decreasing_pairs = Vec::new();
        let mut prev_valid: Option<(usize, f64)> = None;

        for (idx, maybe_t) in time.iter().enumerate() {
            match maybe_t {
                None => null_indices.push(idx),
                Some(t) if t.is_nan() => nan_indices.push(idx),
                Some(t) if !t.is_finite() => infinite_indices.push(idx),
                Some(t) => {
                    if let Some((_, prev_t)) = prev_valid {
                        if t == prev_t {
                            duplicate_pairs.push(TimeOrderViolation {
                                index: idx,
                                previous: prev_t,
                                current: t,
                            });
                        } else if t < prev_t {
                            decreasing_pairs.push(TimeOrderViolation {
                                index: idx,
                                previous: prev_t,
                                current: t,
                            });
                        }
                    }
                    prev_valid = Some((idx, t));
                }
            }
        }

        let is_strictly_increasing = null_indices.is_empty()
            && nan_indices.is_empty()
            && infinite_indices.is_empty()
            && duplicate_pairs.is_empty()
            && decreasing_pairs.is_empty();
        let sortable_without_data_loss =
            null_indices.is_empty() && nan_indices.is_empty() && infinite_indices.is_empty();

        Ok(TimeMonotonicityReport {
            time_column: time_col.clone(),
            len: time.len(),
            null_indices,
            nan_indices,
            infinite_indices,
            duplicate_pairs,
            decreasing_pairs,
            is_strictly_increasing,
            sortable_without_data_loss,
        })
    }

    pub fn monotony_of_time_check(&self) -> Result<Vec<f64>, TGADomainError> {
        let report = self.time_monotonicity_report()?;
        if report.has_invalid_values() {
            return Err(TGADomainError::InvalidOperation(format!(
                "Time monotony check failed for '{}' because it contains null/NaN/inf values",
                report.time_column
            )));
        }

        let mut failures: Vec<(usize, f64)> = report
            .duplicate_pairs
            .iter()
            .map(|v| (v.index, v.current))
            .chain(report.decreasing_pairs.iter().map(|v| (v.index, v.current)))
            .collect();
        failures.sort_by_key(|(idx, _)| *idx);
        Ok(failures.into_iter().map(|(_, value)| value).collect())
    }

    /// Sort the entire dataset by the currently bound time column in place.
    ///
    /// This keeps row alignment intact: every column follows the same row
    /// permutation, so the operation is safe for multi-column experiments.
    pub fn sort_by_bound_time_inplace(&mut self) -> Result<(), TGADomainError> {
        self.ensure_row_identity()?;
        let time_col = self
            .schema
            .time
            .as_ref()
            .ok_or(TGADomainError::TimeNotBound)?
            .clone();

        let start = Instant::now();
        let report = self.time_monotonicity_report()?;

        if !report.sortable_without_data_loss {
            let mut problems = Vec::new();
            if !report.null_indices.is_empty() {
                problems.push(format!("nulls at indices {:?}", report.null_indices));
            }
            if !report.nan_indices.is_empty() {
                problems.push(format!("NaNs at indices {:?}", report.nan_indices));
            }
            if !report.infinite_indices.is_empty() {
                problems.push(format!(
                    "infinities at indices {:?}",
                    report.infinite_indices
                ));
            }
            warn!(
                "Cannot sort by bound time column '{}' because it contains {}",
                time_col,
                problems.join(", ")
            );
            return Err(TGADomainError::InvalidOperation(format!(
                "Cannot sort by time column '{}' because it contains {}",
                time_col,
                problems.join(", ")
            )));
        }

        self.push_undo_snapshot();
        self.frame = self
            .frame
            .clone()
            .sort([time_col.as_str()], Default::default());
        self.oneframeplot = None;
        self.log_operation(
            "sort_by_bound_time",
            AffectedColumns::All,
            None,
            format!("Sorted all rows by bound time column '{}'", time_col),
            true,
        );
        info!(
            "Dataset sorted by bound time column '{}' in {} ms",
            time_col,
            start.elapsed().as_millis()
        );
        Ok(())
    }

    /// Sort the entire dataset by the currently bound time column.
    ///
    /// Convenience consuming wrapper around `sort_by_bound_time_inplace`.
    pub fn sort_by_bound_time(mut self) -> Result<Self, TGADomainError> {
        self.sort_by_bound_time_inplace()?;
        Ok(self)
    }

    pub fn assert_no_nulls(self, operation: &str) -> Result<Self, TGADomainError> {
        let df = self.frame.clone().collect()?;

        let mut offenders = Vec::new();

        for col in df.get_column_names() {
            let n = df.column(col)?.null_count();
            if n > 0 {
                offenders.push((col.to_string(), n));
            }
        }

        if !offenders.is_empty() {
            return Err(TGADomainError::InvalidOperation(format!(
                "Operation '{}': nulls detected {:?}",
                operation, offenders
            )));
        }

        Ok(self)
    }

    /// Вывод статистики по колонкам
    pub fn print_column_stats(&self, cols: &[&str]) -> Result<(), TGADomainError> {
        let df = self.frame.clone().collect()?;

        for &col in cols {
            let series = df.column(col)?;
            let actual_type = series.dtype().to_string();
            let s = series.f64().map_err(|_| TGADomainError::NonNumericColumn {
                column: col.to_string(),
                actual_type,
            })?;
            // Nulls can be expected at derivative/resampling edges. Preserve
            // their positions for local differences so gaps are never bridged.
            let optional_values: Vec<Option<f64>> = s.iter().collect();
            let values: Vec<f64> = optional_values.iter().flatten().copied().collect();
            if values.is_empty() {
                return Err(TGADomainError::EmptyColumn(col.to_string()));
            }
            let non_finite_indices = optional_values
                .iter()
                .enumerate()
                .filter_map(|(index, value)| {
                    value.filter(|value| !value.is_finite()).map(|_| index)
                })
                .collect::<Vec<_>>();
            if !non_finite_indices.is_empty() {
                return Err(TGADomainError::InvalidColumnValues {
                    column: col.to_string(),
                    details: "statistics require finite values".into(),
                    indices: non_finite_indices,
                });
            }

            let mean = values.iter().copied().sum::<f64>() / values.len() as f64;
            let std = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
                / values.len() as f64)
                .sqrt();

            let diffs = adjacent_finite_differences(&optional_values);
            let noise = if diffs.is_empty() {
                0.0
            } else {
                diffs.iter().map(|value| value.powi(2)).sum::<f64>().sqrt() / diffs.len() as f64
            };

            println!(
                "Column '{}': n={}, missing={}, adjacent_pairs={}, mean={:.4}, std={:.4}, diff_noise={:.4}",
                col,
                values.len(),
                optional_values.len() - values.len(),
                diffs.len(),
                mean,
                std,
                noise
            );
        }
        Ok(())
    }

    /// Проверка наличия обязательных колонок
    pub fn validate_required_columns(&self, cols: &[&str]) -> Result<(), TGADomainError> {
        let schema = &self.schema;

        for &col in cols {
            if !schema.columns.contains_key(col) {
                return Err(TGADomainError::InvalidOperation(format!(
                    "Required column '{}' is missing",
                    col
                )));
            }
        }
        Ok(())
    }

    /// Samples all dataframe columns into `n` evenly spaced layers.
    ///
    /// Outer vector: sampled layers (rows),
    /// inner vector: values for each column at that sampled index.
    /// Null values are represented as `NaN`.
    /// Выборка всех колонок в n равномерно распределенных слоев
    pub fn sample_all_columns_even_layers(
        &self,
        n: usize,
    ) -> Result<Vec<Vec<f64>>, TGADomainError> {
        let public_columns = self.list_of_columns();
        let public_projection = public_columns
            .iter()
            .map(|name| col(name.as_str()))
            .collect::<Vec<_>>();
        let df = self.frame.clone().select(public_projection).collect()?;
        let width = df.width();
        let height = df.height();

        if n == 0 || width == 0 || height == 0 {
            return Ok(Vec::new());
        }

        let sample_count = n.min(height);
        let indices: Vec<usize> = if sample_count == 1 {
            vec![0]
        } else {
            (0..sample_count)
                .map(|i| i * (height - 1) / (sample_count - 1))
                .collect()
        };

        let mut columns_sampled: Vec<Vec<f64>> = Vec::with_capacity(width);

        for col in df.columns() {
            let col_f64 = col.cast(&DataType::Float64)?;
            let chunked = col_f64.f64()?;
            let sampled = indices
                .iter()
                .map(|&idx| chunked.get(idx).unwrap_or(f64::NAN))
                .collect::<Vec<f64>>();
            columns_sampled.push(sampled);
        }

        let mut layers: Vec<Vec<f64>> = vec![Vec::with_capacity(width); sample_count];
        for col_values in &columns_sampled {
            for (row_i, value) in col_values.iter().enumerate() {
                layers[row_i].push(*value);
            }
        }

        Ok(layers)
    }

    /// Builds a table from `sample_all_columns_even_layers` using `tabled`.
    ///
    /// `headers` should correspond to dataframe columns by position.
    /// If a header entry is `None` or missing, the dataframe column name is used.
    /// Построение таблицы из выборки колонок
    pub fn sample_all_columns_even_layers_table(
        &self,
        n: usize,
        headers: Vec<Option<String>>,
    ) -> Result<(), TGADomainError> {
        let df = self.frame.clone().collect()?;
        let layers = self.sample_all_columns_even_layers(n)?;

        if df.width() == 0 {
            return Ok(());
        }

        let mut builder = Builder::default();
        let header_row: Vec<String> = if headers.is_empty() {
            let header_row: Vec<String> = self.list_of_columns();
            header_row
        } else {
            let header_row: Vec<String> = df
                .columns()
                .iter()
                .enumerate()
                .map(|(i, col)| {
                    headers
                        .get(i)
                        .and_then(|h| h.clone())
                        .unwrap_or_else(|| col.name().to_string())
                })
                .collect();
            header_row
        };
        builder.push_record(header_row);

        for row in layers {
            builder.push_record(row.into_iter().map(|v| format!("{:.6}", v)));
        }

        let mut table = builder.build();
        table.with(Style::rounded());
        println!("{}", table);
        Ok(())
        //Ok(table.to_string())
    }
}

#[cfg(test)]
mod nullable_statistics_tests {
    use super::{adjacent_finite_differences, column_stats};
    use polars::prelude::*;

    #[test]
    fn difference_statistic_does_not_bridge_null_gaps() {
        let differences =
            adjacent_finite_differences(&[Some(0.0), Some(1.0), None, Some(100.0), Some(101.0)]);

        assert_eq!(differences, vec![1.0, 1.0]);
    }

    #[test]
    fn column_stats_reports_missing_values_instead_of_hiding_them() {
        let frame = DataFrame::new(
            5,
            vec![
                Series::new(
                    "signal".into(),
                    vec![Some(1.0), None, Some(3.0), None, Some(5.0)],
                )
                .into(),
            ],
        )
        .unwrap();

        let stats = column_stats(&frame, "signal").unwrap();

        assert_eq!(stats.valid_count, 3);
        assert_eq!(stats.missing_count, 2);
        assert_eq!(stats.mean, 3.0);
        assert_eq!(stats.min, 1.0);
        assert_eq!(stats.max, 5.0);
    }

    #[test]
    fn column_stats_rejects_empty_and_non_finite_samples_explicitly() {
        let all_null = DataFrame::new(
            2,
            vec![Series::new("signal".into(), vec![None::<f64>; 2]).into()],
        )
        .unwrap();
        assert!(matches!(
            column_stats(&all_null, "signal"),
            Err(crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError::EmptyColumn(name)) if name == "signal"
        ));

        let non_finite = DataFrame::new(
            3,
            vec![Series::new("signal".into(), vec![Some(1.0), Some(f64::NAN), Some(3.0)]).into()],
        )
        .unwrap();
        assert!(matches!(
            column_stats(&non_finite, "signal"),
            Err(crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError::InvalidColumnValues { indices, .. }) if indices == vec![1]
        ));
    }
}

#[derive(Debug, Clone)]
pub struct ColumnStats {
    pub mean: f64,
    pub std: f64,
    pub mad: f64,
    pub min: f64,
    pub max: f64,
    /// Number of finite, present values used in the summary.
    pub valid_count: usize,
    /// Number of null rows omitted from the univariate summary.
    pub missing_count: usize,
}
//use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::extract_f64_column;
/// Статистика по колонке
pub fn column_stats(df: &DataFrame, col: &str) -> Result<ColumnStats, TGADomainError> {
    let column = df.column(col)?;
    let actual_type = column.dtype().to_string();
    let s = column.f64().map_err(|_| TGADomainError::NonNumericColumn {
        column: col.into(),
        actual_type,
    })?;

    let optional_values: Vec<Option<f64>> = s.iter().collect();
    let invalid_indices = optional_values
        .iter()
        .enumerate()
        .filter_map(|(index, value)| value.filter(|value| !value.is_finite()).map(|_| index))
        .collect::<Vec<_>>();
    if !invalid_indices.is_empty() {
        return Err(TGADomainError::InvalidColumnValues {
            column: col.into(),
            details: "statistics require finite values".into(),
            indices: invalid_indices,
        });
    }
    let missing_count = optional_values.len() - optional_values.iter().flatten().count();
    let values: Vec<f64> = optional_values.into_iter().flatten().collect();
    if values.is_empty() {
        return Err(TGADomainError::EmptyColumn(col.into()));
    }

    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let std = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / values.len() as f64).sqrt();

    let mut sorted = values.clone();
    sorted.sort_by(f64::total_cmp);
    let med = sorted[sorted.len() / 2];
    let mad = sorted.iter().map(|v| (v - med).abs()).sum::<f64>() / sorted.len() as f64;

    Ok(ColumnStats {
        mean,
        std,
        mad,
        min: *sorted.first().unwrap(),
        max: *sorted.last().unwrap(),
        valid_count: values.len(),
        missing_count,
    })
}

#[derive(Debug)]
pub struct StatsDiff {
    pub before: ColumnStats,
    pub after: ColumnStats,
}

impl StatsDiff {
    pub fn std_ratio(&self) -> f64 {
        self.after.std / self.before.std
    }

    pub fn mad_ratio(&self) -> f64 {
        self.after.mad / self.before.mad
    }

    pub fn improvement(&self) -> bool {
        self.std_ratio() < 1.0 && self.mad_ratio() < 1.0
    }
}

/// Сравнение статистики колонок
pub fn diff_column_stats(
    before: &DataFrame,
    after: &DataFrame,
    col: &str,
) -> Result<StatsDiff, TGADomainError> {
    Ok(StatsDiff {
        before: column_stats(before, col)?,
        after: column_stats(after, col)?,
    })
}

#[derive(Debug, Clone, Copy)]
pub struct OperationGuarantees {
    pub preserves_length: bool,
    pub produces_nulls: bool,
    pub preserves_monotonicity: bool,
}

use std::collections::HashMap;
/// Гарантии операций
pub fn operation_guarantees() -> HashMap<&'static str, OperationGuarantees> {
    use OperationGuarantees as G;

    HashMap::from([
        (
            "trim_edges",
            G {
                preserves_length: false,
                produces_nulls: false,
                preserves_monotonicity: true,
            },
        ),
        (
            "hampel_filter",
            G {
                preserves_length: true,
                produces_nulls: false,
                preserves_monotonicity: true,
            },
        ),
        (
            "rolling_mean",
            G {
                preserves_length: true,
                produces_nulls: true,
                preserves_monotonicity: true,
            },
        ),
        (
            "sg_filter",
            G {
                preserves_length: true,
                produces_nulls: false,
                preserves_monotonicity: true,
            },
        ),
        (
            "spline_smooth",
            G {
                preserves_length: true,
                produces_nulls: false,
                preserves_monotonicity: true,
            },
        ),
        (
            "derive_rate",
            G {
                preserves_length: false,
                produces_nulls: true,
                preserves_monotonicity: false,
            },
        ),
    ])
}
