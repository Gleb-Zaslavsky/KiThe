use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::HampelStrategy;
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::Unit;
use crate::gui::experimental_kinetics_gui::help_view::contextual_help_link;
use crate::gui::experimental_kinetics_gui::model::{PlotModel, TGAGUIError};
use RustedSciThe::numerical::data_processing::lowess_wrapper::LowessConfig;
use RustedSciThe::numerical::data_processing::splines::SplineKind;
use std::collections::HashMap;

#[derive(Clone)]
struct PendingHampelDrop {
    experiment_id: String,
    column: String,
    window: usize,
    sigma: f64,
    output_column: Option<String>,
    rows_to_drop: usize,
    data_revision: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SplineKindChoice {
    Linear,
    Cosine,
    Bezier,
}

impl Default for SplineKindChoice {
    fn default() -> Self {
        Self::Linear
    }
}

fn fresh_or_validate_name(
    existing: &[String],
    requested: &str,
    base: &str,
) -> Result<String, String> {
    let requested = requested.trim();
    if !requested.is_empty() {
        if existing.iter().any(|name| name == requested) {
            return Err(format!(
                "Column '{requested}' already exists. Resampling only creates new columns; choose another name."
            ));
        }
        return Ok(requested.to_string());
    }

    if !existing.iter().any(|name| name == base) {
        return Ok(base.to_string());
    }
    for suffix in 2_u64.. {
        let candidate = format!("{base}_{suffix}");
        if !existing.iter().any(|name| name == &candidate) {
            return Ok(candidate);
        }
    }
    unreachable!("u64 column-name suffix space exhausted")
}

fn resolve_lowess_output_name(
    existing: &[String],
    source: &str,
    requested: &str,
) -> Result<String, String> {
    let requested = requested.trim();
    if requested.is_empty() {
        return fresh_or_validate_name(existing, "", &format!("lowess_{source}"));
    }
    if requested != source && existing.iter().any(|name| name == requested) {
        return Err(format!(
            "LOWESS output column '{requested}' already exists. Choose a new name or enter the source name '{source}' to replace it explicitly."
        ));
    }
    Ok(requested.to_string())
}

fn ensure_unique_output_names(names: &[String]) -> Result<(), String> {
    let mut unique = std::collections::HashSet::with_capacity(names.len());
    if names.iter().all(|name| unique.insert(name)) {
        Ok(())
    } else {
        Err("The new time and signal columns must have distinct names.".into())
    }
}

// Group: Mathematics
pub struct Mathematics {
    show_hampel_window: bool,
    show_sg_window: bool,
    show_rolling_window: bool,
    show_splines_window: bool,
    show_sql_splines_window: bool,
    show_lowess_window: bool,

    hampel_col: Option<String>,
    hampel_window: usize,
    hampel_sigma: f64,
    hampel_strategy: HampelStrategy,
    hampel_out_col: String,
    pending_hampel_drop: Option<PendingHampelDrop>,

    sg_col: Option<String>,
    sg_window: usize,
    sg_poly_order: usize,
    sg_deriv: usize,
    sg_delta: f64,
    sg_out_col: String,

    rolling_col: Option<String>,
    rolling_window: usize,
    rolling_out_col: String,
    rolling_synchronized_group: bool,
    rolling_group_columns: Vec<String>,
    rolling_group_out_columns: HashMap<String, String>,
    rolling_group_smooth_x: bool,
    rolling_group_out_x: String,

    splines_new_time_col: String,
    splines_n_points: usize,
    splines_kind: SplineKindChoice,
    splines_bezier_tension: f64,
    splines_out_col: String,

    sql_splines_new_time_col: String,
    sql_splines_time_col: Option<String>,
    sql_splines_experiment_id: Option<String>,
    sql_splines_selected_cols: Vec<String>,
    sql_splines_out_cols: HashMap<String, String>,
    sql_splines_degree: usize,
    sql_splines_n_points: usize,
    sq_splines_n_internal_knots: usize,

    lowess_time_col: Option<String>,
    lowess_fraction: f64,
    lowess_iterations: usize,
    lowess_delta: f64,
    lowess_parallel: bool,
    lowess_selected_cols: Vec<String>,
    lowess_out_cols: HashMap<String, String>,
    time_grid_cache: HashMap<(String, String, u64), Option<(f64, &'static str, f64)>>,
}

impl Mathematics {
    /// Summarize the selected curve's real input grid once per dataset revision.
    fn time_grid_summary(&mut self, model: &PlotModel) -> Option<(f64, &'static str, f64)> {
        let curve = model
            .get_selected_curve_index()
            .and_then(|index| model.plots.get(index))
            .or_else(|| {
                if model.is_only_one_shown() {
                    model.plots.iter().find(|curve| curve.is_shown())
                } else {
                    None
                }
            })?;
        let experiment = model
            .series
            .get_experiment_by_id(&curve.experiment_id)
            .ok()?;
        let experiment_id = curve.experiment_id.clone();
        let x_name = curve.x_name.clone();
        let y_name = curve.y_name.clone();
        let unit = experiment.dataset.schema.columns.get(&x_name)?.unit;
        let unit_name = match unit {
            Unit::Second => "s",
            Unit::Minute => "min",
            Unit::Hour => "h",
            _ => return None,
        };
        let revision = model.series.data_revision();
        let key = (experiment_id.clone(), x_name.clone(), revision);
        if let Some(cached) = self.time_grid_cache.get(&key) {
            return *cached;
        }

        let result = (|| {
            let block = experiment.dataset.materialize(&x_name, &[&y_name]).ok()?;
            let grid = block.grid.as_ref();
            let mut steps: Vec<f64> = grid
                .windows(2)
                .map(|pair| (pair[1] - pair[0]).abs())
                .filter(|step| step.is_finite() && *step > 0.0)
                .collect();
            if steps.is_empty() {
                return None;
            }
            let middle = steps.len() / 2;
            steps.select_nth_unstable_by(middle, f64::total_cmp);
            let median_step = if steps.len() % 2 == 0 {
                let lower = steps[..middle].iter().copied().max_by(f64::total_cmp)?;
                (lower + steps[middle]) * 0.5
            } else {
                steps[middle]
            };
            let (min, max) = grid
                .iter()
                .copied()
                .filter(|x| x.is_finite())
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), x| {
                    (min.min(x), max.max(x))
                });
            let span = max - min;
            (span.is_finite() && span > 0.0).then_some((median_step, unit_name, span))
        })();
        self.time_grid_cache.clear();
        self.time_grid_cache.insert(key, result);
        result
    }

    fn show_window_duration(&mut self, ui: &mut egui::Ui, model: &PlotModel, points: usize) {
        if let Some((median_step, unit, _)) = self.time_grid_summary(model) {
            let covered = median_step * points.saturating_sub(1) as f64;
            ui.small(format!(
                "Input-grid width: {covered:.6} {unit} ({points} points; median input step {median_step:.6} {unit})."
            ));
        } else {
            ui.small("Time span unavailable: select a curve with a bound time unit and at least two distinct time points.");
        }
    }

    pub(crate) fn close_window_on_layer(&mut self, layer: Option<egui::LayerId>) -> bool {
        let Some(layer) = layer else { return false };
        let windows = [
            ("Hampel filter", &mut self.show_hampel_window),
            ("Savitzky Golay", &mut self.show_sg_window),
            ("rolling mean", &mut self.show_rolling_window),
            ("Splines", &mut self.show_splines_window),
            ("LSQ Splines", &mut self.show_sql_splines_window),
            ("LOWESS", &mut self.show_lowess_window),
        ];
        for (title, is_open) in windows {
            if layer.id == egui::Id::unique(Some(title)) && *is_open {
                *is_open = false;
                return true;
            }
        }
        false
    }

    pub fn new() -> Self {
        Self {
            show_hampel_window: false,
            show_sg_window: false,
            show_rolling_window: false,
            show_splines_window: false,
            show_sql_splines_window: false,
            show_lowess_window: false,

            hampel_col: None,
            hampel_window: 11,
            hampel_sigma: 3.0,
            hampel_strategy: HampelStrategy::ReplaceWithMedian,
            hampel_out_col: String::new(),
            pending_hampel_drop: None,

            sg_col: None,
            sg_window: 11,
            sg_poly_order: 3,
            sg_deriv: 0,
            sg_delta: 1.0,
            sg_out_col: String::new(),

            rolling_col: None,
            rolling_window: 5,
            rolling_out_col: String::new(),
            rolling_synchronized_group: false,
            rolling_group_columns: Vec::new(),
            rolling_group_out_columns: HashMap::new(),
            rolling_group_smooth_x: false,
            rolling_group_out_x: String::new(),

            splines_new_time_col: String::new(),
            splines_n_points: 1000,
            splines_kind: SplineKindChoice::Linear,
            splines_bezier_tension: 0.5,
            splines_out_col: String::new(),

            sql_splines_new_time_col: String::new(),
            sql_splines_time_col: None,
            sql_splines_experiment_id: None,
            sql_splines_selected_cols: Vec::new(),
            sql_splines_out_cols: HashMap::new(),
            sql_splines_degree: 3,
            sql_splines_n_points: 1000,
            sq_splines_n_internal_knots: 0,

            lowess_time_col: None,
            lowess_fraction: 0.5,
            lowess_iterations: 3,
            lowess_delta: 0.01,
            lowess_parallel: true,
            lowess_selected_cols: Vec::new(),
            lowess_out_cols: HashMap::new(),
            time_grid_cache: HashMap::new(),
        }
    }

    pub fn show_menu(&mut self, ui: &mut egui::Ui) {
        if ui.button("Hampel filter").on_hover_text("Robust local-median outlier filter; opens settings for the selected column and output behavior.").clicked() {
            self.show_hampel_window = true;
        }

        if ui.button(" Savitzky Golay").on_hover_text("Local polynomial smoother or derivative estimator; opens column, window, order and output settings.").clicked() {
            self.show_sg_window = true;
        }

        if ui
            .button("rolling mean")
            .on_hover_text(
                "Sliding-window mean smoother; opens source, window and output settings.",
            )
            .clicked()
        {
            self.show_rolling_window = true;
        }

        if ui
            .button("Splines")
            .on_hover_text(
                "Interpolate the selected curve onto a new time grid; creates resampled columns.",
            )
            .clicked()
        {
            self.show_splines_window = true;
        }

        if ui
            .button("LSQ Splines")
            .on_hover_text(
                "Fit a least-squares B-spline and resample the selected curve into new columns.",
            )
            .clicked()
        {
            self.show_sql_splines_window = true;
        }

        if ui.button("LOWESS").on_hover_text("Locally weighted regression smoother for selected columns versus a chosen time column.").clicked() {
            self.show_lowess_window = true;
        }
    }

    pub fn show_windows(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        self.show_hampel_window(ctx, model);
        self.show_hampel_drop_confirmation(ctx, model);
        self.show_sg_window(ctx, model);
        self.show_rolling_window(ctx, model);
        self.show_splines_window(ctx, model);
        self.show_lsq_splines_window(ctx, model);
        self.show_lowess_window(ctx, model);
    }

    fn columns_for_selected(model: &PlotModel) -> Result<Vec<String>, TGAGUIError> {
        model.list_of_columns_for_selected()
    }

    fn selected_column_ui(
        ui: &mut egui::Ui,
        label_text: &str,
        combo_id: &str,
        selected_col: &mut Option<String>,
        columns: &[String],
        default_col: Option<&str>,
    ) {
        if columns.is_empty() {
            ui.label("No columns available for selected curve.");
            return;
        }

        if selected_col
            .as_ref()
            .map(|col| !columns.contains(col))
            .unwrap_or(true)
        {
            *selected_col = default_col
                .filter(|default| columns.iter().any(|column| column == default))
                .map(str::to_owned)
                .or_else(|| columns.first().cloned());
        }

        let selected_text = selected_col
            .clone()
            .unwrap_or_else(|| "Select column".to_owned());
        ui.horizontal(|ui| {
            ui.label(label_text);
            let combo = egui::ComboBox::from_id_salt(combo_id)
                .selected_text(selected_text)
                .show_ui(ui, |ui| {
                    for col in columns {
                        ui.selectable_value(selected_col, Some(col.clone()), col);
                    }
                });
            let _ = combo.response.accessible_name(label_text);
        });
    }

    fn set_action_error(model: &mut PlotModel, err: TGAGUIError) {
        let text = Self::error_text(err);
        let _ = model.push_message(&text);
    }

    fn error_text(err: TGAGUIError) -> String {
        err.to_string()
    }

    fn finalize_success(model: &mut PlotModel, message: &str) {
        if let Err(err) = model.create_points_for_selected_curve() {
            Self::set_action_error(
                model,
                TGAGUIError::post_commit_warning(format!(
                    "the filter was applied, but the selected graph could not be refreshed; existing curves were preserved ({err})"
                )),
            );
            return;
        }
        model.reset_view();
        let _ = model.push_message(message);
    }

    fn show_hampel_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_hampel_window {
            return;
        }

        let mut open = self.show_hampel_window;
        let mut close_clicked = false;
        egui::Window::new("Hampel filter")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Robust outlier filter: compares each point with a local median and MAD-based threshold. Apply reads the selected column and settings; a different output name creates a new column, while the source name replaces it.");
                ui.add_space(4.0);
                match Self::columns_for_selected(model) {
                    Ok(columns) => {
                        let default_col = model.this_is_y().ok();
                        Self::selected_column_ui(
                            ui,
                            "Column",
                            "hampel_filter_column_combo",
                            &mut self.hampel_col,
                            &columns,
                            default_col.as_deref(),
                        );
                    }
                    Err(err) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(err));
                    }
                }

                ui.horizontal(|ui| {
                    let label = ui.label("Window size").on_hover_text(
                        "Number of samples used for the local median and MAD; approximate span in X units is shown below.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.hampel_window).speed(1.0));
                    value.labelled_by(label.id);
                });
                self.show_window_duration(ui, model, self.hampel_window);
                ui.horizontal(|ui| {
                    let label = ui.label("Sigma threshold").on_hover_text(
                        "Outlier cutoff in scaled-MAD units. Larger values flag fewer samples.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.hampel_sigma).speed(0.1));
                    value.labelled_by(label.id);
                });

                let strategy_text = match self.hampel_strategy {
                    HampelStrategy::ReplaceWithMedian => "ReplaceWithMedian",
                    HampelStrategy::ReplaceWithNaN => "ReplaceWithNaN",
                    HampelStrategy::Drop => "Drop outlier rows",
                };
                egui::ComboBox::from_id_salt("hampel_strategy_combo")
                    .selected_text(strategy_text)
                    .show_ui(ui, |ui| {
                        if ui
                            .selectable_label(
                                matches!(self.hampel_strategy, HampelStrategy::ReplaceWithMedian),
                                "ReplaceWithMedian",
                            )
                            .clicked()
                        {
                            self.hampel_strategy = HampelStrategy::ReplaceWithMedian;
                        }
                        if ui
                            .selectable_label(
                                matches!(self.hampel_strategy, HampelStrategy::ReplaceWithNaN),
                                "ReplaceWithNaN",
                            )
                            .clicked()
                        {
                            self.hampel_strategy = HampelStrategy::ReplaceWithNaN;
                        }
                        if ui
                            .selectable_label(
                                matches!(self.hampel_strategy, HampelStrategy::Drop),
                                "Drop outlier rows",
                            )
                            .clicked()
                        {
                            self.hampel_strategy = HampelStrategy::Drop;
                        }
                    })
                    .response
                    .accessible_name("Strategy");
                if matches!(self.hampel_strategy, HampelStrategy::Drop) {
                    ui.colored_label(
                        egui::Color32::YELLOW,
                        "This removes detected rows from every column in the experiment and requires confirmation.",
                    );
                }

                ui.horizontal(|ui| {
                    let label = ui.label("Output column (optional)");
                    let input = ui.text_edit_singleline(&mut self.hampel_out_col);
                    input.labelled_by(label.id);
                });

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Requires a source column, window size and sigma threshold. A different output name creates a column; using the source name edits it in place. Drop outlier rows removes complete rows from the whole experiment and asks for confirmation.").clicked() {
                        let Some(col) = self.hampel_col.clone().or_else(|| model.this_is_y().ok())
                        else {
                            let _ = model.push_message("Select a column first.");
                            return;
                        };
                        let out_col = if self.hampel_out_col.trim().is_empty() {
                            None
                        } else {
                            Some(self.hampel_out_col.trim())
                        };

                        if matches!(self.hampel_strategy, HampelStrategy::Drop) {
                            let experiment_id = match model.get_experiment_by_selected_curve() {
                                Ok(id) => id,
                                Err(error) => {
                                    Self::set_action_error(model, error);
                                    return;
                                }
                            };
                            match model.hampel_drop_count_for_experiment(
                                &experiment_id,
                                &col,
                                self.hampel_window.max(1),
                                self.hampel_sigma,
                            ) {
                                Ok(rows_to_drop) => {
                                    self.pending_hampel_drop = Some(PendingHampelDrop {
                                        experiment_id,
                                        column: col,
                                        window: self.hampel_window.max(1),
                                        sigma: self.hampel_sigma,
                                        output_column: out_col.map(str::to_string),
                                        rows_to_drop,
                                        data_revision: model.series.data_revision(),
                                    });
                                }
                                Err(error) => Self::set_action_error(model, error),
                            }
                        } else {
                            match model.hampel_filter_for_selected_as(
                                &col,
                                self.hampel_window.max(1),
                                self.hampel_sigma,
                                self.hampel_strategy.clone(),
                                out_col,
                            ) {
                                Ok(()) => Self::finalize_success(model, "Hampel filter applied"),
                                Err(err) => Self::set_action_error(model, err),
                            }
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "Hampel filter");
                });
            });
        self.show_hampel_window = open && !close_clicked;
    }

    fn show_hampel_drop_confirmation(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        let Some(pending) = self.pending_hampel_drop.clone() else {
            return;
        };
        let mut confirm = false;
        let mut cancel = false;
        egui::Window::new("Confirm Hampel row deletion")
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.heading(format!(
                    "Remove {} outlier row(s) from the complete experiment?",
                    pending.rows_to_drop
                ));
                ui.label(format!(
                    "Experiment: {} | source column: {}",
                    if pending.experiment_id.is_empty() {
                        "(unnamed)"
                    } else {
                        &pending.experiment_id
                    },
                    pending.column
                ));
                ui.label(format!(
                    "Hampel settings: window {}, sigma {}",
                    pending.window, pending.sigma
                ));
                ui.colored_label(
                    egui::Color32::YELLOW,
                    "Every removed row disappears from time, temperature, mass, and all other columns. Undo is available.",
                );
                ui.horizontal(|ui| {
                    let button_text = if pending.rows_to_drop == 0 {
                        "Apply (no rows will be removed)"
                    } else {
                        "Delete rows and Apply"
                    };
                    if ui.button(button_text).clicked() {
                        confirm = true;
                    }
                    if ui.button("Cancel").clicked() {
                        cancel = true;
                    }
                });
            });

        if cancel {
            self.pending_hampel_drop = None;
        }
        if confirm {
            self.pending_hampel_drop = None;
            if model.series.data_revision() != pending.data_revision {
                Self::set_action_error(
                    model,
                    TGAGUIError::BindingError(
                        "Data changed while confirmation was open; run Hampel again".into(),
                    ),
                );
                return;
            }
            match model.hampel_filter_for_experiment_as(
                &pending.experiment_id,
                &pending.column,
                pending.window,
                pending.sigma,
                HampelStrategy::Drop,
                pending.output_column.as_deref(),
            ) {
                Ok(()) => Self::finalize_success(
                    model,
                    &format!(
                        "Hampel removed {} row(s) across the experiment",
                        pending.rows_to_drop
                    ),
                ),
                Err(error) => Self::set_action_error(model, error),
            }
        }
    }

    fn show_sg_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_sg_window {
            return;
        }

        let mut open = self.show_sg_window;
        let mut close_clicked = false;
        egui::Window::new("Savitzky Golay")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Local polynomial smoothing (or derivative estimation) with the Savitzky-Golay method. Apply reads the selected column and numeric settings; a different output name creates a new column, while the source name replaces it.");
                ui.add_space(4.0);
                match Self::columns_for_selected(model) {
                    Ok(columns) => {
                        let default_col = model.this_is_y().ok();
                        Self::selected_column_ui(
                            ui,
                            "Column",
                            "sg_filter_column_combo",
                            &mut self.sg_col,
                            &columns,
                            default_col.as_deref(),
                        );
                    }
                    Err(err) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(err));
                    }
                }

                ui.horizontal(|ui| {
                    let label = ui.label("Window size").on_hover_text(
                        "Number of samples in each local polynomial fit; approximate span in X units is shown below.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.sg_window).speed(1.0));
                    value.labelled_by(label.id);
                });
                self.show_window_duration(ui, model, self.sg_window);
                ui.horizontal(|ui| {
                    let label = ui.label("Polynomial order").on_hover_text(
                        "Degree of the polynomial fitted inside each SG window; must be lower than the window size.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.sg_poly_order).speed(1.0));
                    value.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Derivative order").on_hover_text(
                        "Zero smooths the signal; a positive value estimates that derivative and does not rebind the source role.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.sg_deriv).speed(1.0));
                    value.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("X step").on_hover_text(
                        "Sample spacing used to scale a derivative. Use the same unit as the selected curve's X column.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.sg_delta).speed(0.1));
                    value.labelled_by(label.id);
                });

                ui.horizontal(|ui| {
                    let label = ui.label("Output column (optional)");
                    let input = ui.text_edit_singleline(&mut self.sg_out_col);
                    input.labelled_by(label.id);
                });

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Requires a source column and window, polynomial order, derivative order and time step. A different output name creates a column; using the source name edits it in place.").clicked() {
                        let Some(col) = self.sg_col.clone().or_else(|| model.this_is_y().ok())
                        else {
                            let _ = model.push_message("Select a column first.");
                            return;
                        };
                        let out_col = if self.sg_out_col.trim().is_empty() {
                            None
                        } else {
                            Some(self.sg_out_col.trim())
                        };

                        match model.sg_filter_column_for_selected_as(
                            &col,
                            self.sg_window.max(1),
                            self.sg_poly_order,
                            self.sg_deriv,
                            self.sg_delta,
                            out_col,
                        ) {
                            Ok(()) => Self::finalize_success(model, "Savitzky Golay applied"),
                            Err(err) => Self::set_action_error(model, err),
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "Savitzky Golay");
                });
            });
        self.show_sg_window = open && !close_clicked;
    }

    fn show_rolling_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_rolling_window {
            return;
        }

        let mut open = self.show_rolling_window;
        let mut close_clicked = false;
        egui::Window::new("rolling mean")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Sliding-window arithmetic mean for reducing short-scale fluctuations. The default mode smooths one signal; synchronized mode gives selected signals one shared valid-row mask.");
                ui.add_space(4.0);
                ui.checkbox(
                    &mut self.rolling_synchronized_group,
                    "Synchronized group (shared valid rows)",
                )
                .on_hover_text(
                    "Smooth several signals together. A row is used only when the selected X and every selected signal are finite; all outputs then have identical valid rows.",
                );

                let selected_x = model.this_is_x().ok();
                let selected_experiment = model.get_experiment_by_selected_curve().ok();
                let group_candidates = match (&selected_x, &selected_experiment) {
                    (Some(x), Some(id)) => {
                        let mut candidates = Vec::new();
                        for curve in model
                            .plots
                            .iter()
                            .filter(|curve| curve.experiment_id == *id && curve.x_name == *x)
                        {
                            if !candidates.contains(&curve.y_name) {
                                candidates.push(curve.y_name.clone());
                            }
                        }
                        candidates
                    }
                    _ => Vec::new(),
                };

                if self.rolling_synchronized_group {
                    if group_candidates.is_empty() {
                        ui.colored_label(
                            egui::Color32::YELLOW,
                            "Select a plotted curve first. Only curves from the same experiment and sharing its X grid can be grouped.",
                        );
                    } else {
                        self.rolling_group_columns
                            .retain(|column| group_candidates.contains(column));
                        if self.rolling_group_columns.is_empty()
                            && let Some(default_y) = model.this_is_y().ok()
                            && group_candidates.contains(&default_y)
                        {
                            self.rolling_group_columns.push(default_y);
                        }
                        ui.label(format!(
                            "Shared X: {}",
                            selected_x.as_deref().unwrap_or("<none>")
                        ));
                        ui.label("Signals on this plotted X grid:");
                        for column in &group_candidates {
                            let mut checked = self.rolling_group_columns.contains(column);
                            ui.push_id(("rolling_group_signal", column), |ui| {
                                if ui.checkbox(&mut checked, column).changed() {
                                    if checked {
                                        self.rolling_group_columns.push(column.clone());
                                    } else {
                                        self.rolling_group_columns
                                            .retain(|selected| selected != column);
                                    }
                                }
                            });
                            if checked {
                                let output = self
                                    .rolling_group_out_columns
                                    .entry(column.clone())
                                    .or_default();
                                ui.horizontal(|ui| {
                                    let label = ui.label(format!("Output for {column}"));
                                    ui.text_edit_singleline(output).labelled_by(label.id);
                                });
                            }
                        }
                        ui.checkbox(
                            &mut self.rolling_group_smooth_x,
                            "Also create an averaged X column",
                        )
                        .on_hover_text(
                            "Creates a new X column using the same window and common mask, then makes it the experiment's active time binding. The source X stays unchanged.",
                        );
                        if self.rolling_group_smooth_x {
                            ui.horizontal(|ui| {
                                let label = ui.label("Averaged X output");
                                ui.text_edit_singleline(&mut self.rolling_group_out_x)
                                    .labelled_by(label.id);
                            });
                        }
                        ui.label("Any missing value in a selected signal excludes that row from every grouped output window. Source columns are preserved unless you explicitly enter a source name as its output.");
                    }
                } else {
                    match Self::columns_for_selected(model) {
                        Ok(columns) => {
                            let default_col = model.this_is_y().ok();
                            Self::selected_column_ui(
                                ui,
                                "Column",
                                "rolling_mean_column_combo",
                                &mut self.rolling_col,
                                &columns,
                                default_col.as_deref(),
                            );
                        }
                        Err(err) => {
                            ui.colored_label(egui::Color32::RED, Self::error_text(err));
                        }
                    }
                }

                ui.horizontal(|ui| {
                    let label = ui.label("Window size").on_hover_text(
                        "Number of samples in the moving-average window; approximate span in X units is shown below.",
                    );
                    let value = ui.add(egui::DragValue::new(&mut self.rolling_window).speed(1.0));
                    value.labelled_by(label.id);
                });
                self.show_window_duration(ui, model, self.rolling_window);

                if !self.rolling_synchronized_group {
                    ui.horizontal(|ui| {
                        let label = ui.label("Output column (optional)");
                        let input = ui.text_edit_singleline(&mut self.rolling_out_col);
                        input.labelled_by(label.id);
                    });
                }

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Uses the selected window. Single mode processes one signal. Synchronized mode processes every checked signal atomically with one complete-case mask; it creates one output per signal and optionally a new active averaged X column.").clicked() {
                        let result = if self.rolling_synchronized_group {
                            let Some(x_column) = selected_x.as_deref() else {
                                let _ = model.push_message("Select a plotted curve to choose the shared X grid.");
                                return;
                            };
                            if self.rolling_group_columns.is_empty() {
                                let _ = model.push_message("Select at least one signal for synchronized rolling mean.");
                                return;
                            }
                            let columns = self.rolling_group_columns.iter().map(String::as_str).collect::<Vec<_>>();
                            let outputs = self.rolling_group_columns.iter().map(|column| {
                                self.rolling_group_out_columns
                                    .get(column)
                                    .map(|name| name.trim())
                                    .filter(|name| !name.is_empty())
                            }).collect::<Vec<_>>();
                            let output_x = self.rolling_group_smooth_x.then_some(self.rolling_group_out_x.trim());
                            model.synchronized_rolling_mean_for_selected_as(
                                x_column,
                                &columns,
                                &outputs,
                                self.rolling_window.max(1),
                                output_x,
                            )
                        } else {
                            let Some(col) = self.rolling_col.clone().or_else(|| model.this_is_y().ok())
                            else {
                                let _ = model.push_message("Select a column first.");
                                return;
                            };
                            let out_col = if self.rolling_out_col.trim().is_empty() {
                                None
                            } else {
                                Some(self.rolling_out_col.trim())
                            };
                            model.rolling_mean_for_selected_as(
                                &col,
                                self.rolling_window.max(1),
                                out_col,
                            )
                        };
                        match result {
                            Ok(()) => Self::finalize_success(model, "Rolling mean applied"),
                            Err(err) => Self::set_action_error(model, err),
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "Rolling mean");
                });
            });
        self.show_rolling_window = open && !close_clicked;
    }

    fn show_lowess_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_lowess_window {
            return;
        }

        let mut open = self.show_lowess_window;
        let mut close_clicked = false;
        egui::Window::new("LOWESS")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("LOWESS fits local weighted regressions against the chosen X column. Blank output names create fresh columns; entering the source name explicitly replaces that source.");
                ui.add_space(4.0);
                match Self::columns_for_selected(model) {
                    Ok(columns) => {
                        if columns.is_empty() {
                            ui.label("No columns available for selected curve.");
                            return;
                        }

                        let default_col = model.this_is_x().ok();
                        Self::selected_column_ui(
                            ui,
                            "Time column",
                            "lowess_time_col_combo",
                            &mut self.lowess_time_col,
                            &columns,
                            default_col.as_deref(),
                        );

                        self.lowess_selected_cols
                            .retain(|c| columns.iter().any(|x| x == c));
                        self.lowess_out_cols
                            .retain(|k, _| columns.iter().any(|x| x == k));

                        ui.separator();
                        ui.label("Columns to smooth");

                        let selected_time = self.lowess_time_col.clone();
                        for col in columns.iter() {
                            if Some(col.as_str()) == selected_time.as_deref() {
                                continue;
                            }

                            let mut checked = self.lowess_selected_cols.iter().any(|c| c == col);
                            if ui.checkbox(&mut checked, col).changed() {
                                if checked {
                                    if !self.lowess_selected_cols.iter().any(|c| c == col) {
                                        self.lowess_selected_cols.push(col.clone());
                                    }
                                } else {
                                    self.lowess_selected_cols.retain(|c| c != col);
                                }
                            }

                            if checked {
                                let out_name = self
                                    .lowess_out_cols
                                    .entry(col.clone())
                                    .or_insert_with(String::new);
                                ui.horizontal(|ui| {
                                    let label = ui.label(format!("Output for {} (blank: auto-name)", col));
                                    let input = ui.text_edit_singleline(out_name);
                                    let _ = input.labelled_by(label.id);
                                });
                            }
                        }
                    }
                    Err(err) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(err));
                        return;
                    }
                }

                ui.separator();
                ui.horizontal(|ui| {
                    let label = ui.label("Fraction").on_hover_text(
                        "Fraction of samples used in each local LOWESS fit; valid range is greater than 0 and at most 1.",
                    );
                    let input = ui.add(egui::DragValue::new(&mut self.lowess_fraction).speed(0.01));
                    let _ = input.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Iterations").on_hover_text(
                        "Number of robust reweighting passes used by LOWESS.",
                    );
                    let input =
                        ui.add(egui::DragValue::new(&mut self.lowess_iterations).speed(1.0));
                    let _ = input.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Delta").on_hover_text(
                        "LOWESS evaluation shortcut in the selected X units; zero disables the shortcut.",
                    );
                    let input = ui.add(egui::DragValue::new(&mut self.lowess_delta).speed(0.001));
                    let _ = input.labelled_by(label.id);
                });
                ui.checkbox(&mut self.lowess_parallel, "parallel");

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Requires an X column, at least one Y column, and fraction/iteration/delta settings. Blank outputs create fresh columns; entering a source name explicitly edits it in place. Every result is plotted against the selected LOWESS X.").clicked() {
                        let experiment_id = match model.get_experiment_by_selected_curve() {
                            Ok(id) => id,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let columns = match model.list_of_columns(&experiment_id) {
                            Ok(columns) => columns,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let Some(time_col) = self.lowess_time_col.clone() else {
                            let _ = model.push_message("Select time_col first.");
                            return;
                        };
                        if self.lowess_selected_cols.is_empty() {
                            let _ = model.push_message("Select at least one column to smooth.");
                            return;
                        }

                        let mut source_cols = self.lowess_selected_cols.clone();
                        source_cols.retain(|c| c != &time_col);
                        if source_cols.is_empty() {
                            let _ = model
                                .push_message("Selected columns cannot contain only time_col.");
                            return;
                        }

                        let mut out_names_owned = Vec::with_capacity(source_cols.len());
                        for col in &source_cols {
                            let requested = self.lowess_out_cols.get(col).map(String::as_str).unwrap_or("");
                            match resolve_lowess_output_name(&columns, col, requested) {
                                Ok(name) => out_names_owned.push(name),
                                Err(message) => {
                                    let _ = model.push_message(&message);
                                    return;
                                }
                            }
                        }
                        let unique_outputs = out_names_owned.iter().collect::<std::collections::HashSet<_>>();
                        if unique_outputs.len() != out_names_owned.len() {
                            let _ = model.push_message("Each LOWESS output must have a distinct column name.");
                            return;
                        }

                        let col_refs: Vec<&str> = source_cols.iter().map(String::as_str).collect();
                        let out_refs: Vec<Option<&str>> = out_names_owned.iter().map(|name| Some(name.as_str())).collect();

                        let cfg = LowessConfig {
                            fraction: self.lowess_fraction,
                            iterations: self.lowess_iterations,
                            delta: self.lowess_delta,
                            parallel: self.lowess_parallel,
                            ..LowessConfig::default()
                        };

                        match model.lowess_smooth_columns_for_selected_as(
                            &time_col, &col_refs, &out_refs, cfg,
                        ) {
                            Ok(()) => Self::finalize_success(model, "LOWESS smoothing applied"),
                            Err(err) => Self::set_action_error(model, err),
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "LOWESS");
                });
            });
        self.show_lowess_window = open && !close_clicked;
    }

    fn show_splines_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_splines_window {
            return;
        }

        let mut open = self.show_splines_window;
        let mut close_clicked = false;
        egui::Window::new("Splines")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Resamples the selected curve onto a new time grid using linear, cosine or Bezier interpolation. Blank names generate fresh columns. Existing columns, including the source X/Y, are never overwritten.");
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    let label = ui.label("New time column (blank: auto-name)");
                    let input = ui.text_edit_singleline(&mut self.splines_new_time_col);
                    let _ = input.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Number of points").on_hover_text(
                        "Number of samples in the new resampled X/Y pair; source columns remain unchanged.",
                    );
                    let input =
                        ui.add(egui::DragValue::new(&mut self.splines_n_points).speed(10.0));
                    let _ = input.labelled_by(label.id);
                });

                let kind_text = match self.splines_kind {
                    SplineKindChoice::Linear => "Linear",
                    SplineKindChoice::Cosine => "Cosine",
                    SplineKindChoice::Bezier => "Bezier",
                };

                egui::ComboBox::from_id_salt("splines_kind_combo")
                    .selected_text(kind_text)
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut self.splines_kind,
                            SplineKindChoice::Linear,
                            "Linear",
                        );
                        ui.selectable_value(
                            &mut self.splines_kind,
                            SplineKindChoice::Cosine,
                            "Cosine",
                        );
                        ui.selectable_value(
                            &mut self.splines_kind,
                            SplineKindChoice::Bezier,
                            "Bezier",
                        );
                    })
                    .response
                    .accessible_name("Spline type");

                if self.splines_kind == SplineKindChoice::Bezier {
                    ui.horizontal(|ui| {
                        let label = ui.label("Bezier tension").on_hover_text(
                            "Controls the curvature of the Bezier interpolation; used only for the Bezier spline type.",
                        );
                        let input = ui.add(
                            egui::DragValue::new(&mut self.splines_bezier_tension).speed(0.05),
                        );
                        let _ = input.labelled_by(label.id);
                    });
                }

                ui.horizontal(|ui| {
                    let label = ui.label("Output Y column (blank: auto-name)");
                    let input = ui.text_edit_singleline(&mut self.splines_out_col);
                    let _ = input.labelled_by(label.id);
                });

                let preview_experiment = model.get_experiment_by_selected_curve().ok();
                let preview_x = model.this_is_x().ok();
                let preview_y = model.this_is_y().ok();
                if let (Some(experiment_id), Some(source_x), Some(source_y)) =
                    (preview_experiment, preview_x, preview_y)
                {
                    let columns = model.list_of_columns(&experiment_id).unwrap_or_default();
                    let new_x = fresh_or_validate_name(
                        &columns,
                        &self.splines_new_time_col,
                        "t_spline",
                    );
                    let new_y = fresh_or_validate_name(
                        &columns,
                        &self.splines_out_col,
                        &format!("spline_{source_y}"),
                    );
                    ui.group(|ui| {
                        ui.label(format!(
                            "Action preview: resample [{source_y}] from '{source_x}' to {} points for experiment '{experiment_id}'.",
                            self.splines_n_points.max(2)
                        ));
                        match (new_x, new_y) {
                            (Ok(new_x), Ok(new_y)) if new_x != new_y => {
                                ui.small(format!(
                                    "Creates fresh X/Y columns '{new_x}' and '{new_y}'; source columns and bindings remain unchanged."
                                ));
                            }
                            _ => {
                                ui.colored_label(
                                    egui::Color32::YELLOW,
                                    "Choose distinct, unused output names before applying.",
                                );
                            }
                        }
                    });
                }

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Uses the selected curve's X/Y. Blank names create fresh columns; existing columns cannot be overwritten. Creates a resampled X/Y pair and retains the source data.").clicked() {
                        let experiment_id = match model.get_experiment_by_selected_curve() {
                            Ok(id) => id,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let columns = match model.list_of_columns(&experiment_id) {
                            Ok(columns) => columns,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let source_y = match model.this_is_y() {
                            Ok(column) => column,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let new_time_col = match fresh_or_validate_name(
                            &columns,
                            &self.splines_new_time_col,
                            "t_spline",
                        ) {
                            Ok(name) => name,
                            Err(message) => {
                                let _ = model.push_message(&message);
                                return;
                            }
                        };
                        let out_col = match fresh_or_validate_name(
                            &columns,
                            &self.splines_out_col,
                            &format!("spline_{source_y}"),
                        ) {
                            Ok(name) => name,
                            Err(message) => {
                                let _ = model.push_message(&message);
                                return;
                            }
                        };
                        if out_col == new_time_col {
                            let _ = model.push_message("The new X and Y columns must have different names.");
                            return;
                        }

                        let kind = match self.splines_kind {
                            SplineKindChoice::Linear => SplineKind::Linear,
                            SplineKindChoice::Cosine => SplineKind::Cosine,
                            SplineKindChoice::Bezier => {
                                SplineKind::Bezier(self.splines_bezier_tension)
                            }
                        };

                        match model.splines_for_selected_as(
                            &new_time_col,
                            self.splines_n_points.max(2),
                            kind,
                            Some(&out_col),
                        ) {
                            Ok(()) => Self::finalize_success(model, "Spline resampling applied"),
                            Err(err) => Self::set_action_error(model, err),
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "Splines");
                });
            });
        self.show_splines_window = open && !close_clicked;
    }

    fn show_lsq_splines_window(&mut self, ctx: &egui::Context, model: &mut PlotModel) {
        if !self.show_sql_splines_window {
            return;
        }

        let mut open = self.show_sql_splines_window;
        let mut close_clicked = false;
        egui::Window::new("LSQ Splines")
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Fits least-squares B-splines to selected signals and resamples them onto one shared time grid. Only selected signals are rebound as active schema roles; all source columns remain unchanged.");
                let experiment_id = match model.get_experiment_by_selected_curve() {
                    Ok(id) => id,
                    Err(error) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(error));
                        return;
                    }
                };
                let columns = match model.list_of_columns(&experiment_id) {
                    Ok(columns) => columns,
                    Err(error) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(error));
                        return;
                    }
                };
                let experiment = match model.series.get_experiment_by_id(&experiment_id) {
                    Ok(experiment) => experiment,
                    Err(error) => {
                        ui.colored_label(egui::Color32::RED, Self::error_text(error.into()));
                        return;
                    }
                };
                let time_columns = columns
                    .iter()
                    .filter(|column| {
                        experiment
                            .dataset
                            .schema
                            .columns
                            .get(*column)
                            .map(|metadata| {
                                matches!(metadata.unit, Unit::Second | Unit::Minute | Unit::Hour)
                            })
                            .unwrap_or(false)
                    })
                    .cloned()
                    .collect::<Vec<_>>();
                if time_columns.is_empty() {
                    ui.colored_label(
                        egui::Color32::YELLOW,
                        "No column with a time unit is available. Bind a time column before LSQ resampling.",
                    );
                    return;
                }
                let default_time = model.this_is_x().ok();
                let default_signal = model.this_is_y().ok();
                if self.sql_splines_experiment_id.as_deref() != Some(&experiment_id) {
                    self.sql_splines_experiment_id = Some(experiment_id.clone());
                    self.sql_splines_time_col = default_time.clone();
                    self.sql_splines_selected_cols = default_signal
                        .filter(|column| Some(column.as_str()) != default_time.as_deref())
                        .into_iter()
                        .collect();
                    self.sql_splines_out_cols.clear();
                }

                Self::selected_column_ui(
                    ui,
                    "Time / X column",
                    "lsq_spline_time_column_combo",
                    &mut self.sql_splines_time_col,
                    &time_columns,
                    default_time.as_deref(),
                );
                self.sql_splines_selected_cols.retain(|column| {
                    columns.contains(column) && !time_columns.contains(column)
                });
                self.sql_splines_out_cols
                    .retain(|column, _| columns.contains(column));
                ui.label("Signal columns to resample");
                egui::ScrollArea::vertical()
                    .id_salt("lsq_spline_signal_columns")
                    .max_height(200.0)
                    .show(ui, |ui| {
                        for column in &columns {
                            if time_columns.contains(column) {
                                continue;
                            }
                            let mut selected = self.sql_splines_selected_cols.contains(column);
                            if ui.checkbox(&mut selected, column).changed() {
                                if selected {
                                    if !self.sql_splines_selected_cols.contains(column) {
                                        self.sql_splines_selected_cols.push(column.clone());
                                    }
                                } else {
                                    self.sql_splines_selected_cols
                                        .retain(|selected_column| selected_column != column);
                                }
                            }
                        }
                        for column in self.sql_splines_selected_cols.clone() {
                            let output_name = self
                                .sql_splines_out_cols
                                .entry(column.clone())
                                .or_default();
                            ui.horizontal(|ui| {
                                let label =
                                    ui.label(format!("Output for {column} (blank: auto-name)"));
                                let input = ui.text_edit_singleline(output_name);
                                let _ = input.labelled_by(label.id);
                            });
                        }
                    });
                ui.horizontal(|ui| {
                    let label = ui.label("New time column (blank: auto-name)");
                    let input = ui.text_edit_singleline(&mut self.sql_splines_new_time_col);
                    let _ = input.labelled_by(label.id);
                });
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    let label = ui.label("Degree").on_hover_text(
                        "Polynomial degree of the least-squares B-spline model.",
                    );
                    let input =
                        ui.add(egui::DragValue::new(&mut self.sql_splines_degree).speed(1.0));
                    let _ = input.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Number of points").on_hover_text(
                        "Number of samples in the shared new grid for all selected signals.",
                    );
                    let input =
                        ui.add(egui::DragValue::new(&mut self.sql_splines_n_points).speed(10.0));
                    let _ = input.labelled_by(label.id);
                });
                ui.horizontal(|ui| {
                    let label = ui.label("Internal knots").on_hover_text(
                        "Number of interior B-spline knots. The approximate spacing in X units is shown below.",
                    );
                    let input = ui.add(
                        egui::DragValue::new(&mut self.sq_splines_n_internal_knots).speed(10.0),
                    );
                    let _ = input.labelled_by(label.id);
                });
                if let Some((_, unit, span)) = self.time_grid_summary(model) {
                    if self.sq_splines_n_internal_knots == 0 {
                        ui.small("No internal knots; knot spacing is not applicable.");
                    } else {
                        let spacing = span / (self.sq_splines_n_internal_knots + 1) as f64;
                        ui.small(format!(
                            "Plot-based estimate of internal-knot spacing: {spacing:.6} {unit}. Downsampling may affect the displayed time range."
                        ));
                    }
                } else {
                    ui.small("Knot spacing unavailable: select a curve with a bound time unit and at least two distinct time points.");
                }

                let selected_signals = self
                    .sql_splines_selected_cols
                    .iter()
                    .map(String::as_str)
                    .collect::<Vec<_>>();
                ui.group(|ui| {
                    ui.label(format!(
                        "Action preview: resample [{}] from '{}' to {} points for experiment '{}'.",
                        if selected_signals.is_empty() {
                            "no signals selected".to_string()
                        } else {
                            selected_signals.join(", ")
                        },
                        self.sql_splines_time_col.as_deref().unwrap_or("no X selected"),
                        self.sql_splines_n_points,
                        experiment_id
                    ));
                    ui.small("Creates a fresh time grid and output columns. Source values stay in the frame; only selected signal bindings move to their results.");
                });

                ui.horizontal(|ui| {
                    if ui.button("Apply").on_hover_text("Requires a time/X column and at least one signal column. All selected signals are fitted against the same X and sampled on one shared new time grid. Blank names create fresh columns; existing columns cannot be overwritten. Only selected schema roles are rebound; source data remains available.").clicked() {
                        let columns = match model.list_of_columns(&experiment_id) {
                            Ok(columns) => columns,
                            Err(error) => {
                                Self::set_action_error(model, error);
                                return;
                            }
                        };
                        let Some(time_col) = self.sql_splines_time_col.as_deref() else {
                            let _ = model.push_message("Select a time/X column first.");
                            return;
                        };
                        if self.sql_splines_selected_cols.is_empty() {
                            let _ = model.push_message("Select at least one signal column to resample.");
                            return;
                        }

                        let new_time_col = match fresh_or_validate_name(
                            &columns,
                            &self.sql_splines_new_time_col,
                            "t_lsq_spline",
                        ) {
                            Ok(name) => name,
                            Err(message) => {
                                let _ = model.push_message(&message);
                                return;
                            }
                        };
                        let mut output_names = Vec::with_capacity(self.sql_splines_selected_cols.len());
                        for source in &self.sql_splines_selected_cols {
                            let requested = self
                                .sql_splines_out_cols
                                .get(source)
                                .map(String::as_str)
                                .unwrap_or("");
                            match fresh_or_validate_name(
                                &columns,
                                requested,
                                &format!("lsq_spline_{source}"),
                            ) {
                                Ok(name) => output_names.push(name),
                                Err(message) => {
                                    let _ = model.push_message(&message);
                                    return;
                                }
                            }
                        }
                        let mut all_output_names = vec![new_time_col.clone()];
                        all_output_names.extend(output_names.iter().cloned());
                        if let Err(message) = ensure_unique_output_names(&all_output_names) {
                            let _ = model.push_message(&message);
                            return;
                        }

                        let source_refs = self
                            .sql_splines_selected_cols
                            .iter()
                            .map(String::as_str)
                            .collect::<Vec<_>>();
                        let output_refs = output_names
                            .iter()
                            .map(|name| Some(name.as_str()))
                            .collect::<Vec<_>>();

                        match model.lsq_spline_resample_columns_as(
                            time_col,
                            &new_time_col,
                            &source_refs,
                            &output_refs,
                            self.sql_splines_n_points.max(2),
                            self.sql_splines_degree,
                            self.sq_splines_n_internal_knots,
                        ) {
                            Ok(()) => {
                                Self::finalize_success(model, "LSQ Spline resampling applied")
                            }
                            Err(err) => Self::set_action_error(model, err),
                        }
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                    contextual_help_link(ui, "LSQ Splines");
                });
            });
        self.show_sql_splines_window = open && !close_clicked;
    }
}

#[cfg(test)]
mod tests {
    use super::{HampelStrategy, Mathematics};
    use crate::Kinetics::experimental_kinetics::experiment_series_main::{
        ExperimentMeta, ExperimentThermalMode,
    };
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::Unit;
    use crate::Kinetics::experimental_kinetics::testing_mod::VirtualTGA;
    use crate::gui::experimental_kinetics_gui::{
        gui_test::load_model_with_two_curves, model::PlotModel,
    };
    use egui_kittest::{Harness, kittest::Queryable};
    use polars::prelude::{IntoLazy, NamedFrom, Series};

    #[test]
    fn failed_filter_graph_refresh_preserves_existing_curves() {
        let mut model = load_model_with_two_curves();
        let original_len = model.plots.len();
        let unaffected_y = model.plots[1].y_name.clone();
        model.select_curve(0);
        model.settings.set_n_points(Some(0));
        let mut probe = model.clone();
        assert!(probe.create_points_for_selected_curve().is_err());

        Mathematics::finalize_success(&mut model, "operation succeeded");

        assert_eq!(model.plots.len(), original_len);
        assert_eq!(model.plots[1].y_name, unaffected_y);
        assert!(model.message.contains("existing curves were preserved"));
    }

    #[test]
    fn hampel_close_button_clears_window_open_state() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        let mut math = Mathematics::new();
        math.show_hampel_window = true;
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| state.math.show_windows(ui.ctx(), &mut state.model),
            State {
                model: PlotModel::new(),
                math,
            },
        );
        harness.run();
        harness.get_by_label("Close").click();
        harness.run();
        assert!(!harness.state().math.show_hampel_window);
    }

    #[test]
    fn hampel_drop_requires_confirmation_and_rebuilds_all_experiment_curves() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        let time: Vec<f64> = (0..31).map(f64::from).collect();
        let mut mass: Vec<f64> = time.iter().map(|t| 100.0 - 0.2 * t).collect();
        mass[15] += 50.0;
        let synthetic = VirtualTGA {
            temperature: time.iter().map(|t| 300.0 + 2.0 * t).collect(),
            mass,
            time,
        };
        let mut model = PlotModel::new();
        model
            .series
            .create_from_synthetic_data(
                &synthetic,
                ExperimentMeta {
                    id: "hampel_drop_gui".into(),
                    thermal_mode: ExperimentThermalMode::NonIsothermal,
                    ..ExperimentMeta::default()
                },
            )
            .unwrap();
        model.set_x("hampel_drop_gui", "time").unwrap();
        model.set_y("hampel_drop_gui", "mass").unwrap();
        model.create_points_for_curve("hampel_drop_gui").unwrap();
        model.set_y("hampel_drop_gui", "temperature").unwrap();
        model.create_points_for_curve("hampel_drop_gui").unwrap();
        model.select_curve(0);

        let mut math = Mathematics::new();
        math.show_hampel_window = true;
        math.hampel_col = Some("mass".into());
        math.hampel_window = 11;
        math.hampel_sigma = 3.0;
        math.hampel_strategy = crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::HampelStrategy::Drop;
        math.hampel_out_col = "hampel_mass".into();
        let state = State { model, math };
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| state.math.show_windows(ui.ctx(), &mut state.model),
            state,
        );

        harness.run();
        let original_height = harness
            .state()
            .model
            .series
            .get_experiment_by_id("hampel_drop_gui")
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap()
            .height();
        harness.get_by_label("Apply").click();
        harness.run();
        assert_eq!(
            harness
                .state()
                .model
                .series
                .get_experiment_by_id("hampel_drop_gui")
                .unwrap()
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .height(),
            original_height,
            "preflight must not mutate rows before explicit confirmation"
        );
        let _confirmation_button = harness.get_by_label("Delete rows and Apply");
        harness.get_by_label("Cancel").click();
        harness.run();
        assert!(harness.state().math.pending_hampel_drop.is_none());
        assert_eq!(
            harness
                .state()
                .model
                .series
                .get_experiment_by_id("hampel_drop_gui")
                .unwrap()
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .height(),
            original_height
        );

        harness.state_mut().math.show_hampel_window = true;
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        harness.get_by_label("Delete rows and Apply").click();
        harness.run();

        let state = harness.state();
        let experiment = state
            .model
            .series
            .get_experiment_by_id("hampel_drop_gui")
            .unwrap();
        let frame = experiment.dataset.frame.clone().collect().unwrap();
        assert_eq!(frame.height(), original_height - 1);
        assert_eq!(frame.column("time").unwrap().len(), frame.height());
        assert_eq!(frame.column("temperature").unwrap().len(), frame.height());
        assert_eq!(frame.column("mass").unwrap().len(), frame.height());
        assert_eq!(frame.column("hampel_mass").unwrap().len(), frame.height());
        assert!(
            state.model.plots.iter().any(|curve| {
                curve.experiment_id == "hampel_drop_gui" && curve.y_name == "mass"
            })
        );
        assert!(state.model.plots.iter().any(|curve| {
            curve.experiment_id == "hampel_drop_gui" && curve.y_name == "temperature"
        }));
        assert!(state.model.message.contains("removed 1 row"));
    }

    #[test]
    fn gui_filter_chain_handles_null_gaps_through_rolling_hampel_lowess_and_lsq() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        const ID: &str = "null_filter_chain";
        let time = (0..120).map(|index| index as f64 * 0.1).collect::<Vec<_>>();
        let mass = time
            .iter()
            .map(|time| 12.0 * (-0.15 * time).exp())
            .collect::<Vec<_>>();
        let temperature = time
            .iter()
            .map(|time| 300.0 + 2.0 * time)
            .collect::<Vec<_>>();
        let mut model = PlotModel::new();
        model
            .series
            .create_from_synthetic_data(
                &VirtualTGA {
                    time: time.clone(),
                    mass,
                    temperature,
                },
                ExperimentMeta {
                    id: ID.into(),
                    thermal_mode: ExperimentThermalMode::NonIsothermal,
                    ..ExperimentMeta::default()
                },
            )
            .unwrap();
        model.series.bind_time(ID, "time", Unit::Second).unwrap();
        model.series.bind_mass(ID, "mass", Unit::Milligram).unwrap();
        model
            .series
            .bind_temperature(ID, "temperature", Unit::Kelvin)
            .unwrap();
        model
            .series
            .mutate_by_id(ID, |experiment| {
                let mut frame = experiment.dataset.frame.clone().collect().unwrap();
                let mut values = frame
                    .column("mass")
                    .unwrap()
                    .f64()
                    .unwrap()
                    .iter()
                    .collect::<Vec<_>>();
                values[48..56].fill(None);
                frame
                    .with_column(Series::new("mass".into(), values).into())
                    .unwrap();
                experiment.dataset.frame = frame.lazy();
            })
            .unwrap();
        model.set_x(ID, "time").unwrap();
        model.set_y(ID, "mass").unwrap();
        model.create_points_for_curve(ID).unwrap();
        model.select_curve(0);
        assert_eq!(model.plots[0].point_segments().len(), 2);

        let source_before = model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let source_time = source_before
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        let source_mass = source_before
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        let source_temperature = source_before
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();

        let mut math = Mathematics::new();
        math.show_rolling_window = true;
        math.rolling_col = Some("mass".into());
        math.rolling_window = 7;
        math.rolling_out_col = "rolling_mass".into();
        let state = State { model, math };
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| state.math.show_windows(ui.ctx(), &mut state.model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        let frame = harness
            .state()
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        assert!(frame.column("rolling_mass").unwrap().null_count() > 8);
        assert_eq!(
            frame
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_mass
        );
        assert!(harness.state().model.plots.iter().any(|curve| {
            curve.experiment_id == ID
                && curve.y_name == "rolling_mass"
                && curve.point_segments().len() >= 2
        }));

        {
            let math = &mut harness.state_mut().math;
            math.show_rolling_window = false;
            math.show_hampel_window = true;
            math.hampel_col = Some("rolling_mass".into());
            math.hampel_window = 5;
            math.hampel_sigma = 3.0;
            math.hampel_strategy = HampelStrategy::ReplaceWithMedian;
            math.hampel_out_col = "hampel_rolling_mass".into();
        }
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        let frame = harness
            .state()
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let rolling_mass = frame
            .column("rolling_mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        let hampel_mass = frame
            .column("hampel_rolling_mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        assert_eq!(
            rolling_mass.iter().map(Option::is_some).collect::<Vec<_>>(),
            hampel_mass.iter().map(Option::is_some).collect::<Vec<_>>(),
            "Hampel must preserve null locations"
        );
        assert_eq!(
            frame
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_mass
        );
        assert!(harness.state().model.plots.iter().any(|curve| {
            curve.experiment_id == ID
                && curve.y_name == "hampel_rolling_mass"
                && curve.x_name == "time"
                && curve.point_segments().len() >= 2
        }));

        {
            let math = &mut harness.state_mut().math;
            math.show_hampel_window = false;
            math.show_lowess_window = true;
            math.lowess_time_col = Some("time".into());
            math.lowess_selected_cols = vec!["rolling_mass".into()];
            math.lowess_out_cols
                .insert("rolling_mass".into(), "lowess_rolling_mass".into());
            math.lowess_fraction = 0.3;
            math.lowess_iterations = 2;
            math.lowess_delta = 0.0;
            math.lowess_parallel = false;
        }
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        let frame = harness
            .state()
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let lowess_mass = frame
            .column("lowess_rolling_mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        assert_eq!(
            rolling_mass.iter().map(Option::is_some).collect::<Vec<_>>(),
            lowess_mass.iter().map(Option::is_some).collect::<Vec<_>>(),
            "LOWESS must preserve null locations"
        );
        let lowess_curve = harness
            .state()
            .model
            .plots
            .iter()
            .find(|curve| curve.experiment_id == ID && curve.y_name == "lowess_rolling_mass")
            .expect("LOWESS result should have a graph");
        assert_eq!(lowess_curve.x_name, "time");
        assert!(lowess_curve.point_segments().len() >= 2);

        let rolling_curve = harness
            .state()
            .model
            .plots
            .iter()
            .position(|curve| curve.experiment_id == ID && curve.y_name == "rolling_mass")
            .expect("rolling result should have a graph");
        harness.state_mut().model.select_curve(rolling_curve);
        {
            let math = &mut harness.state_mut().math;
            math.show_lowess_window = false;
            math.show_rolling_window = false;
            math.show_sg_window = true;
            math.sg_col = Some("rolling_mass".into());
            math.sg_window = 7;
            math.sg_poly_order = 2;
            math.sg_deriv = 0;
            math.sg_delta = 0.1;
            math.sg_out_col = "sg_rolling_mass".into();
        }
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        let frame = harness
            .state()
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        assert!(frame.column("sg_rolling_mass").unwrap().null_count() > 8);
        assert_eq!(
            frame
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_mass
        );

        let sg_curve = harness
            .state()
            .model
            .plots
            .iter()
            .position(|curve| curve.experiment_id == ID && curve.y_name == "sg_rolling_mass")
            .expect("SG result should have a graph");
        harness.state_mut().model.select_curve(sg_curve);
        harness.state_mut().math.show_sg_window = false;
        harness.state_mut().math.show_sql_splines_window = true;
        harness.run();
        {
            let math = &mut harness.state_mut().math;
            math.sql_splines_time_col = Some("time".into());
            math.sql_splines_selected_cols = vec!["sg_rolling_mass".into(), "temperature".into()];
            math.sql_splines_new_time_col = "time_resampled".into();
            math.sql_splines_out_cols
                .insert("sg_rolling_mass".into(), "lsq_mass".into());
            math.sql_splines_out_cols
                .insert("temperature".into(), "lsq_temperature".into());
            math.sql_splines_n_points = 80;
            math.sql_splines_degree = 3;
            math.sq_splines_n_internal_knots = 3;
        }
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let frame = harness
            .state()
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        for name in ["time_resampled", "lsq_mass", "lsq_temperature"] {
            assert!(frame.column(name).is_ok(), "missing LSQ output {name}");
        }
        assert!(frame.column("lsq_mass").unwrap().null_count() > 0);

        {
            let math = &mut harness.state_mut().math;
            math.show_sql_splines_window = false;
            math.show_lowess_window = true;
            math.lowess_time_col = Some("time_resampled".into());
            math.lowess_selected_cols = vec!["lsq_mass".into()];
            math.lowess_out_cols
                .insert("lsq_mass".into(), "lowess_lsq_mass".into());
            math.lowess_fraction = 0.5;
            math.lowess_iterations = 2;
            math.lowess_delta = 0.0;
            math.lowess_parallel = false;
        }
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let state = harness.state();
        let frame = state
            .model
            .series
            .get_experiment_by_id(ID)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        assert!(frame.column("lsq_mass").unwrap().null_count() > 0);
        let lsq_mask = frame
            .column("lsq_mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .map(|value| value.is_some())
            .collect::<Vec<_>>();
        let lowess_lsq_mask = frame
            .column("lowess_lsq_mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .map(|value| value.is_some())
            .collect::<Vec<_>>();
        assert_eq!(lsq_mask, lowess_lsq_mask);
        assert_eq!(
            frame
                .column("time")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_time
        );
        assert_eq!(
            frame
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_mass
        );
        assert_eq!(
            frame
                .column("temperature")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            source_temperature
        );
        assert!(state.model.plots.iter().any(|curve| {
            curve.experiment_id == ID
                && curve.y_name == "lsq_mass"
                && curve.point_segments().len() >= 2
        }));
        let lowess_lsq_curve = state
            .model
            .plots
            .iter()
            .find(|curve| curve.experiment_id == ID && curve.y_name == "lowess_lsq_mass")
            .expect("LOWESS on the LSQ grid should have a graph");
        assert_eq!(lowess_lsq_curve.x_name, "time_resampled");
        assert!(lowess_lsq_curve.point_segments().len() >= 2);
        assert!(state.model.message.contains("LOWESS smoothing applied"));
    }

    #[test]
    fn rolling_window_error_is_visible_and_leaves_dataset_history_and_plots_unchanged() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        let mut model = load_model_with_two_curves();
        model.select_curve(0);
        let experiment_id = model.list_of_experiments()[0].clone();
        let experiment = model.series.get_experiment_by_id(&experiment_id).unwrap();
        let frame_before = experiment.dataset.frame.clone().collect().unwrap();
        let time_binding_before = experiment.dataset.schema.time.clone();
        let mass_binding_before = experiment.dataset.schema.mass.clone();
        let history_len_before = experiment
            .dataset
            .history_of_operations
            .vector_of_operations
            .len();
        let curves_before = model
            .plots
            .iter()
            .map(|curve| {
                (
                    curve.experiment_id.clone(),
                    curve.x_name.clone(),
                    curve.y_name.clone(),
                    curve.points.clone(),
                )
            })
            .collect::<Vec<_>>();

        let mut math = Mathematics::new();
        math.show_rolling_window = true;
        math.rolling_col = Some("m".into());
        math.rolling_window = usize::MAX;
        math.rolling_out_col = "invalid_rolling_m".into();
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| state.math.show_windows(ui.ctx(), &mut state.model),
            State { model, math },
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let model = &harness.state().model;
        let experiment = model.series.get_experiment_by_id(&experiment_id).unwrap();
        assert_eq!(
            experiment.dataset.frame.clone().collect().unwrap(),
            frame_before
        );
        assert_eq!(experiment.dataset.schema.time, time_binding_before);
        assert_eq!(experiment.dataset.schema.mass, mass_binding_before);
        assert_eq!(
            experiment
                .dataset
                .history_of_operations
                .vector_of_operations
                .len(),
            history_len_before
        );
        assert!(
            experiment
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .column("invalid_rolling_m")
                .is_err()
        );
        let curves_after = model
            .plots
            .iter()
            .map(|curve| {
                (
                    curve.experiment_id.clone(),
                    curve.x_name.clone(),
                    curve.y_name.clone(),
                    curve.points.clone(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(curves_after, curves_before);
        assert!(
            model.message.to_lowercase().contains("window"),
            "expected a visible window-parameter error, got: {}",
            model.message
        );
    }

    #[test]
    fn synchronized_rolling_gui_aligns_selected_signals_and_creates_shared_x() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        let mut model = load_model_with_two_curves();
        model.select_curve(0);
        let experiment_id = model.list_of_experiments()[0].clone();
        model
            .series
            .mutate_by_id(&experiment_id, |experiment| {
                let mut frame = experiment.dataset.frame.clone().collect().unwrap();
                let mut mass = frame
                    .column("m")
                    .unwrap()
                    .f64()
                    .unwrap()
                    .iter()
                    .collect::<Vec<_>>();
                let mut temperature = frame
                    .column("T")
                    .unwrap()
                    .f64()
                    .unwrap()
                    .iter()
                    .collect::<Vec<_>>();
                mass[10..12].fill(None);
                temperature[20] = None;
                frame
                    .with_column(Series::new("m".into(), mass).into())
                    .unwrap();
                frame
                    .with_column(Series::new("T".into(), temperature).into())
                    .unwrap();
                experiment.dataset.frame = frame.lazy();
            })
            .unwrap();

        let mut math = Mathematics::new();
        math.show_rolling_window = true;
        math.rolling_window = 5;
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| state.math.show_windows(ui.ctx(), &mut state.model),
            State { model, math },
        );

        harness.run();
        harness
            .get_by_label("Synchronized group (shared valid rows)")
            .click();
        harness.run();
        harness.get_by_label("m").click();
        harness.run();
        harness
            .get_by_label("Also create an averaged X column")
            .click();
        harness.run();
        assert!(
            harness
                .query_by_label("Signals on this plotted X grid:")
                .is_some()
        );
        harness.get_by_label("Apply").click();
        harness.run();

        let state = harness.state();
        let experiment = state
            .model
            .series
            .get_experiment_by_id(&experiment_id)
            .unwrap();
        let frame = experiment.dataset.frame.clone().collect().unwrap();
        let mass = frame.column("rolling_m").unwrap().f64().unwrap();
        let temperature = frame.column("rolling_T").unwrap().f64().unwrap();
        let averaged_x = frame.column("rolling_t").unwrap().f64().unwrap();
        let output_mask = mass.iter().map(|value| value.is_some()).collect::<Vec<_>>();
        assert_eq!(
            output_mask,
            temperature
                .iter()
                .map(|value| value.is_some())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            output_mask,
            averaged_x
                .iter()
                .map(|value| value.is_some())
                .collect::<Vec<_>>()
        );
        assert_eq!(experiment.dataset.schema.time.as_deref(), Some("rolling_t"));
        assert!(state.model.plots.iter().any(|curve| {
            curve.experiment_id == experiment_id
                && curve.x_name == "rolling_t"
                && curve.y_name == "rolling_m"
        }));
        assert!(state.model.plots.iter().any(|curve| {
            curve.experiment_id == experiment_id
                && curve.x_name == "rolling_t"
                && curve.y_name == "rolling_T"
        }));
        assert!(state.model.message.contains("Rolling mean applied"));
    }

    #[test]
    fn curve_hit_testing_does_not_treat_a_null_gap_as_a_line() {
        use crate::Kinetics::experimental_kinetics::exp_engine_api::Ranges;
        use crate::gui::experimental_kinetics_gui::model::PlotCurve;

        let curve = PlotCurve {
            shown: true,
            points: vec![[0.0, 0.0], [1.0, 0.0], [9.0, 0.0], [10.0, 0.0]],
            segment_starts: vec![0, 2],
            ranges: Ranges {
                x_min: 0.0,
                x_max: 10.0,
                y_min: -1.0,
                y_max: 1.0,
            },
            ..PlotCurve::default()
        };

        let distance_in_gap = curve.find_nearest_distance([5.0, 0.0]).unwrap();
        let distance_on_real_segment = curve.find_nearest_distance([0.5, 0.0]).unwrap();

        assert!(
            distance_in_gap > 0.3,
            "gap should not be pickable as a line"
        );
        assert!(distance_on_real_segment < 1e-12);
        assert_eq!(curve.point_segments().len(), 2);
    }

    #[test]
    fn stale_hampel_confirmation_does_not_apply_to_changed_data() {
        struct State {
            model: PlotModel,
            math: Mathematics,
        }

        let mut model = load_model_with_two_curves();
        let experiment_id = model.list_of_experiments()[0].clone();
        let captured_revision = model.series.data_revision();
        let mut math = Mathematics::new();
        math.pending_hampel_drop = Some(super::PendingHampelDrop {
            experiment_id: experiment_id.clone(),
            column: "m".into(),
            window: 5,
            sigma: 3.0,
            output_column: None,
            rows_to_drop: 1,
            data_revision: captured_revision,
        });
        model
            .series
            .set_comment(&experiment_id, "changed while confirmation was open")
            .unwrap();
        let height_before = model
            .series
            .get_experiment_by_id(&experiment_id)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap()
            .height();
        let state = State { model, math };
        let mut harness = Harness::new_ui_state(
            |ui, state: &mut State| {
                state
                    .math
                    .show_hampel_drop_confirmation(ui.ctx(), &mut state.model)
            },
            state,
        );

        harness.run();
        harness.get_by_label("Delete rows and Apply").click();
        harness.run();

        let state = harness.state();
        assert!(state.math.pending_hampel_drop.is_none());
        assert!(
            state
                .model
                .message
                .contains("Data changed while confirmation was open")
        );
        assert_eq!(
            state
                .model
                .series
                .get_experiment_by_id(&experiment_id)
                .unwrap()
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .height(),
            height_before
        );
    }

    #[test]
    fn repeated_spline_resampling_generates_fresh_x_y_pairs_through_the_ui() {
        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);
        let mut math = Mathematics::new();
        math.show_splines_window = true;
        math.splines_n_points = 500;
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        let action_preview =
            format!("Action preview: resample [m] from 't' to 500 points for experiment '{id}'.");
        harness.get_by_label(&action_preview);
        harness.get_by_label("Apply").click();
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let model = &harness.state().0;
        let columns = model.list_of_columns(&id).unwrap();
        for name in ["t_spline", "t_spline_2", "spline_m", "spline_m_2"] {
            assert!(
                columns.iter().any(|column| column == name),
                "missing {name}"
            );
        }
        for (x, y) in [("t_spline", "spline_m"), ("t_spline_2", "spline_m_2")] {
            assert!(model.plots.iter().any(|curve| {
                curve.experiment_id == id && curve.x_name == x && curve.y_name == y
            }));
        }
    }

    #[test]
    fn spline_resampling_rejects_existing_output_before_mutation() {
        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);
        let source_values = model
            .series
            .get_experiment_by_id(&id)
            .unwrap()
            .dataset
            .column_as_array1("m")
            .unwrap();
        let mut math = Mathematics::new();
        math.show_splines_window = true;
        math.splines_out_col = "m".into();
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let state = harness.state();
        assert!(
            state
                .0
                .list_of_columns(&id)
                .unwrap()
                .iter()
                .all(|name| name != "t_spline")
        );
        assert!(state.0.message.contains("already exists"));
        assert_eq!(
            state
                .0
                .series
                .get_experiment_by_id(&id)
                .unwrap()
                .dataset
                .column_as_array1("m")
                .unwrap(),
            source_values
        );
    }

    #[test]
    fn repeated_lsq_resampling_generates_fresh_x_y_pairs_through_the_ui() {
        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);
        let mut math = Mathematics::new();
        math.show_sql_splines_window = true;
        math.sql_splines_n_points = 500;
        math.sq_splines_n_internal_knots = 8;
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let model = &harness.state().0;
        let columns = model.list_of_columns(&id).unwrap();
        for name in [
            "t_lsq_spline",
            "t_lsq_spline_2",
            "lsq_spline_m",
            "lsq_spline_m_2",
        ] {
            assert!(
                columns.iter().any(|column| column == name),
                "missing {name}"
            );
        }
        for (x, y) in [
            ("t_lsq_spline", "lsq_spline_m"),
            ("t_lsq_spline_2", "lsq_spline_m_2"),
        ] {
            assert!(model.plots.iter().any(|curve| {
                curve.experiment_id == id && curve.x_name == x && curve.y_name == y
            }));
        }
    }

    #[test]
    fn lsq_resampling_rejects_existing_output_before_mutation() {
        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);
        let source_values = model
            .series
            .get_experiment_by_id(&id)
            .unwrap()
            .dataset
            .column_as_array1("m")
            .unwrap();
        let mut math = Mathematics::new();
        math.show_sql_splines_window = true;
        math.sql_splines_experiment_id = Some(id.clone());
        math.sql_splines_time_col = Some("t".into());
        math.sql_splines_selected_cols = vec!["m".into()];
        math.sql_splines_out_cols.insert("m".into(), "m".into());
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let state = harness.state();
        assert!(state.0.message.contains("already exists"));
        assert!(
            state
                .0
                .list_of_columns(&id)
                .unwrap()
                .iter()
                .all(|name| name != "t_lsq_spline")
        );
        assert_eq!(
            state
                .0
                .series
                .get_experiment_by_id(&id)
                .unwrap()
                .dataset
                .column_as_array1("m")
                .unwrap(),
            source_values
        );
    }

    #[test]
    fn lsq_resamples_selected_mass_and_temperature_on_one_grid_and_rebinds_both() {
        use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{ColumnNature, Unit};

        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);
        let source_time = model
            .series
            .get_experiment_by_id(&id)
            .unwrap()
            .dataset
            .column_as_array1("t")
            .unwrap();
        model
            .add_column_from_vec(
                &id,
                "t_alt",
                Unit::Second,
                ColumnNature::Time,
                source_time.iter().map(|value| value * 2.0).collect(),
            )
            .unwrap();
        let source_experiment = model.series.get_experiment_by_id(&id).unwrap();
        let source_mass = source_experiment.dataset.column_as_array1("m").unwrap();
        let source_temperature = source_experiment.dataset.column_as_array1("T").unwrap();

        let mut math = Mathematics::new();
        math.show_sql_splines_window = true;
        math.sql_splines_experiment_id = Some(id.clone());
        math.sql_splines_time_col = Some("t_alt".into());
        math.sql_splines_selected_cols = vec!["m".into(), "T".into()];
        math.sql_splines_n_points = 500;
        math.sq_splines_n_internal_knots = 8;
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let model = &harness.state().0;
        let experiment = model.series.get_experiment_by_id(&id).unwrap();
        let frame = experiment.dataset.frame.clone().collect().unwrap();
        assert_eq!(
            experiment.dataset.schema.time.as_deref(),
            Some("t_lsq_spline")
        );
        assert_eq!(
            experiment.dataset.schema.mass.as_deref(),
            Some("lsq_spline_m")
        );
        assert_eq!(
            experiment.dataset.schema.temperature.as_deref(),
            Some("lsq_spline_T")
        );
        for column in [
            "m",
            "T",
            "t",
            "t_alt",
            "t_lsq_spline",
            "lsq_spline_m",
            "lsq_spline_T",
        ] {
            assert!(frame.column(column).is_ok(), "missing {column}");
        }
        assert_eq!(
            experiment.dataset.column_as_array1("m").unwrap(),
            source_mass
        );
        assert_eq!(
            experiment.dataset.column_as_array1("T").unwrap(),
            source_temperature
        );
        for column in ["t_lsq_spline", "lsq_spline_m", "lsq_spline_T"] {
            assert_eq!(
                frame.column(column).unwrap().null_count(),
                frame.height() - 500
            );
        }
        for (x, y) in [
            ("t_lsq_spline", "lsq_spline_m"),
            ("t_lsq_spline", "lsq_spline_T"),
        ] {
            assert!(model.plots.iter().any(|curve| {
                curve.experiment_id == id && curve.x_name == x && curve.y_name == y
            }));
        }
        assert_eq!(
            model.active_mass_source_for_experiment(&id).unwrap(),
            "lsq_spline_m"
        );
        assert_eq!(
            model.active_temperature_source_for_experiment(&id).unwrap(),
            "lsq_spline_T"
        );
    }

    #[test]
    fn lsq_resampling_rebinds_only_the_selected_signal_role() {
        use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{ColumnNature, Unit};

        let mut model = load_model_with_two_curves();
        let id = model.list_of_experiments()[0].clone();
        let mass_values = model
            .series
            .get_experiment_by_id(&id)
            .unwrap()
            .dataset
            .column_as_array1("m")
            .unwrap();
        model
            .add_column_from_vec(
                &id,
                "m_alternative",
                Unit::MilliVolt,
                ColumnNature::Mass,
                mass_values.to_vec(),
            )
            .unwrap();
        let mass_curve = model
            .plots
            .iter()
            .position(|curve| curve.y_name == "m")
            .unwrap();
        model.select_curve(mass_curve);

        let mut math = Mathematics::new();
        math.show_sql_splines_window = true;
        math.sql_splines_experiment_id = Some(id.clone());
        math.sql_splines_time_col = Some("t".into());
        math.sql_splines_selected_cols = vec!["m_alternative".into()];
        math.sql_splines_n_points = 500;
        math.sq_splines_n_internal_knots = 8;
        let state = (model, math);
        let mut harness = Harness::new_ui_state(
            |ui, (model, math): &mut (PlotModel, Mathematics)| math.show_windows(ui.ctx(), model),
            state,
        );

        harness.run();
        harness.get_by_label("Apply").click();
        harness.run();

        let model = &harness.state().0;
        let experiment = model.series.get_experiment_by_id(&id).unwrap();
        assert_eq!(
            experiment.dataset.schema.mass.as_deref(),
            Some("lsq_spline_m_alternative")
        );
        assert_eq!(experiment.dataset.schema.temperature.as_deref(), Some("T"));
        assert_eq!(
            model.active_mass_source_for_experiment(&id).unwrap(),
            "lsq_spline_m_alternative"
        );
        assert!(
            experiment
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .column("T")
                .is_ok()
        );
        assert!(
            !model
                .list_of_columns(&id)
                .unwrap()
                .iter()
                .any(|column| column == "lsq_spline_T")
        );
    }
}

#[cfg(test)]
mod time_grid_summary_tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::experiment_series_main::{
        ExperimentMeta, ExperimentThermalMode,
    };
    use crate::Kinetics::experimental_kinetics::testing_mod::VirtualTGA;

    #[test]
    fn filter_width_uses_input_grid_not_downsampled_plot_points() {
        let count = 10_000;
        let time: Vec<_> = (0..count).map(|index| index as f64 * 0.1).collect();
        let data = VirtualTGA {
            temperature: vec![500.0; count],
            mass: time.iter().map(|t| 100.0 - t * 0.01).collect(),
            time,
        };
        let mut model = PlotModel::default();
        model
            .series
            .create_from_synthetic_data(
                &data,
                ExperimentMeta {
                    id: "input_grid_summary".into(),
                    isothermal_temperature: Some(500.0),
                    thermal_mode: ExperimentThermalMode::Isothermal,
                    ..ExperimentMeta::default()
                },
            )
            .unwrap();
        model.set_x("input_grid_summary", "time").unwrap();
        model.set_y("input_grid_summary", "mass").unwrap();
        model.create_points_for_curve("input_grid_summary").unwrap();
        assert!(model.plots[0].points.len() < count);

        let summary = Mathematics::new().time_grid_summary(&model).unwrap();
        assert!((summary.0 - 0.1).abs() < 1e-9);
        assert!((summary.2 - 999.9).abs() < 1e-8);
    }
}
