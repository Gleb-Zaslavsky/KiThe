use crate::Kinetics::experimental_kinetics::exp_engine_api::Ranges;

use crate::Kinetics::experimental_kinetics::experiment_series_main::TGASeries;
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError;

use crate::gui::experimental_kinetics_gui::interaction::InteractionState;
use crate::gui::experimental_kinetics_gui::settings::Settings;
use log::info;
use simplelog::{Config, LevelFilter, SimpleLogger};

use std::collections::HashMap;
use std::sync::Once;
use tabled::{Table, Tabled};
/// Константа, определяющая диапазон отображения по умолчанию (от 0 до 10)
const DEFAULT_VIEW_RANGE: (f64, f64) = (0.0, 10.0);

//======================================================================
// ERRORS
#[derive(Debug)]
pub enum TGAGUIError {
    TGADomainError(TGADomainError),
    SettingsErrors(String),
    BindingError(String),
    PostCommitWarning(String),
}

impl std::fmt::Display for TGAGUIError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TGADomainError(error) => write!(formatter, "{error}"),
            Self::SettingsErrors(message) | Self::BindingError(message) => {
                formatter.write_str(message)
            }
            Self::PostCommitWarning(message) => {
                write!(
                    formatter,
                    "Warning: data changes were committed, but plot refresh failed: {message}"
                )
            }
        }
    }
}

impl std::error::Error for TGAGUIError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::TGADomainError(error) => Some(error),
            Self::SettingsErrors(_) | Self::BindingError(_) | Self::PostCommitWarning(_) => None,
        }
    }
}

impl TGAGUIError {
    pub fn post_commit_warning(message: impl Into<String>) -> Self {
        Self::PostCommitWarning(message.into())
    }
}

impl From<TGADomainError> for TGAGUIError {
    fn from(err: TGADomainError) -> Self {
        TGAGUIError::TGADomainError(err)
    }
}

fn parse_log_level(level: Option<&str>) -> LevelFilter {
    match level.unwrap_or("info").trim().to_ascii_lowercase().as_str() {
        "off" => LevelFilter::Off,
        "error" => LevelFilter::Error,
        "warn" | "warning" => LevelFilter::Warn,
        "info" => LevelFilter::Info,
        "debug" => LevelFilter::Debug,
        "trace" => LevelFilter::Trace,
        _ => LevelFilter::Info,
    }
}

fn init_logging(settings: &Settings) {
    static LOGGER_INIT: Once = Once::new();
    let level = parse_log_level(settings.log_level());
    let requested_level = settings.log_level().unwrap_or("info").to_string();

    LOGGER_INIT.call_once(|| {
        let _ = SimpleLogger::init(level, Config::default());
    });

    log::set_max_level(level);
    info!(
        "Experimental kinetics logger initialized with level '{}' ({:?})",
        requested_level, level
    );
}
//======================================================================
/// TGA Plot Curve - represents experimental data curve
#[derive(Debug, Clone)]
pub struct PlotCurve {
    pub experiment_index: usize,
    pub experiment_id: String,
    pub plot_short_name: String,
    pub color: [u8; 3],
    pub selected: bool,
    pub points: Vec<[f64; 2]>,
    /// Starts of contiguous point runs; gaps must not be rendered or hit-tested as lines.
    pub segment_starts: Vec<usize>,
    pub x_name: String,
    pub y_name: String,
    pub ranges: Ranges,
    pub highlighted: bool,
    pub shown: bool,
}

/// Типовые цвета для кривых графика
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Colours {
    Blue,
    Red,
    Green,
    Yellow,
    Orange,
    Purple,
    Cyan,
    Magenta,
    Black,
    White,
    Gray,
}

impl Colours {
    /// Преобразует вариант enum в RGB-массив
    pub fn as_rgb(self) -> [u8; 3] {
        match self {
            Colours::Blue => [0, 0, 255],
            Colours::Red => [255, 0, 0],
            Colours::Green => [0, 255, 0],
            Colours::Yellow => [255, 255, 0],
            Colours::Orange => [255, 165, 0],
            Colours::Purple => [128, 0, 128],
            Colours::Cyan => [0, 255, 255],
            Colours::Magenta => [255, 0, 255],
            Colours::Black => [0, 0, 0],
            Colours::White => [255, 255, 255],
            Colours::Gray => [128, 128, 128],
        }
    }
}

impl PlotCurve {
    pub fn find_nearest_distance(&self, point: [f64; 2]) -> Option<f64> {
        if !self.shown || self.points.is_empty() {
            return None;
        }

        // Normalize distances to keep picking stable for very different axis scales.
        let x_span = (self.ranges.x_max - self.ranges.x_min)
            .abs()
            .max(f64::EPSILON);
        let y_span = (self.ranges.y_max - self.ranges.y_min)
            .abs()
            .max(f64::EPSILON);

        let point_to_segment_normalized = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| -> f64 {
            let abx = b[0] - a[0];
            let aby = b[1] - a[1];
            let apx = p[0] - a[0];
            let apy = p[1] - a[1];
            let ab_len2 = abx * abx + aby * aby;

            let t = if ab_len2 > 0.0 {
                (apx * abx + apy * aby) / ab_len2
            } else {
                0.0
            }
            .clamp(0.0, 1.0);

            let cx = a[0] + t * abx;
            let cy = a[1] + t * aby;

            let dx = (p[0] - cx) / x_span;
            let dy = (p[1] - cy) / y_span;
            (dx * dx + dy * dy).sqrt()
        };

        let point_distance = |candidate: [f64; 2]| {
            let dx = (point[0] - candidate[0]) / x_span;
            let dy = (point[1] - candidate[1]) / y_span;
            (dx * dx + dy * dy).sqrt()
        };
        let mut best = self
            .points
            .iter()
            .map(|candidate| point_distance(*candidate))
            .min_by(|a, b| a.total_cmp(b));
        for (index, pair) in self.points.windows(2).enumerate() {
            if self.segment_starts.binary_search(&(index + 1)).is_ok() {
                continue;
            }
            let distance = point_to_segment_normalized(pair[0], pair[1], point);
            best = Some(best.map_or(distance, |current| current.min(distance)));
        }
        best
    }

    /// Return line-ready slices, keeping the compact X/Y storage row-aligned.
    pub fn point_segments(&self) -> Vec<&[[f64; 2]]> {
        if self.points.is_empty() {
            return Vec::new();
        }

        let mut starts = self
            .segment_starts
            .iter()
            .copied()
            .filter(|start| *start < self.points.len())
            .collect::<Vec<_>>();
        starts.sort_unstable();
        starts.dedup();
        if starts.first() != Some(&0) {
            starts.insert(0, 0);
        }
        starts
            .iter()
            .enumerate()
            .map(|(index, start)| {
                let end = starts.get(index + 1).copied().unwrap_or(self.points.len());
                &self.points[*start..end]
            })
            .filter(|segment| !segment.is_empty())
            .collect()
    }

    pub fn set_shown(&mut self, shown: bool) {
        self.shown = shown;
    }

    pub fn is_shown(&self) -> bool {
        self.shown
    }

    pub fn get_name(&self) -> String {
        self.experiment_id.clone()
    }

    pub fn get_label(&self) -> String {
        format!("{}: {} vs {}", self.experiment_id, self.y_name, self.x_name)
    }
    pub fn get_short_name(&self) -> String {
        self.plot_short_name.clone()
    }

    /// Устанавливает цвет по enum-варианту
    pub fn set_colour(&mut self, colour: Colours) {
        self.color = colour.as_rgb();
    }

    /// Устанавливает цвет напрямую по RGB
    pub fn set_colour_rgb(&mut self, rgb: [u8; 3]) {
        self.color = rgb;
    }
}

impl Default for PlotCurve {
    fn default() -> Self {
        Self {
            experiment_index: 0,
            experiment_id: String::new(),
            plot_short_name: String::new(),
            color: [0, 0, 255],

            selected: false,
            points: Vec::new(),
            segment_starts: Vec::new(),
            x_name: String::new(),
            y_name: String::new(),
            ranges: Ranges::default(),
            highlighted: false,
            shown: true,
        }
    }
}
/// Основная модель данных приложения
///
/// Хранит все данные графиков, состояние выделения,
/// параметры отображения и другие данные приложения
#[derive(Debug, Clone)]
pub struct PlotModel {
    /// Доменные данные
    pub series: TGASeries,
    /// Вектор графиков для отображения
    pub plots: Vec<PlotCurve>,

    pub interaction: InteractionState,
    /// Количество точек для отображения каждого графика
    pub settings: Settings,
    /// Флаг, указывающий, что был запрошен сброс вида
    pub reset_view_requested: bool,
    pub plot_recreation_required: bool,
    pub message: String,
    pub active_mass_sources: HashMap<String, String>,
    pub active_temperature_sources: HashMap<String, String>,
}

impl Default for PlotModel {
    /// Реализация значения по умолчанию для модели
    ///

    /// стандартными параметрами отображения и сброшенным состоянием
    fn default() -> Self {
        let settings = Settings::new().unwrap_or_else(|_| Settings::default());
        init_logging(&settings);

        // Print settings as a table to terminal
        print_settings_table(&settings);

        Self {
            series: TGASeries::new(),
            plots: Vec::new(),

            interaction: InteractionState::default(),
            settings,
            reset_view_requested: false,
            plot_recreation_required: false,
            message: String::new(),
            active_mass_sources: HashMap::new(),
            active_temperature_sources: HashMap::new(),
        }
    }
}

impl PlotModel {
    fn active_source_for_experiment(
        &self,
        id: &str,
        map: &HashMap<String, String>,
        fallback: impl FnOnce(&TGASeries, &str) -> Result<String, TGAGUIError>,
    ) -> Result<String, TGAGUIError> {
        if let Some(col) = map.get(id) {
            if self
                .series
                .list_of_columns(id)
                .map(|cols| cols.iter().any(|existing| existing == col))
                .unwrap_or(false)
            {
                return Ok(col.clone());
            }
        }
        fallback(&self.series, id)
    }

    pub fn active_mass_source_for_experiment(&self, id: &str) -> Result<String, TGAGUIError> {
        self.active_source_for_experiment(id, &self.active_mass_sources, |series, exp_id| {
            series.get_mass_col(exp_id).map_err(Into::into)
        })
    }

    pub fn active_temperature_source_for_experiment(
        &self,
        id: &str,
    ) -> Result<String, TGAGUIError> {
        self.active_source_for_experiment(id, &self.active_temperature_sources, |series, exp_id| {
            series.get_temperature_col(exp_id).map_err(Into::into)
        })
    }

    pub fn set_active_mass_source_for_experiment(&mut self, id: &str, col: &str) {
        self.active_mass_sources
            .insert(id.to_string(), col.to_string());
    }

    pub fn set_active_temperature_source_for_experiment(&mut self, id: &str, col: &str) {
        self.active_temperature_sources
            .insert(id.to_string(), col.to_string());
    }

    pub fn clear_active_sources_for_experiment(&mut self, id: &str) {
        self.active_mass_sources.remove(id);
        self.active_temperature_sources.remove(id);
    }

    pub fn remap_active_sources_for_experiment(&mut self, id: &str, old_col: &str, new_col: &str) {
        if self
            .active_mass_sources
            .get(id)
            .map(|col| col == old_col)
            .unwrap_or(false)
        {
            self.active_mass_sources
                .insert(id.to_string(), new_col.to_string());
        }
        if self
            .active_temperature_sources
            .get(id)
            .map(|col| col == old_col)
            .unwrap_or(false)
        {
            self.active_temperature_sources
                .insert(id.to_string(), new_col.to_string());
        }
    }

    pub fn clear_active_sources_if_column_dropped(&mut self, id: &str, col: &str) {
        if self
            .active_mass_sources
            .get(id)
            .map(|current| current == col)
            .unwrap_or(false)
        {
            self.active_mass_sources.remove(id);
        }
        if self
            .active_temperature_sources
            .get(id)
            .map(|current| current == col)
            .unwrap_or(false)
        {
            self.active_temperature_sources.remove(id);
        }
    }
}

/// Helper struct for displaying settings in a table format
#[derive(Tabled)]
struct SettingsRow {
    #[tabled(rename = "Parameter")]
    parameter: String,
    #[tabled(rename = "Value")]
    value: String,
}

/// Prints settings as a formatted table to the terminal
fn print_settings_table(settings: &Settings) {
    let mut rows = Vec::new();

    // Add calibration line settings
    if let Some(cal) = settings.calibration_line() {
        rows.push(SettingsRow {
            parameter: "Calibration k".to_string(),
            value: format!("{:.4}", cal.k()),
        });
        rows.push(SettingsRow {
            parameter: "Calibration b".to_string(),
            value: format!("{:.4}", cal.b()),
        });
    }

    // Add number of points
    if let Some(n) = settings.n_points() {
        rows.push(SettingsRow {
            parameter: "Number of points".to_string(),
            value: n.to_string(),
        });
    }

    // Add symbolic expression
    if let Some(expr) = settings.symbolic_expression() {
        rows.push(SettingsRow {
            parameter: "Symbolic expression".to_string(),
            value: expr.to_string(),
        });
    }

    // Add log level
    if let Some(log) = settings.log_level() {
        rows.push(SettingsRow {
            parameter: "Log level".to_string(),
            value: log.to_string(),
        });
    }

    // Create and print the table
    let table = Table::new(rows).to_string();
    info!("\n=== TGA Application Settings ===");
    info!("{}", table);
    info!("================================\n");
}

//============================================================================================
impl PlotModel {
    /// Создает новую модель с параметрами по умолчанию
    ///
    /// # Возвращает
    /// Новая модель данных
    pub fn new() -> Self {
        Self::default()
    }

    /// Remove all experiment data and plot state while keeping application settings.
    pub fn clear_workspace(&mut self) {
        self.series = TGASeries::new();
        self.plots.clear();
        self.interaction = InteractionState::default();
        self.reset_view_requested = false;
        self.plot_recreation_required = false;
        self.active_mass_sources.clear();
        self.active_temperature_sources.clear();
        self.message.clear();
    }

    /// Выбирает график по индексу
    ///
    /// Снимает выбор со всех графиков и устанавливает выбор
    /// только на график с указанным индексом
    ///
    /// # Параметры
    /// * `index` - индекс графика для выбора
    pub fn select_curve(&mut self, index: usize) {
        // Проходим по всем графикам и устанавливаем выбор только на нужный
        for (i, curve) in self.plots.iter_mut().enumerate() {
            curve.selected = i == index;
        }
    }
    /// Снимает выбор со всех графиков
    pub fn clear_selection(&mut self) {
        // Проходим по всем графикам и снимаем выбор
        for curve in &mut self.plots {
            curve.selected = false;
        }
    }
    /// Возвращает индекс выбранного графика
    ///
    /// # Возвращает
    /// Some(индекс) если есть выбранный график, None если нет
    pub fn get_selected_curve_index(&self) -> Option<usize> {
        self.plots.iter().position(|c| c.selected)
    }

    pub fn get_experiment_by_selected_curve(&self) -> Result<String, TGAGUIError> {
        if let Some(curve) = self
            .plots
            .iter()
            .find(|curve| curve.selected && curve.is_shown())
        {
            return Ok(curve.experiment_id.clone());
        } else if self.is_only_one_shown() {
            let id = self
                .plots
                .iter()
                .find(|curve| curve.is_shown())
                .map(|curve| curve.experiment_id.clone())
                .unwrap_or_default();
            if !id.is_empty() {
                return Ok(id);
            }
        }

        Err(TGAGUIError::BindingError(
            "No selected curve. Select a curve first.".to_string(),
        ))
    }

    /// Returns true when all currently shown curves belong to one experiment.
    pub fn is_only_one_shown(&self) -> bool {
        let mut shown_curves = self.plots.iter().filter(|curve| curve.is_shown());
        let Some(first) = shown_curves.next() else {
            return false;
        };
        shown_curves.all(|curve| curve.experiment_id == first.experiment_id)
    }
    //======================================================================================
    // INTERACTION THIN WRAPPER
    //=====================================================================================
    /// Начинает процесс выделения области
    ///
    /// # Параметры
    /// * `start_point` - начальная точка выделения [x, y]
    pub fn start_selection(&mut self, start_point: [f64; 2]) {
        self.interaction.start_selection(start_point);
        // Очищаем предыдущие подсветки
        self.clear_highlights();
    }

    /// Обновляет процесс панорамирования
    ///
    /// # Параметры
    /// * `current_point` - текущая позиция панорамирования [x, y]
    pub fn update_pan(&mut self, current_point: [f64; 2]) {
        self.interaction.update_pan(current_point);
    }

    /// Обновляет процесс выделения
    ///
    /// # Параметры
    /// * `end_point` - конечная точка выделения [x, y]
    pub fn update_selection(&mut self, end_point: [f64; 2]) {
        if self.interaction.update_selection(end_point) {
            self.update_highlighted_curves();
        }
    }
    /// Завершает процесс выделения
    pub fn end_selection(&mut self) {
        self.interaction.end_selection();
        // Обновляем подсветки в последний раз
        self.update_highlighted_curves();
    }
    /// Очищает прямоугольник выделения
    pub fn clear_selection_rect(&mut self) {
        self.interaction.clear_selection_rect();
        self.clear_highlights();
        // Запрос обновления UI
    }
    /// Масштабирует отображение
    ///
    /// # Параметры
    /// * `factor` - коэффициент масштабирования
    /// * `center` - центральная точка масштабирования [x, y]
    pub fn zoom(&mut self, factor: f64, center: [f64; 2]) {
        self.interaction.zoom(factor, center);
    }
    /// Масштабирует отображение под выделенную область
    pub fn fit_to_selection(&mut self) {
        self.interaction.fit_to_selection();
    }
    //==============================================================================
    /// Обновляет статус подсветки точек графиков
    ///
    /// Проверяет, какие точки графиков находятся внутри
    /// текущего прямоугольника выделения и устанавливает
    /// соответствующий статус подсветки
    pub fn update_highlighted_curves(&mut self) {
        if let Some(rect) = &self.interaction.selection_rect {
            let (x_min, x_max, y_min, y_max) = rect.bounds();
            for curve in &mut self.plots {
                let has_point_in_selection = curve
                    .points
                    .iter()
                    .any(|&[x, y]| x >= x_min && x <= x_max && y >= y_min && y <= y_max);
                // Устанавливаем статус подсветки для графика
                curve.highlighted = has_point_in_selection;
            }
        } else {
            // Очищаем подсветки, если нет прямоугольника выделения
            self.clear_highlights();
        }
    }
    /// Очищает подсветку всех графиков
    pub fn clear_highlights(&mut self) {
        // Проходим по всем графикам и снимаем подсветку
        for curve in &mut self.plots {
            curve.highlighted = false;
        }
    }

    /// Сбрасывает отображение к значениям по умолчанию
    /// Now calculates ranges from all visible plots instead of using hardcoded values
    pub fn reset_view(&mut self) {
        // Calculate ranges from all visible plots
        let visible_plots: Vec<_> = self.plots.iter().filter(|p| p.is_shown()).collect();

        if visible_plots.is_empty() {
            // No visible plots - use default ranges
            self.interaction.view_range = DEFAULT_VIEW_RANGE;
            self.interaction.view_y_range = (-1.0, 1.0);
        } else {
            // Calculate combined ranges from all visible plots
            let mut x_min = f64::INFINITY;
            let mut x_max = f64::NEG_INFINITY;
            let mut y_min = f64::INFINITY;
            let mut y_max = f64::NEG_INFINITY;

            for plot in visible_plots {
                x_min = x_min.min(plot.ranges.x_min);
                x_max = x_max.max(plot.ranges.x_max);
                y_min = y_min.min(plot.ranges.y_min);
                y_max = y_max.max(plot.ranges.y_max);
            }

            // Add margin and ensure non-degenerate bounds even for flat/single-point curves.
            let x_span = (x_max - x_min).abs();
            let y_span = (y_max - y_min).abs();
            let x_floor = x_max.abs().max(x_min.abs()) * 1e-6 + 1e-9;
            let y_floor = y_max.abs().max(y_min.abs()) * 1e-6 + 1e-9;
            let x_margin = (x_span * 0.05).max(x_floor);
            let y_margin = (y_span * 0.05).max(y_floor);

            self.interaction.view_range = (x_min - x_margin, x_max + x_margin);
            self.interaction.view_y_range = (y_min - y_margin, y_max + y_margin);
        }

        self.reset_view_requested = true;
    }
    /// Получает и сбрасывает флаг запроса сброса вида
    ///
    /// # Возвращает
    /// Предыдущее значение флага запроса сброса
    pub fn take_reset_view_request(&mut self) -> bool {
        let was = self.reset_view_requested;
        self.reset_view_requested = false;
        was
    }
    /// Находит ближайший график к заданной точке
    ///
    /// # Параметры
    /// * `point` - точка [x, y] для поиска ближайшего графика
    ///
    /// # Возвращает
    /// Some(индекс) если найден близкий график, None если нет
    pub fn find_nearest_curve(&self, point: [f64; 2]) -> Option<usize> {
        // Normalized (dimensionless) pick radius.
        let tolerance = 0.06;
        self.plots
            .iter()
            .enumerate()
            .filter(|(_, curve)| curve.is_shown())
            .filter_map(|(i, curve)| {
                curve
                    .find_nearest_distance(point)
                    .filter(|&d| d < tolerance)
                    .map(|d| (i, d))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(i, _)| i)
    }

    /*
     pub fn reset_view(&mut self) {
        self.interaction.view_range = DEFAULT_VIEW_RANGE; // Сбрасываем диапазон по X
        // Сбрасываем диапазон по Y на основе текущих амплитуд
        let y_extent = (self.max_amplitude() * 1.5).max(1.0);
        self.interaction.view_y_range = (-y_extent, y_extent);
        self.reset_view_requested = true; // Устанавливаем флаг запроса сброса
    }
     */
}
