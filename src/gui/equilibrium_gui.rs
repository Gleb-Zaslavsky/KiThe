//! First editor surface for the production chemical-equilibrium workflow.
//!
//! This view prepares and validates requests, then owns a background worker
//! channel so repository lookup and nonlinear solving never block egui.

use crate::Thermodynamics::ChemEquilibrium::equilibrium_diagnostics::EquilibriumDiagnosticEvent;
use crate::Thermodynamics::ChemEquilibrium::equilibrium_execution::{
    EquilibriumExecutionControl, EquilibriumProgressEvent, EquilibriumProgressStage,
};
use crate::Thermodynamics::ChemEquilibrium::prelude::ThermoRepository;
use crate::Thermodynamics::thermo_lib_api::ThermoData;
use crate::gui::equilibrium_gui_candidate::EquilibriumGuiCandidatePreview;
use crate::gui::equilibrium_gui_execution::{
    EquilibriumGuiExecution, EquilibriumGuiPublication, EquilibriumGuiRunState,
    EquilibriumGuiRunTicket, EquilibriumGuiWorkerMessage,
};
use crate::gui::equilibrium_gui_help::{
    EquilibriumHelpLanguage, field_tooltip as help_field_tooltip,
    option_tooltip as help_option_tooltip, tab_key as help_tab_key,
    text_with_fallback as help_text, tooltip as help_tooltip,
};
use crate::gui::equilibrium_gui_model::{
    ComponentDraft, ElementAmountDraft, EquilibriumGuiDocument, EquilibriumGuiDocumentError,
    EquilibriumInventoryDraft, EquilibriumLookupDraft, EquilibriumPhaseModeDraft,
    EquilibriumProblemDraft, EquilibriumSolverDraft, GuiInitialPhasePolicyDraft,
    GuiInterpolationSpace, GuiKeqValidationMode, GuiPhSolveMode, GuiPhaseLifecycleTrace,
    GuiPhaseModel, GuiPhysicalState, GuiPlotScale, GuiPlotTarget, GuiRangeLifecycleTrace,
    GuiResamplingDraft, GuiResultBasis, GuiResultTableDensity, GuiRstSymbolicFrontend,
    GuiSolverBackend, GuiSolverCascadeBudgetDraft, GuiTraceSeedPolicyDraft,
    PhTemperatureBoundsDraft, PhaseDraft, TemperatureDraft, ValidatedEquilibriumGuiConfig,
    ValidationIssue,
};
use crate::gui::equilibrium_gui_plot::{EquilibriumGuiKiThePlotWindow, EquilibriumGuiPlotData};
use crate::gui::equilibrium_gui_request::{
    EquilibriumGuiRequestError, EquilibriumGuiSolveOutcome, EquilibriumGuiSolveRequest,
    build_equilibrium_facade_request, select_equilibrium_candidates,
};
use crate::gui::equilibrium_gui_result::EquilibriumGuiResultSnapshot;
use crate::gui::gui_plot::PlotWindow;
use eframe::egui;
use std::collections::BTreeSet;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};
use std::sync::Arc;
use std::sync::mpsc::{self, Receiver};
use std::thread;

enum EquilibriumGuiWorkerEvent {
    Diagnostic {
        ticket: EquilibriumGuiRunTicket,
        event: EquilibriumDiagnosticEvent,
    },
    Completed {
        ticket: EquilibriumGuiRunTicket,
        outcome: EquilibriumGuiSolveOutcome,
    },
    Failed {
        ticket: EquilibriumGuiRunTicket,
        error: String,
    },
}

enum EquilibriumGuiCandidateWorkerEvent {
    Completed {
        fingerprint: u64,
        preview: EquilibriumGuiCandidatePreview,
    },
    Failed {
        fingerprint: u64,
        error: String,
    },
}

enum EquilibriumGuiLibraryWorkerEvent {
    Loaded { libraries: Vec<String> },
    Failed { error: String },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EquilibriumGuiTab {
    Setup,
    PhaseControl,
    Libraries,
    Solver,
    Diagnostics,
    Results,
}

/// State owned by the chemical-equilibrium editor window.
pub struct EquilibriumApp {
    pub document: EquilibriumGuiDocument,
    pub open: bool,
    validation_issues: Vec<ValidationIssue>,
    prepared_request: Option<EquilibriumGuiSolveRequest>,
    execution: EquilibriumGuiExecution<EquilibriumGuiResultSnapshot>,
    candidate_preview: Option<EquilibriumGuiCandidatePreview>,
    candidate_preview_fingerprint: Option<u64>,
    candidate_target_phase: String,
    candidate_worker_receiver: Option<Receiver<EquilibriumGuiCandidateWorkerEvent>>,
    library_worker_receiver: Option<Receiver<EquilibriumGuiLibraryWorkerEvent>>,
    available_libraries: Option<Vec<String>>,
    /// A catalog failure is repository-health evidence for the Libraries tab.
    /// It is deliberately separate from `status`: the latter is transient,
    /// whereas this remains visible until a later successful publication.
    library_catalog_error: Option<String>,
    library_picker: String,
    embedded_plot: Option<PlotWindow>,
    kithe_plot: EquilibriumGuiKiThePlotWindow,
    worker_receiver: Option<Receiver<EquilibriumGuiWorkerEvent>>,
    execution_control: Option<EquilibriumExecutionControl>,
    progress_receiver: Option<Receiver<EquilibriumProgressEvent>>,
    last_progress: Option<EquilibriumProgressEvent>,
    /// Bounded transient worker observations. Accepted results replace this
    /// generic live view with their phase-qualified immutable trace.
    live_diagnostic_events: Vec<String>,
    status: String,
    prepared_fingerprint: Option<u64>,
    /// Display-only series selection. It is intentionally outside the
    /// serialized document and solver fingerprint.
    hidden_plot_series: BTreeSet<String>,
    active_tab: EquilibriumGuiTab,
    help_language: EquilibriumHelpLanguage,
}

impl Default for EquilibriumApp {
    fn default() -> Self {
        Self::new()
    }
}

impl EquilibriumApp {
    pub fn new() -> Self {
        Self {
            document: EquilibriumGuiDocument::new(),
            open: true,
            validation_issues: Vec::new(),
            prepared_request: None,
            execution: EquilibriumGuiExecution::default(),
            candidate_preview: None,
            candidate_preview_fingerprint: None,
            candidate_target_phase: "gas".into(),
            candidate_worker_receiver: None,
            library_worker_receiver: None,
            available_libraries: None,
            library_catalog_error: None,
            library_picker: String::new(),
            embedded_plot: None,
            kithe_plot: EquilibriumGuiKiThePlotWindow::default(),
            worker_receiver: None,
            execution_control: None,
            progress_receiver: None,
            last_progress: None,
            live_diagnostic_events: Vec::new(),
            status: "Ready for a canonical P,T request".into(),
            prepared_fingerprint: None,
            hidden_plot_series: BTreeSet::new(),
            active_tab: EquilibriumGuiTab::Setup,
            help_language: EquilibriumHelpLanguage::English,
        }
    }

    /// Serializes only the versioned editable document. Workers, repository
    /// handles, plots, and accepted results are intentionally excluded.
    pub fn save_document_json(&self) -> Result<String, serde_json::Error> {
        self.document.to_json()
    }

    /// Replaces the editable document and starts its runtime state clean.
    ///
    /// A late message from a dropped worker is harmless: the receiver is
    /// removed and the execution gate no longer owns its ticket or result.
    pub fn load_document_json(&mut self, json: &str) -> Result<(), EquilibriumGuiDocumentError> {
        let document = EquilibriumGuiDocument::from_json(json)?;
        if let Some(control) = &self.execution_control {
            control.request_cancel();
        }
        self.worker_receiver = None;
        self.candidate_worker_receiver = None;
        self.library_worker_receiver = None;
        self.library_catalog_error = None;
        self.execution.reset();
        self.document = document;
        self.validation_issues.clear();
        self.prepared_request = None;
        self.prepared_fingerprint = None;
        self.candidate_preview = None;
        self.candidate_preview_fingerprint = None;
        self.embedded_plot = None;
        self.kithe_plot = EquilibriumGuiKiThePlotWindow::default();
        self.execution_control = None;
        self.progress_receiver = None;
        self.last_progress = None;
        self.live_diagnostic_events.clear();
        self.hidden_plot_series.clear();
        self.status = "Document loaded; runtime state reset to Idle".into();
        Ok(())
    }

    /// Prepares a request without touching the repository or starting a solve.
    pub fn prepare_request(&mut self) -> Result<(), EquilibriumGuiRequestError> {
        self.validation_issues.clear();
        let validated = match self.document.validate_for_run() {
            Ok(config) => config,
            Err(report) => {
                self.validation_issues = report.issues;
                self.prepared_request = None;
                self.prepared_fingerprint = None;
                self.status = "Cannot prepare request: fix validation errors".into();
                return Err(EquilibriumGuiRequestError::FeatureUnavailable(
                    "invalid GUI document",
                ));
            }
        };
        self.prepare_validated_request(validated)
    }

    fn prepare_validated_request(
        &mut self,
        validated: ValidatedEquilibriumGuiConfig,
    ) -> Result<(), EquilibriumGuiRequestError> {
        // The application path uses the facade. The legacy request builder is
        // retained only for compatibility tests and low-level diagnostics.
        let request = build_equilibrium_facade_request(validated, None)?;
        let EquilibriumGuiSolveRequest::Facade(builder) = &request;
        if let Err(error) = builder.validate_element_inventory() {
            self.validation_issues.push(ValidationIssue {
                    field: "inventory.amounts".into(),
                    kind: crate::gui::equilibrium_gui_model::ValidationIssueKind::Incompatible,
                    message: format!(
                        "element inventory is not representable by the declared species universe: {error}"
                    ),
                });
            self.prepared_request = None;
            self.prepared_fingerprint = None;
            self.status = "Cannot prepare request: element inventory is not representable".into();
            return Err(error.into());
        }
        self.prepared_fingerprint = Some(self.document_fingerprint());
        self.prepared_request = Some(request);
        self.status = "Canonical request prepared; solver worker is not started".into();
        Ok(())
    }

    #[cfg(test)]
    pub(crate) fn prepared_request(&self) -> Option<&EquilibriumGuiSolveRequest> {
        self.prepared_request.as_ref()
    }

    #[cfg(test)]
    pub(crate) fn validation_issues(&self) -> &[ValidationIssue] {
        &self.validation_issues
    }

    pub fn prepared_request_is_current(&self) -> bool {
        self.prepared_fingerprint == Some(self.document_fingerprint())
    }

    /// Performs a repository-backed element preview for the current document.
    /// The caller should invoke this from a worker because real catalogs can
    /// contain many thousands of records.
    pub fn preview_candidates(
        &mut self,
        repository: Arc<ThermoRepository>,
    ) -> Result<(), EquilibriumGuiRequestError> {
        self.validation_issues.clear();
        let validated = match self.document.validate() {
            Ok(config) => config,
            Err(report) => {
                self.validation_issues = report.issues;
                self.candidate_preview = None;
                self.candidate_preview_fingerprint = None;
                return Err(EquilibriumGuiRequestError::FeatureUnavailable(
                    "invalid GUI document",
                ));
            }
        };
        let report = select_equilibrium_candidates(&validated, repository)?;
        self.candidate_preview = Some(EquilibriumGuiCandidatePreview::from_report(&report));
        self.candidate_preview_fingerprint = Some(self.candidate_query_fingerprint());
        self.status =
            "Candidate preview accepted; assign candidates to phases before running".into();
        Ok(())
    }

    pub fn candidate_preview(&self) -> Option<&EquilibriumGuiCandidatePreview> {
        (self.candidate_preview_fingerprint == Some(self.candidate_query_fingerprint()))
            .then_some(self.candidate_preview.as_ref())
            .flatten()
    }

    /// Starts local-catalog candidate discovery without blocking egui.
    pub fn start_candidate_preview(&mut self) -> bool {
        if self.candidate_worker_receiver.is_some() {
            return false;
        }
        let validated = match self.document.validate() {
            Ok(config) => config,
            Err(report) => {
                self.validation_issues = report.issues;
                self.status = "Cannot preview candidates: fix validation errors".into();
                return false;
            }
        };
        if !matches!(
            &validated.inventory,
            crate::gui::equilibrium_gui_model::ValidatedInventory::ElementCandidates { .. }
        ) {
            self.status = "Candidate preview requires element inventory mode".into();
            return false;
        }
        let fingerprint = self.candidate_query_fingerprint();
        let (sender, receiver) = mpsc::channel();
        self.candidate_worker_receiver = Some(receiver);
        self.status = "Loading local catalog and selecting candidates".into();
        thread::spawn(move || {
            let event = match ThermoData::try_new_fresh() {
                Ok(data) => match select_equilibrium_candidates(&validated, data.repository) {
                    Ok(report) => EquilibriumGuiCandidateWorkerEvent::Completed {
                        fingerprint,
                        preview: EquilibriumGuiCandidatePreview::from_report(&report),
                    },
                    Err(error) => EquilibriumGuiCandidateWorkerEvent::Failed {
                        fingerprint,
                        error: error.to_string(),
                    },
                },
                Err(error) => EquilibriumGuiCandidateWorkerEvent::Failed {
                    fingerprint,
                    error: format!("thermochemistry repository loading failed: {error}"),
                },
            };
            let _ = sender.send(event);
        });
        true
    }

    fn poll_candidate_worker(&mut self) {
        let Some(receiver) = self.candidate_worker_receiver.take() else {
            return;
        };
        match receiver.try_recv() {
            Ok(EquilibriumGuiCandidateWorkerEvent::Completed {
                fingerprint,
                preview,
            }) if fingerprint == self.candidate_query_fingerprint() => {
                self.candidate_preview = Some(preview);
                self.candidate_preview_fingerprint = Some(fingerprint);
                self.status =
                    "Candidate preview accepted; assign candidates to phases before running".into();
            }
            Ok(EquilibriumGuiCandidateWorkerEvent::Failed { fingerprint, error })
                if fingerprint == self.candidate_query_fingerprint() =>
            {
                self.status = format!("Candidate preview failed: {error}");
            }
            Ok(_) => {
                self.status = "Discarded candidate preview from an edited document".into();
            }
            Err(mpsc::TryRecvError::Empty) => {
                self.candidate_worker_receiver = Some(receiver);
            }
            Err(mpsc::TryRecvError::Disconnected) => {
                self.status = "Candidate preview worker disconnected".into();
            }
        }
    }

    pub fn cancel_candidate_preview(&mut self) -> bool {
        if self.candidate_worker_receiver.take().is_some() {
            self.status = "Candidate preview cancelled; late output will be discarded".into();
            true
        } else {
            false
        }
    }

    /// Starts repository catalog discovery without blocking the egui thread.
    /// The catalog is display metadata only; solving still owns its own
    /// repository snapshot and remains transactional.
    pub fn start_library_catalog_load(&mut self) -> bool {
        if self.library_worker_receiver.is_some() || self.available_libraries.is_some() {
            return false;
        }
        let (sender, receiver) = mpsc::channel();
        self.library_worker_receiver = Some(receiver);
        self.library_catalog_error = None;
        self.status = "Loading thermochemical library choices".into();
        thread::spawn(move || {
            let event = match ThermoData::try_new_fresh() {
                Ok(data) => EquilibriumGuiLibraryWorkerEvent::Loaded {
                    libraries: normalize_library_choices(data.repository.thermo_libs.as_ref()),
                },
                Err(error) => EquilibriumGuiLibraryWorkerEvent::Failed {
                    error: format!("thermochemistry repository loading failed: {error}"),
                },
            };
            let _ = sender.send(event);
        });
        true
    }

    fn poll_library_worker(&mut self) {
        let Some(receiver) = self.library_worker_receiver.take() else {
            return;
        };
        match receiver.try_recv() {
            Ok(EquilibriumGuiLibraryWorkerEvent::Loaded { libraries }) => {
                if self.library_picker.is_empty() {
                    if let Some(first) = libraries.first() {
                        self.library_picker = first.clone();
                    }
                }
                self.available_libraries = Some(libraries);
                self.library_catalog_error = None;
                self.status = "Thermochemical library choices loaded".into();
            }
            Ok(EquilibriumGuiLibraryWorkerEvent::Failed { error }) => {
                self.library_catalog_error = Some(error.clone());
                self.status = format!("Library catalog failed: {error}");
            }
            Err(mpsc::TryRecvError::Empty) => {
                self.library_worker_receiver = Some(receiver);
            }
            Err(mpsc::TryRecvError::Disconnected) => {
                let error = "library catalog worker disconnected".to_string();
                self.library_catalog_error = Some(error.clone());
                self.status = format!("Library catalog failed: {error}");
            }
        }
    }

    fn library_catalog_status_text(&self) -> String {
        match self.available_libraries.as_ref() {
            Some(libraries) => format!("Local catalog: {} libraries loaded", libraries.len()),
            None if self.library_worker_receiver.is_some() => "Local catalog: loading".to_string(),
            None if self.library_catalog_error.is_some() => {
                "Local catalog: unavailable".to_string()
            }
            None => "Local catalog: not loaded".to_string(),
        }
    }

    /// Assigns one selected exact record to the currently chosen phase row.
    /// The initial amount is visible and editable in the phase editor; it is
    /// never inferred from catalog metadata.
    pub fn assign_candidate_to_target_phase(&mut self, record_key: &str) -> bool {
        let source_library = self.candidate_preview().and_then(|preview| {
            preview
                .rows()
                .iter()
                .find(|row| row.record_key() == Some(record_key))
                .map(|row| row.library().to_string())
        });
        let EquilibriumInventoryDraft::ElementCandidates { assignments, .. } =
            &mut self.document.config.inventory
        else {
            return false;
        };
        let Some(phase) = assignments
            .iter_mut()
            .find(|phase| phase.id == self.candidate_target_phase)
        else {
            return false;
        };
        if phase
            .components
            .iter()
            .any(|component| component.substance == record_key)
        {
            return false;
        }
        phase.components.push(ComponentDraft {
            substance: record_key.to_string(),
            initial_moles: "1.0".into(),
            source_library,
        });
        self.invalidate_prepared_request();
        true
    }

    pub fn unassign_candidate(&mut self, record_key: &str) -> bool {
        let EquilibriumInventoryDraft::ElementCandidates { assignments, .. } =
            &mut self.document.config.inventory
        else {
            return false;
        };
        let mut removed = false;
        for phase in assignments {
            let before = phase.components.len();
            phase
                .components
                .retain(|component| component.substance != record_key);
            removed |= before != phase.components.len();
        }
        if removed {
            self.invalidate_prepared_request();
        }
        removed
    }

    /// Returns the editable initial amount for an assigned candidate.
    pub fn candidate_initial_moles(&self, record_key: &str) -> Option<&str> {
        let EquilibriumInventoryDraft::ElementCandidates { assignments, .. } =
            &self.document.config.inventory
        else {
            return None;
        };
        assignments
            .iter()
            .flat_map(|phase| phase.components.iter())
            .find(|component| component.substance == record_key)
            .map(|component| component.initial_moles.as_str())
    }

    /// Updates an assigned candidate's initial amount without parsing it in
    /// the view. Numeric validation remains centralized in the document
    /// validator, so partially typed values can be edited normally.
    pub fn set_candidate_initial_moles(
        &mut self,
        record_key: &str,
        initial_moles: impl Into<String>,
    ) -> bool {
        let initial_moles = initial_moles.into();
        let EquilibriumInventoryDraft::ElementCandidates { assignments, .. } =
            &mut self.document.config.inventory
        else {
            return false;
        };
        let Some(component) = assignments
            .iter_mut()
            .flat_map(|phase| phase.components.iter_mut())
            .find(|component| component.substance == record_key)
        else {
            return false;
        };
        if component.initial_moles == initial_moles {
            return false;
        }
        component.initial_moles = initial_moles;
        self.invalidate_prepared_request();
        true
    }

    fn candidate_query_fingerprint(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        match &self.document.config.inventory {
            EquilibriumInventoryDraft::ElementCandidates {
                elements,
                candidate_policy,
                ..
            } => {
                if let Ok(json) = serde_json::to_string(&(
                    elements,
                    candidate_policy,
                    &self.document.config.lookup,
                    &self.document.config.problem,
                )) {
                    json.hash(&mut hasher);
                }
            }
            EquilibriumInventoryDraft::ExplicitPhases { .. } => {
                "explicit-inventory".hash(&mut hasher);
            }
            EquilibriumInventoryDraft::ElementInventory { amounts, phases } => {
                if let Ok(json) = serde_json::to_string(&(
                    amounts,
                    phases,
                    &self.document.config.lookup,
                    &self.document.config.problem,
                )) {
                    json.hash(&mut hasher);
                }
            }
        }
        hasher.finish()
    }

    fn is_candidate_assigned(&self, record_key: Option<&str>) -> bool {
        let Some(record_key) = record_key else {
            return false;
        };
        match &self.document.config.inventory {
            EquilibriumInventoryDraft::ElementCandidates { assignments, .. } => assignments
                .iter()
                .flat_map(|phase| phase.components.iter())
                .any(|component| component.substance == record_key),
            EquilibriumInventoryDraft::ExplicitPhases { .. } => false,
            EquilibriumInventoryDraft::ElementInventory { .. } => false,
        }
    }

    /// Builds an embedded plot from the accepted immutable snapshot only.
    /// Plot creation is display work and never invokes the equilibrium worker.
    pub fn open_embedded_plot(&mut self) -> Result<(), String> {
        let data = self.plot_data()?;
        self.embedded_plot = Some(data.to_embedded_plot_window());
        Ok(())
    }

    pub fn open_kithe_plot(&mut self) -> Result<(), String> {
        let data = self.plot_data()?;
        self.kithe_plot.open_from_data(&data)
    }

    /// Returns whether a result series is currently visible in plot windows.
    pub fn plot_series_visible(&self, label: &str) -> bool {
        !self.hidden_plot_series.contains(label)
    }

    /// Changes only display state; accepted solver results remain current.
    pub fn set_plot_series_visible(&mut self, label: impl Into<String>, visible: bool) {
        let label = label.into();
        if visible {
            self.hidden_plot_series.remove(&label);
        } else {
            self.hidden_plot_series.insert(label);
        }
    }

    fn plot_series_labels(&self) -> Vec<String> {
        let Some(snapshot) = self.result_snapshot() else {
            return Vec::new();
        };
        match self.document.config.postprocessing.result_basis {
            GuiResultBasis::ComponentMoles | GuiResultBasis::MoleFractions => {
                snapshot.component_labels().to_vec()
            }
            GuiResultBasis::PhaseTotals => snapshot.phase_labels().to_vec(),
        }
    }

    fn plot_data(&self) -> Result<EquilibriumGuiPlotData, String> {
        let Some(snapshot) = self.result_snapshot() else {
            return Err("no accepted equilibrium result to plot".into());
        };
        if !self.accepted_result_is_current() {
            return Err("accepted equilibrium result belongs to a previous document".into());
        }
        let data = EquilibriumGuiPlotData::from_snapshot(
            snapshot,
            self.document.config.postprocessing.result_basis,
        )?;
        let visible = data
            .column_labels()
            .filter(|label| self.plot_series_visible(label))
            .collect::<Vec<_>>();
        let data = data.retain_columns(visible)?;
        let data = match &self.document.config.postprocessing.resampling {
            GuiResamplingDraft::None => Ok(data),
            GuiResamplingDraft::Pchip {
                output_points,
                interpolation_space,
                clamp,
            } => {
                let output_points = output_points
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| "PCHIP display point count must be an integer".to_string())?;
                let space = match interpolation_space {
                    GuiInterpolationSpace::Linear => RustedSciThe::numerical::optimization::inter_n_extrapolate::InterpolationSpace::Linear,
                    GuiInterpolationSpace::Log => RustedSciThe::numerical::optimization::inter_n_extrapolate::InterpolationSpace::Log,
                };
                data.resample_pchip(output_points, space, *clamp)
            }
        }?;
        match self.document.config.postprocessing.y_scale {
            GuiPlotScale::Linear => Ok(data),
            GuiPlotScale::Log10 => data.with_log10_y_scale(),
        }
    }

    /// Opens a lifecycle ticket for a previously prepared current request.
    /// The caller owns the actual worker/executor and must return its outcome
    /// through [`Self::publish_outcome`] or [`Self::publish_failure`].
    pub fn begin_prepared_run(&mut self) -> Option<EquilibriumGuiRunTicket> {
        if !self.prepared_request_is_current() {
            self.status = "Prepared request is stale; prepare it again".into();
            return None;
        }
        let ticket = self.execution.begin(self.document_fingerprint());
        self.execution.mark_solving(ticket);
        self.status = "Solver worker is running".into();
        Some(ticket)
    }

    /// Starts one worker for the prepared canonical request.
    ///
    /// The request is moved into the thread. The worker sends exactly one
    /// terminal event; the egui thread performs the stale-fingerprint check
    /// and immutable snapshot conversion before publishing anything.
    pub fn start_prepared_run(&mut self) -> bool {
        if self.worker_receiver.is_some() {
            self.status = "A solver worker is already running".into();
            return false;
        }
        let Some(ticket) = self.begin_prepared_run() else {
            return false;
        };
        let Some(request) = self.prepared_request.take() else {
            self.publish_failure(ticket, "prepared request disappeared before worker start");
            return false;
        };
        let (progress_sender, progress_receiver) = mpsc::channel();
        let control = EquilibriumExecutionControl::new().with_progress_sink(move |event| {
            let _ = progress_sender.send(event);
        });
        let request = request.with_execution_control(control.clone());
        self.execution_control = Some(control);
        self.progress_receiver = Some(progress_receiver);
        self.last_progress = None;
        self.live_diagnostic_events.clear();
        let (sender, receiver) = mpsc::channel();
        self.worker_receiver = Some(receiver);
        let diagnostic_sender = sender.clone();
        let request = request.with_diagnostic_sink(move |event| {
            let _ = diagnostic_sender.send(EquilibriumGuiWorkerEvent::Diagnostic { ticket, event });
        });
        thread::spawn(move || {
            let event = match request.solve() {
                Ok(outcome) => EquilibriumGuiWorkerEvent::Completed { ticket, outcome },
                Err(error) => EquilibriumGuiWorkerEvent::Failed {
                    ticket,
                    error: error.to_string(),
                },
            };
            let _ = sender.send(event);
        });
        true
    }

    /// Drains terminal worker messages on the egui thread.
    pub fn poll_worker(&mut self) {
        let Some(receiver) = self.worker_receiver.take() else {
            return;
        };
        let mut terminal = false;
        let mut disconnected = false;
        loop {
            match receiver.try_recv() {
                Ok(EquilibriumGuiWorkerEvent::Diagnostic { ticket, event })
                    if self.execution.active_ticket() == Some(ticket) =>
                {
                    self.push_live_diagnostic(event);
                }
                Ok(EquilibriumGuiWorkerEvent::Diagnostic { .. }) => {}
                Ok(EquilibriumGuiWorkerEvent::Completed { ticket, outcome }) => {
                    self.publish_outcome(ticket, outcome);
                    self.execution_control = None;
                    self.progress_receiver = None;
                    terminal = true;
                    break;
                }
                Ok(EquilibriumGuiWorkerEvent::Failed { ticket, error }) => {
                    self.publish_failure(ticket, error);
                    self.execution_control = None;
                    self.progress_receiver = None;
                    terminal = true;
                    break;
                }
                Err(mpsc::TryRecvError::Empty) => break,
                Err(mpsc::TryRecvError::Disconnected) => {
                    disconnected = true;
                    break;
                }
            }
        }
        if !terminal {
            if disconnected {
                if let Some(ticket) = self.execution.active_ticket() {
                    self.publish_failure(ticket, "equilibrium worker disconnected");
                }
                self.execution_control = None;
                self.progress_receiver = None;
            } else {
                self.worker_receiver = Some(receiver);
            }
        }
    }

    fn push_live_diagnostic(&mut self, event: EquilibriumDiagnosticEvent) {
        const MAX_LIVE_EVENTS: usize = 64;
        if self.live_diagnostic_events.len() == MAX_LIVE_EVENTS {
            self.live_diagnostic_events.remove(0);
        }
        self.live_diagnostic_events
            .push(format_live_diagnostic_event(&event));
    }

    /// Drains non-terminal progress without blocking the egui thread.
    pub fn poll_progress(&mut self) {
        let Some(receiver) = self.progress_receiver.as_ref() else {
            return;
        };
        while let Ok(event) = receiver.try_recv() {
            self.last_progress = Some(event);
        }
    }

    pub fn last_progress(&self) -> Option<EquilibriumProgressEvent> {
        self.last_progress
    }

    /// Publishes an accepted worker outcome through the stale-result gate.
    pub fn publish_outcome(
        &mut self,
        ticket: EquilibriumGuiRunTicket,
        outcome: EquilibriumGuiSolveOutcome,
    ) -> EquilibriumGuiPublication {
        if ticket.fingerprint() != self.document_fingerprint() {
            self.execution.cancel(ticket);
            self.status = "Discarded result from an edited document".into();
            return EquilibriumGuiPublication::Stale;
        }
        let snapshot = match EquilibriumGuiResultSnapshot::from_outcome(outcome) {
            Ok(snapshot) => snapshot,
            Err(error) => return self.publish_failure(ticket, error),
        };
        let publication = self
            .execution
            .publish(EquilibriumGuiWorkerMessage::Completed {
                ticket,
                result: snapshot,
            });
        if publication == EquilibriumGuiPublication::Accepted {
            self.status = "Equilibrium result accepted".into();
        }
        publication
    }

    /// Publishes a worker failure without destroying the previous accepted
    /// snapshot.
    pub fn publish_failure(
        &mut self,
        ticket: EquilibriumGuiRunTicket,
        error: impl Into<String>,
    ) -> EquilibriumGuiPublication {
        if ticket.fingerprint() != self.document_fingerprint() {
            self.execution.cancel(ticket);
            self.status = "Discarded failure from an edited document".into();
            return EquilibriumGuiPublication::Stale;
        }
        let publication = self.execution.publish(EquilibriumGuiWorkerMessage::Failed {
            ticket,
            error: error.into(),
        });
        if publication == EquilibriumGuiPublication::Accepted {
            self.status = "Equilibrium worker failed".into();
        }
        publication
    }

    pub fn result_snapshot(&self) -> Option<&EquilibriumGuiResultSnapshot> {
        self.execution.accepted_result()
    }

    pub fn run_state(&self) -> EquilibriumGuiRunState {
        self.execution.state()
    }

    pub fn accepted_result_is_current(&self) -> bool {
        self.execution.result_matches(self.document_fingerprint())
    }

    pub fn last_error(&self) -> Option<&str> {
        self.execution.last_error()
    }

    pub fn cancel_run(&mut self) -> bool {
        let Some(ticket) = self.execution.active_ticket() else {
            return false;
        };
        let cancelled = self.execution.cancel(ticket);
        if cancelled {
            if let Some(control) = &self.execution_control {
                control.request_cancel();
            }
            self.status = "Cancellation requested; worker is winding down".into();
        }
        cancelled
    }

    pub fn document_fingerprint(&self) -> u64 {
        // Postprocessing is deliberately excluded: basis, PCHIP, visibility,
        // and plot target consume an accepted snapshot and never alter the
        // equilibrium request itself.
        let mut request_document = self.document.clone();
        request_document.config.postprocessing = Default::default();
        let mut hasher = DefaultHasher::new();
        if let Ok(json) = request_document.to_json() {
            json.hash(&mut hasher);
        }
        hasher.finish()
    }

    /// Renders the editor window. It is deliberately a normal egui view so it
    /// can be exercised by `egui_kittest` without launching a native window.
    pub fn show(&mut self, ctx: &egui::Context, open: &mut bool) {
        let request_fingerprint_before_frame = self.document_fingerprint();
        self.poll_candidate_worker();
        self.poll_library_worker();
        self.poll_progress();
        self.poll_worker();
        egui::Window::new("Chemical equilibrium")
            .open(open)
            .resizable(true)
            .default_size([760.0, 720.0])
            .show(ctx, |ui| {
                ui.heading("Chemical equilibrium");
                ui.label(
                    if matches!(
                        self.document.config.problem,
                        EquilibriumProblemDraft::FixedPh { .. }
                            | EquilibriumProblemDraft::FixedPhRange { .. }
                    ) {
                        "Production P,H workflow"
                    } else {
                        "Production P,T workflow"
                    },
                );
                ui.separator();
                ui.horizontal(|ui| {
                    for (tab, label) in [
                        (EquilibriumGuiTab::Setup, "Setup"),
                        (EquilibriumGuiTab::PhaseControl, "Phase control"),
                        (EquilibriumGuiTab::Libraries, "Libraries"),
                        (EquilibriumGuiTab::Solver, "Numerics"),
                        (EquilibriumGuiTab::Diagnostics, "Output"),
                        (EquilibriumGuiTab::Results, "Results"),
                    ] {
                        let key = match tab {
                            EquilibriumGuiTab::Setup => "tab.setup",
                            EquilibriumGuiTab::PhaseControl => "tab.phase_control",
                            EquilibriumGuiTab::Libraries => "tab.libraries",
                            EquilibriumGuiTab::Solver => "tab.numerics",
                            EquilibriumGuiTab::Diagnostics => "tab.output",
                            EquilibriumGuiTab::Results => "tab.results",
                        };
                        ui.selectable_value(&mut self.active_tab, tab, label)
                            .on_hover_text(help_tooltip(self.help_language, key));
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("Help language")
                        .on_hover_text(help_tooltip(self.help_language, "help.language"));
                    ui.selectable_value(
                        &mut self.help_language,
                        EquilibriumHelpLanguage::English,
                        "English",
                    )
                    .on_hover_text(help_tooltip(self.help_language, "language.english"));
                    ui.selectable_value(
                        &mut self.help_language,
                        EquilibriumHelpLanguage::Russian,
                        "Русский",
                    )
                    .on_hover_text(help_tooltip(self.help_language, "language.russian"));
                });
                let help_key = match self.active_tab {
                    EquilibriumGuiTab::Setup => "Setup",
                    EquilibriumGuiTab::PhaseControl => "Phase control",
                    EquilibriumGuiTab::Libraries => "Libraries",
                    EquilibriumGuiTab::Solver => "Numerics",
                    EquilibriumGuiTab::Diagnostics => "Output",
                    EquilibriumGuiTab::Results => "Results",
                };
                ui.collapsing("Help", |ui| {
                    ui.label(help_text(self.help_language, help_tab_key(help_key)));
                });
                match self.active_tab {
                    EquilibriumGuiTab::Setup => {
                        self.render_problem(ui);
                        self.render_inventory(ui);
                    }
                    EquilibriumGuiTab::PhaseControl => {
                        self.render_phase_policy(ui);
                    }
                    EquilibriumGuiTab::Libraries => {
                        self.render_lookup(ui);
                    }
                    EquilibriumGuiTab::Solver => self.render_solver(ui),
                    EquilibriumGuiTab::Diagnostics => {
                        self.render_diagnostics(ui);
                        self.render_postprocessing(ui);
                    }
                    EquilibriumGuiTab::Results => self.render_results(ui),
                }

                self.render_readiness_summary(ui);
                if matches!(
                    self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::Embedded | GuiPlotTarget::Both
                ) {
                    if ui
                        .button("Open embedded plot")
                        .on_hover_text(help_tooltip(self.help_language, "action.embedded_plot"))
                        .clicked()
                    {
                        if let Err(error) = self.open_embedded_plot() {
                            self.status = format!("Cannot open equilibrium plot: {error}");
                        }
                    }
                }
                if matches!(
                    self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::KiThePlot | GuiPlotTarget::Both
                ) {
                    if ui
                        .button("Open KiThePlot editor")
                        .on_hover_text(help_tooltip(self.help_language, "action.kithe_plot"))
                        .clicked()
                    {
                        if let Err(error) = self.open_kithe_plot() {
                            self.status = format!("Cannot open KiThePlot editor: {error}");
                        }
                    }
                }

                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .button("Validate document")
                        .on_hover_text(help_tooltip(self.help_language, "action.validate"))
                        .clicked()
                    {
                        self.validation_issues = match self.document.validate_for_run() {
                            Ok(_) => {
                                self.status = "Document is valid for a production request".into();
                                Vec::new()
                            }
                            Err(report) => {
                                self.status = "Document needs attention".into();
                                report.issues
                            }
                        };
                    }
                    if ui
                        .button("Prepare canonical request")
                        .on_hover_text(help_tooltip(self.help_language, "action.prepare"))
                        .clicked()
                    {
                        let _ = self.prepare_request();
                    }
                    if self.prepared_request_is_current()
                        && self.worker_receiver.is_none()
                        && ui
                            .button("Run prepared request")
                            .on_hover_text(help_tooltip(self.help_language, "action.run"))
                            .clicked()
                    {
                        self.start_prepared_run();
                    }
                });
                ui.label(&self.status);
                ui.label(format!("Run state: {:?}", self.run_state()));
                if let Some(progress) = self.last_progress {
                    ui.label(format_progress(progress));
                }
                if self.execution.active_ticket().is_some()
                    && !self.live_diagnostic_events.is_empty()
                {
                    ui.collapsing("Live phase lifecycle", |ui| {
                        egui::ScrollArea::vertical()
                            .max_height(180.0)
                            .show(ui, |ui| {
                                for event in &self.live_diagnostic_events {
                                    ui.label(event);
                                }
                            });
                    });
                }
                if self.execution.active_ticket().is_some()
                    && ui
                        .button("Cancel run")
                        .on_hover_text(help_tooltip(self.help_language, "action.cancel"))
                        .clicked()
                {
                    self.cancel_run();
                }
                if let Some(snapshot) = self.result_snapshot() {
                    ui.label(format!(
                        "Accepted result{}: {} point(s), {} component(s)",
                        if self.accepted_result_is_current() {
                            ""
                        } else {
                            " (previous document)"
                        },
                        snapshot.points().len(),
                        snapshot.component_labels().len()
                    ));
                }
                if let Some(fingerprint) = self.prepared_fingerprint {
                    let current = self.document_fingerprint() == fingerprint;
                    ui.label(if current {
                        "Prepared request matches current document"
                    } else {
                        "Prepared request is stale after an editor change"
                    });
                }
                for issue in self
                    .validation_issues
                    .iter()
                    .filter(|issue| !validation_field_has_local_section(&issue.field))
                {
                    ui.colored_label(
                        egui::Color32::from_rgb(210, 80, 70),
                        format!("{}: {}", issue.field, issue.message),
                    );
                }
            });
        if let Some(plot) = self.embedded_plot.as_mut() {
            plot.show(ctx);
            if !plot.visible {
                self.embedded_plot = None;
            }
        }
        self.kithe_plot.show(ctx);
        // Text fields and display-independent editor controls can change the
        // document without going through one dedicated button callback. A
        // frame-level comparison keeps prepared requests transactional.
        if self.document_fingerprint() != request_fingerprint_before_frame {
            self.invalidate_prepared_request();
        }
    }

    fn render_readiness_summary(&self, ui: &mut egui::Ui) {
        let (mode, pressure, reference_pressure, points) = match &self.document.config.problem {
            EquilibriumProblemDraft::FixedPt {
                pressure_pa,
                reference_pressure_pa,
                temperature,
            } => {
                let points = match temperature {
                    TemperatureDraft::Point { .. } => "1 point".to_owned(),
                    TemperatureDraft::Range { point_count, .. } => {
                        format!("{point_count} temperature points")
                    }
                };
                ("P,T", pressure_pa, reference_pressure_pa, points)
            }
            EquilibriumProblemDraft::FixedPh {
                pressure_pa,
                reference_pressure_pa,
                ..
            } => (
                "P,H",
                pressure_pa,
                reference_pressure_pa,
                "1 target enthalpy".to_owned(),
            ),
            EquilibriumProblemDraft::FixedPhRange {
                pressure_pa,
                reference_pressure_pa,
                point_count,
                ..
            } => (
                "P,H",
                pressure_pa,
                reference_pressure_pa,
                format!("{point_count} enthalpy targets"),
            ),
        };
        let (inventory_source, phase_count, component_count) = match &self.document.config.inventory
        {
            EquilibriumInventoryDraft::ExplicitPhases { phases } => (
                "explicit phases",
                phases.len(),
                phases
                    .iter()
                    .map(|phase| phase.components.len())
                    .sum::<usize>(),
            ),
            EquilibriumInventoryDraft::ElementCandidates { assignments, .. } => (
                "element candidates",
                assignments.len(),
                assignments
                    .iter()
                    .map(|phase| phase.components.len())
                    .sum::<usize>(),
            ),
            EquilibriumInventoryDraft::ElementInventory { phases, .. } => (
                "element inventory",
                phases.len(),
                phases
                    .iter()
                    .map(|phase| phase.components.len())
                    .sum::<usize>(),
            ),
        };
        ui.horizontal_wrapped(|ui| {
            ui.label(format!("Ready to prepare: {mode}"));
            ui.separator();
            ui.label(format!("P/P0: {pressure} / {reference_pressure} Pa"));
            ui.separator();
            ui.label(format!("Inventory: {inventory_source}"));
            ui.separator();
            ui.label(format!(
                "{phase_count} phase(s), {component_count} component(s)"
            ));
            ui.separator();
            ui.label(points);
        });
    }

    /// Shows validation feedback beside the editor section that owns the
    /// invalid field. The complete list remains below the command bar as a
    /// compact cross-tab summary.
    fn render_validation_issues_for_prefix(&self, ui: &mut egui::Ui, prefix: &str) {
        let issues = self
            .validation_issues
            .iter()
            .filter(|issue| issue.field.starts_with(prefix))
            .collect::<Vec<_>>();
        if issues.is_empty() {
            return;
        }

        ui.separator();
        for issue in issues {
            ui.colored_label(
                egui::Color32::from_rgb(210, 80, 70),
                format!("{}: {}", issue.field, issue.message),
            );
        }
    }

    fn render_problem(&mut self, ui: &mut egui::Ui) {
        egui::CollapsingHeader::new("Problem")
            .default_open(true)
            .show(ui, |ui| {
                let is_pt = matches!(
                    self.document.config.problem,
                    EquilibriumProblemDraft::FixedPt { .. }
                );
                egui::Frame::group(ui.style()).show(ui, |ui| {
                    ui.label("Calculation mode");
                    ui.horizontal(|ui| {
                        if ui
                            .selectable_label(is_pt, "P,T = const")
                            .on_hover_text(help_tooltip(self.help_language, "mode.pt"))
                            .clicked()
                            && !is_pt
                        {
                            self.document.config.problem = EquilibriumProblemDraft::default();
                            self.invalidate_prepared_request();
                        }
                        if ui
                            .selectable_label(!is_pt, "P,H = const")
                            .on_hover_text(help_tooltip(self.help_language, "mode.ph"))
                            .clicked()
                            && is_pt
                        {
                            self.document.config.problem = EquilibriumProblemDraft::FixedPh {
                                pressure_pa: "101325".into(),
                                reference_pressure_pa: "101325".into(),
                                target_enthalpy_j: "0".into(),
                                temperature_bounds: PhTemperatureBoundsDraft::default(),
                            };
                            self.invalidate_prepared_request();
                        }
                    });
                });
                if !is_pt {
                    let is_range = matches!(
                        self.document.config.problem,
                        EquilibriumProblemDraft::FixedPhRange { .. }
                    );
                    ui.horizontal(|ui| {
                        if ui
                            .selectable_label(!is_range, "Single target")
                            .clicked()
                            && is_range
                        {
                            set_ph_range_mode(&mut self.document.config.problem, false);
                            self.invalidate_prepared_request();
                        }
                        if ui
                            .selectable_label(is_range, "Target range")
                            .on_hover_text(help_tooltip(self.help_language, "problem.ph_range"))
                            .clicked()
                            && !is_range
                        {
                            set_ph_range_mode(&mut self.document.config.problem, true);
                            self.invalidate_prepared_request();
                        }
                    });
                }
                match &mut self.document.config.problem {
                    EquilibriumProblemDraft::FixedPt {
                        pressure_pa,
                        reference_pressure_pa,
                        temperature,
                    } => {
                        labeled_text_with_language(
                            ui,
                            "Pressure [Pa]",
                            pressure_pa,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Reference pressure [Pa]",
                            reference_pressure_pa,
                            self.help_language,
                        );
                        render_temperature(ui, temperature, self.help_language);
                    }
                    EquilibriumProblemDraft::FixedPh {
                        pressure_pa,
                        reference_pressure_pa,
                        target_enthalpy_j,
                        temperature_bounds,
                    } => {
                        labeled_text_with_language(
                            ui,
                            "Pressure [Pa]",
                            pressure_pa,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Reference pressure [Pa]",
                            reference_pressure_pa,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Target total enthalpy [J]",
                            target_enthalpy_j,
                            self.help_language,
                        );
                        render_ph_temperature_bounds(ui, temperature_bounds, self.help_language);
                        ui.label(
                            "The P,H solve uses the common selected thermochemistry interval; "
                                .to_string(),
                        );
                    }
                    EquilibriumProblemDraft::FixedPhRange {
                        pressure_pa,
                        reference_pressure_pa,
                        start_enthalpy_j,
                        end_enthalpy_j,
                        point_count,
                        temperature_bounds,
                    } => {
                        labeled_text_with_language(
                            ui,
                            "Pressure [Pa]",
                            pressure_pa,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Reference pressure [Pa]",
                            reference_pressure_pa,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Start total enthalpy [J]",
                            start_enthalpy_j,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "End total enthalpy [J]",
                            end_enthalpy_j,
                            self.help_language,
                        );
                        labeled_text_with_language(
                            ui,
                            "Solved points",
                            point_count,
                            self.help_language,
                        );
                        render_ph_temperature_bounds(ui, temperature_bounds, self.help_language);
                        ui.label(
                            "Targets are solved in entered order; each accepted point seeds the next."
                                .to_owned(),
                        );
                    }
                }
                self.render_validation_issues_for_prefix(ui, "problem.");
                self.render_validation_issues_for_prefix(ui, "temperature.");
            });
    }

    fn render_inventory(&mut self, ui: &mut egui::Ui) {
        egui::CollapsingHeader::new("Components and phases")
            .default_open(true)
            .show(ui, |ui| {
                let mut changed = false;
                let explicit = matches!(
                    self.document.config.inventory,
                    EquilibriumInventoryDraft::ExplicitPhases { .. }
                );
                let candidates = matches!(
                    self.document.config.inventory,
                    EquilibriumInventoryDraft::ElementCandidates { .. }
                );
                let elemental = matches!(
                    self.document.config.inventory,
                    EquilibriumInventoryDraft::ElementInventory { .. }
                );
                egui::Frame::group(ui.style()).show(ui, |ui| {
                    ui.label("Inventory input");
                    ui.horizontal(|ui| {
                        if ui
                            .selectable_label(explicit, "Explicit species")
                            .on_hover_text(help_tooltip(self.help_language, "inventory.explicit"))
                            .clicked()
                            && !explicit
                        {
                            self.document.config.inventory = EquilibriumInventoryDraft::default();
                            self.invalidate_prepared_request();
                        }
                        if ui
                            .selectable_label(candidates, "Find species by elements")
                            .on_hover_text(help_tooltip(self.help_language, "inventory.elements"))
                            .clicked()
                            && !candidates
                        {
                            self.document.config.inventory =
                                EquilibriumInventoryDraft::ElementCandidates {
                                    elements: vec!["C".into(), "H".into(), "O".into()],
                                    candidate_policy: Default::default(),
                                    assignments: Vec::new(),
                                };
                            self.invalidate_prepared_request();
                        }
                        if ui
                            .selectable_label(elemental, "Element inventory")
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "inventory.element_inventory",
                            ))
                            .clicked()
                            && !elemental
                        {
                            self.document.config.inventory =
                                EquilibriumInventoryDraft::ElementInventory {
                                    amounts: vec![
                                        ElementAmountDraft {
                                            element: "H".into(),
                                            amount: "2.0".into(),
                                        },
                                        ElementAmountDraft {
                                            element: "O".into(),
                                            amount: "1.0".into(),
                                        },
                                    ],
                                    phases: vec![PhaseDraft {
                                        id: "gas".into(),
                                        physical_state: GuiPhysicalState::Gas,
                                        model: GuiPhaseModel::IdealGas,
                                        components: vec![
                                            ComponentDraft {
                                                substance: "H2".into(),
                                                initial_moles: "0.0".into(),
                                                source_library: None,
                                            },
                                            ComponentDraft {
                                                substance: "O2".into(),
                                                initial_moles: "0.0".into(),
                                                source_library: None,
                                            },
                                            ComponentDraft {
                                                substance: "H2O".into(),
                                                initial_moles: "0.0".into(),
                                                source_library: None,
                                            },
                                        ],
                                    }],
                                };
                            self.invalidate_prepared_request();
                        }
                        if ui
                            .button("Simple ideal-gas preset")
                            .on_hover_text(help_tooltip(self.help_language, "preset.ideal_gas"))
                            .clicked()
                        {
                            self.document = EquilibriumGuiDocument::simple_ideal_gas(["H2O"]);
                            self.invalidate_prepared_request();
                            self.status = "Simple ideal-gas preset applied".into();
                        }
                    });
                });
                match &mut self.document.config.inventory {
                    EquilibriumInventoryDraft::ExplicitPhases { phases }
                    | EquilibriumInventoryDraft::ElementCandidates {
                        assignments: phases,
                        ..
                    }
                    | EquilibriumInventoryDraft::ElementInventory { phases, .. } => {
                        let mut remove_phase = None;
                        let mut move_phase = None;
                        let phase_count = phases.len();
                        for (phase_index, phase) in phases.iter_mut().enumerate() {
                            // Phase IDs are validated as unique before a request is
                            // built, so they are a better widget scope than the
                            // current vector index. Reordering therefore keeps text
                            // edit state attached to the same phase.
                            let phase_key = editor_phase_key(phase, phase_index);
                            ui.push_id(("equilibrium-phase", phase_key.as_str()), |ui| {
                                ui.group(|ui| {
                                    ui.horizontal(|ui| {
                                        ui.label(format!("Phase '{}'", phase.id.trim()));
                                        if phase_index > 0
                                            && ui
                                                .button("Up")
                                                .on_hover_text(help_tooltip(
                                                    self.help_language,
                                                    "list.up",
                                                ))
                                                .clicked()
                                        {
                                            move_phase = Some((phase_index, phase_index - 1));
                                        }
                                        if phase_index + 1 < phase_count
                                            && ui
                                                .button("Down")
                                                .on_hover_text(help_tooltip(
                                                    self.help_language,
                                                    "list.down",
                                                ))
                                                .clicked()
                                        {
                                            move_phase = Some((phase_index, phase_index + 1));
                                        }
                                        if ui
                                            .button("Remove")
                                            .on_hover_text(help_tooltip(
                                                self.help_language,
                                                "list.remove",
                                            ))
                                            .clicked()
                                        {
                                            remove_phase = Some(phase_index);
                                        }
                                    });
                                    labeled_text_with_language(ui, "Phase id", &mut phase.id, self.help_language);
                                    ui.horizontal(|ui| {
                                        ui.label("Physical state").on_hover_text(help_tooltip(
                                            self.help_language,
                                            "inventory.state",
                                        ));
                                        for (label, value) in [
                                            ("Gas", GuiPhysicalState::Gas),
                                            ("Liquid", GuiPhysicalState::Liquid),
                                            ("Solid", GuiPhysicalState::Solid),
                                        ] {
                                            ui.selectable_value(
                                                &mut phase.physical_state,
                                                value,
                                                label,
                                            )
                                            .on_hover_text(help_option_tooltip(
                                                self.help_language,
                                                match value {
                                                    GuiPhysicalState::Gas => "state.gas",
                                                    GuiPhysicalState::Liquid => "state.liquid",
                                                    GuiPhysicalState::Solid => "state.solid",
                                                    GuiPhysicalState::Condensed => "state.solid",
                                                },
                                            ));
                                        }
                                    });
                                    ui.horizontal(|ui| {
                                        ui.label("Model").on_hover_text(help_tooltip(
                                            self.help_language,
                                            "inventory.model",
                                        ));
                                        ui.selectable_value(
                                            &mut phase.model,
                                            GuiPhaseModel::IdealGas,
                                            "Ideal gas",
                                        )
                                        .on_hover_text(
                                            help_option_tooltip(
                                                self.help_language,
                                                "model.ideal_gas",
                                            ),
                                        );
                                        ui.selectable_value(
                                            &mut phase.model,
                                            GuiPhaseModel::IdealSolution,
                                            "Ideal solution",
                                        )
                                        .on_hover_text(
                                            help_option_tooltip(
                                                self.help_language,
                                                "model.ideal_solution",
                                            ),
                                        );
                                        ui.selectable_value(
                                            &mut phase.model,
                                            GuiPhaseModel::PureCondensed,
                                            "Pure condensed",
                                        )
                                        .on_hover_text(
                                            help_option_tooltip(
                                                self.help_language,
                                                "model.pure_condensed",
                                            ),
                                        );
                                    });
                                    let mut remove_component = None;
                                    let mut move_component = None;
                                    let component_count = phase.components.len();
                                    for (component_index, component) in
                                        phase.components.iter_mut().enumerate()
                                    {
                                        // Substance keys are unique inside a
                                        // validated phase. The index is only a
                                        // deterministic fallback while a row is
                                        // still empty or temporarily duplicated.
                                        let component_key = editor_component_key(
                                            &phase_key,
                                            component,
                                            component_index,
                                        );
                                        ui.push_id(
                                            ("equilibrium-component", component_key.as_str()),
                                            |ui| {
                                                ui.horizontal(|ui| {
                                                    labeled_text_with_language(
                                                        ui,
                                                        "Substance",
                                                        &mut component.substance,
                                                        self.help_language,
                                                    );
                                                    if !elemental {
                                                        labeled_text_with_language(
                                                            ui,
                                                            "Moles",
                                                            &mut component.initial_moles,
                                                            self.help_language,
                                                        );
                                                    }
                                                    if let Some(source_library) =
                                                        &component.source_library
                                                    {
                                                        ui.label(format!(
                                                            "pinned: {source_library}"
                                                        ));
                                                    }
                                                    if component_index > 0
                                                        && ui
                                                            .button("Up")
                                                            .on_hover_text(help_tooltip(
                                                                self.help_language,
                                                                "list.up",
                                                            ))
                                                            .clicked()
                                                    {
                                                        move_component = Some((
                                                            component_index,
                                                            component_index - 1,
                                                        ));
                                                    }
                                                    if component_index + 1 < component_count
                                                        && ui
                                                            .button("Down")
                                                            .on_hover_text(help_tooltip(
                                                                self.help_language,
                                                                "list.down",
                                                            ))
                                                            .clicked()
                                                    {
                                                        move_component = Some((
                                                            component_index,
                                                            component_index + 1,
                                                        ));
                                                    }
                                                    if ui
                                                        .button("Remove")
                                                        .on_hover_text(help_tooltip(
                                                            self.help_language,
                                                            "list.remove",
                                                        ))
                                                        .clicked()
                                                    {
                                                        remove_component = Some(component_index);
                                                    }
                                                });
                                            },
                                        );
                                    }
                                    if ui
                                        .button("Add component")
                                        .on_hover_text(help_tooltip(
                                            self.help_language,
                                            "list.add_component",
                                        ))
                                        .clicked()
                                    {
                                        phase.components.push(Default::default());
                                        changed = true;
                                    }
                                    if let Some(index) = remove_component {
                                        phase.components.remove(index);
                                        changed = true;
                                    } else if let Some((from, to)) = move_component {
                                        phase.components.swap(from, to);
                                        changed = true;
                                    }
                                });
                            });
                        }
                        if ui
                            .button("Add phase")
                            .on_hover_text(help_tooltip(self.help_language, "list.add_phase"))
                            .clicked()
                        {
                            phases.push(Default::default());
                            changed = true;
                        }
                        if let Some(index) = remove_phase {
                            phases.remove(index);
                            changed = true;
                        } else if let Some((from, to)) = move_phase {
                            phases.swap(from, to);
                            changed = true;
                        }
                        if let EquilibriumInventoryDraft::ElementCandidates {
                            elements,
                            candidate_policy,
                            assignments,
                        } = &mut self.document.config.inventory
                        {
                            ui.label("Candidate preview is required before phase assignment");
                            let element_count = elements.len();
                            let mut remove_element = None;
                            for (index, element) in elements.iter_mut().enumerate() {
                                // Element symbols are unique after validation; the
                                // index keeps the editor deterministic for an
                                // incomplete/duplicated draft.
                                let element_key = editor_element_key(element, index);
                                ui.push_id(("equilibrium-element", element_key.as_str()), |ui| {
                                    ui.horizontal(|ui| {
                                        labeled_text_with_tooltip(
                                            ui,
                                            "Element",
                                            element,
                                            "field.element",
                                            self.help_language,
                                        );
                                        if element_count > 1
                                            && ui
                                                .button("Remove")
                                                .on_hover_text(help_tooltip(
                                                    self.help_language,
                                                    "list.remove",
                                                ))
                                                .clicked()
                                        {
                                            remove_element = Some(index);
                                        }
                                    });
                                });
                            }
                            if ui
                                .button("Add element")
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "list.add_element",
                                ))
                                .clicked()
                            {
                                elements.push(String::new());
                                changed = true;
                            }
                            if let Some(index) = remove_element {
                                elements.remove(index);
                                changed = true;
                            }
                            ui.horizontal(|ui| {
                                ui.label("Element matching").on_hover_text(help_tooltip(
                                    self.help_language,
                                    "candidate.matching",
                                ));
                                ui.selectable_value(
                                &mut candidate_policy.element_mode,
                                crate::gui::equilibrium_gui_model::GuiElementSearchMode::SubsetOf,
                                "Subset of",
                            ).on_hover_text(help_option_tooltip(self.help_language, "matching.subset"));
                                ui.selectable_value(
                                    &mut candidate_policy.element_mode,
                                    crate::gui::equilibrium_gui_model::GuiElementSearchMode::Exact,
                                    "Exact set",
                                ).on_hover_text(help_option_tooltip(self.help_language, "matching.exact"));
                            });
                            ui.horizontal(|ui| {
                                ui.label("Allowed physical states")
                                    .on_hover_text(help_tooltip(
                                        self.help_language,
                                        "candidate.states",
                                    ));
                                for (label, state, tooltip_key) in [
                                    ("Gas", GuiPhysicalState::Gas, "candidate.state.gas"),
                                    ("Liquid", GuiPhysicalState::Liquid, "candidate.state.liquid"),
                                    ("Solid", GuiPhysicalState::Solid, "candidate.state.solid"),
                                    (
                                        "Condensed",
                                        GuiPhysicalState::Condensed,
                                        "candidate.state.condensed",
                                    ),
                                ] {
                                    let mut enabled =
                                        candidate_policy.physical_states.contains(&state);
                                    if ui
                                        .checkbox(&mut enabled, label)
                                        .on_hover_text(help_tooltip(
                                            self.help_language,
                                            tooltip_key,
                                        ))
                                        .changed()
                                    {
                                        if enabled {
                                            if !candidate_policy.physical_states.contains(&state) {
                                                candidate_policy.physical_states.push(state);
                                            }
                                        } else {
                                            candidate_policy
                                                .physical_states
                                                .retain(|item| *item != state);
                                        }
                                        changed = true;
                                    }
                                }
                            });
                            labeled_text_with_language(
                                ui,
                                "Candidate temperature lower [K]",
                                &mut candidate_policy.temperature_lower_k,
                                self.help_language,
                            );
                            labeled_text_with_language(
                                ui,
                                "Candidate temperature upper [K]",
                                &mut candidate_policy.temperature_upper_k,
                                self.help_language,
                            );
                            labeled_text_with_language(
                                ui,
                                "Max candidates",
                                &mut candidate_policy.max_candidates,
                                self.help_language,
                            );
                            ui.label(format!(
                                "Confirmed phase assignments: {}",
                                assignments.len()
                            ));
                        }
                        if let EquilibriumInventoryDraft::ElementInventory { amounts, .. } =
                            &mut self.document.config.inventory
                        {
                            ui.separator();
                            ui.label("Physical elemental totals [mol-atom]");
                            let amount_count = amounts.len();
                            let mut remove_amount = None;
                            for (index, amount) in amounts.iter_mut().enumerate() {
                                ui.push_id(("equilibrium-element-amount", index), |ui| {
                                    ui.horizontal(|ui| {
                                        labeled_text_with_tooltip(
                                            ui,
                                            "Element",
                                            &mut amount.element,
                                            "field.element",
                                            self.help_language,
                                        );
                                        labeled_text_with_language(
                                            ui,
                                            "Amount [mol-atom]",
                                            &mut amount.amount,
                                            self.help_language,
                                        );
                                        if amount_count > 1
                                            && ui
                                                .button("Remove")
                                                .on_hover_text(help_tooltip(
                                                    self.help_language,
                                                    "list.remove",
                                                ))
                                                .clicked()
                                        {
                                            remove_amount = Some(index);
                                        }
                                    });
                                });
                            }
                            if ui
                                .button("Add element total")
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "inventory.add_element_total",
                                ))
                                .clicked()
                            {
                                amounts.push(Default::default());
                            }
                            if let Some(index) = remove_amount {
                                amounts.remove(index);
                            }
                            ui.label("Species and phases above define the calculation universe; these totals define b. Component moles are ignored in this mode.");
                        }
                    }
                }
                self.render_candidate_preview(ui);
                if matches!(
                    self.document.config.inventory,
                    EquilibriumInventoryDraft::ElementCandidates { .. }
                ) {
                    ui.horizontal(|ui| {
                        if self.candidate_worker_receiver.is_some() {
                            ui.label("Candidate worker is running");
                            if ui
                                .button("Cancel candidate preview")
                                .on_hover_text(help_tooltip(self.help_language, "candidate.cancel"))
                                .clicked()
                            {
                                self.cancel_candidate_preview();
                            }
                        } else if self.candidate_preview().is_none()
                            && ui
                                .button("Preview candidates")
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "candidate.preview",
                                ))
                                .clicked()
                        {
                            self.start_candidate_preview();
                        }
                    });
                }
                if changed {
                    self.invalidate_prepared_request();
                }
            });
    }

    fn render_candidate_preview(&mut self, ui: &mut egui::Ui) {
        let Some(preview) = self.candidate_preview() else {
            return;
        };
        let requested_elements = preview.requested_elements().join(", ");
        let selected_count = preview.selected_count();
        let rejected_count = preview.rejected_count();
        let rows = preview.rows().to_vec();
        let phase_ids = match &self.document.config.inventory {
            EquilibriumInventoryDraft::ElementCandidates { assignments, .. } => assignments
                .iter()
                .map(|phase| phase.id.clone())
                .collect::<Vec<_>>(),
            EquilibriumInventoryDraft::ExplicitPhases { .. } => Vec::new(),
            EquilibriumInventoryDraft::ElementInventory { .. } => Vec::new(),
        };
        let mut target_phase = self.candidate_target_phase.clone();
        if !phase_ids.iter().any(|phase_id| phase_id == &target_phase) {
            if let Some(first_phase) = phase_ids.first() {
                target_phase = first_phase.clone();
            }
        }
        let mut pending_assignment = None;
        let mut pending_unassignment = None;
        let mut pending_amount = None;
        ui.separator();
        ui.label(format!(
            "Candidate preview for {}: {} selected, {} rejected",
            requested_elements, selected_count, rejected_count
        ));
        if phase_ids.is_empty() {
            ui.label("Add a phase assignment before assigning candidates");
        } else {
            ui.label("Target phase")
                .on_hover_text(help_tooltip(self.help_language, "candidate.target"));
            let target_phase_combo =
                egui::ComboBox::from_id_salt("equilibrium-candidate-target-phase")
                    .selected_text(&target_phase)
                    .show_ui(ui, |ui| {
                        for phase_id in &phase_ids {
                            ui.selectable_value(&mut target_phase, phase_id.clone(), phase_id)
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "candidate.target",
                                ));
                        }
                    });
            target_phase_combo
                .response
                .on_hover_text(help_tooltip(self.help_language, "candidate.target"));
        }
        egui::ScrollArea::vertical()
            .max_height(220.0)
            .show(ui, |ui| {
                egui::Grid::new("equilibrium-candidate-preview")
                    .striped(true)
                    .show(ui, |ui| {
                        for heading in [
                            "Use",
                            "Substance",
                            "Record key",
                            "Library",
                            "Physical state",
                            "Temperature",
                            "Assignment",
                            "Initial moles",
                            "Action",
                            "Decision",
                        ] {
                            ui.label(heading);
                        }
                        ui.end_row();
                        for row in &rows {
                            let assigned = self.is_candidate_assigned(row.record_key());
                            ui.label(if row.included() { "yes" } else { "no" });
                            ui.label(row.substance());
                            ui.label(row.record_key().unwrap_or("<not reported>"));
                            ui.label(row.library());
                            ui.label(format!("{:?}", row.physical_state()));
                            ui.label(format!("{:?}", row.temperature_support()));
                            ui.label(if assigned { "assigned" } else { "unassigned" });
                            if assigned {
                                let mut amount = self
                                    .candidate_initial_moles(row.record_key().unwrap_or_default())
                                    .unwrap_or_default()
                                    .to_string();
                                if ui
                                    .text_edit_singleline(&mut amount)
                                    .on_hover_text(help_tooltip(self.help_language, "field.moles"))
                                    .changed()
                                {
                                    pending_amount = row
                                        .record_key()
                                        .map(|record_key| (record_key.to_string(), amount));
                                }
                            } else {
                                ui.label("-");
                            }
                            if assigned && row.record_key().is_some() {
                                if ui
                                    .button("Unassign")
                                    .on_hover_text(help_tooltip(
                                        self.help_language,
                                        "list.unassign",
                                    ))
                                    .clicked()
                                {
                                    pending_unassignment = row.record_key().map(str::to_string);
                                }
                            } else if row.included()
                                && row.record_key().is_some()
                                && !phase_ids.is_empty()
                                && ui
                                    .button("Assign")
                                    .on_hover_text(help_tooltip(self.help_language, "list.assign"))
                                    .clicked()
                            {
                                pending_assignment = row.record_key().map(str::to_string);
                            } else {
                                ui.label("");
                            }
                            ui.label(
                                row.rejection()
                                    .map(|reason| format!("rejected: {reason:?}"))
                                    .unwrap_or_else(|| "selected".into()),
                            );
                            ui.end_row();
                        }
                    });
            });
        if target_phase != self.candidate_target_phase {
            self.candidate_target_phase = target_phase;
        }
        if let Some(record_key) = pending_assignment {
            self.assign_candidate_to_target_phase(&record_key);
        }
        if let Some(record_key) = pending_unassignment {
            self.unassign_candidate(&record_key);
        }
        if let Some((record_key, amount)) = pending_amount {
            self.set_candidate_initial_moles(&record_key, amount);
        }
        self.render_validation_issues_for_prefix(ui, "inventory.");
    }

    fn render_lookup(&mut self, ui: &mut egui::Ui) {
        ui.collapsing("Library lookup", |ui| {
            let mut changed = false;
            let available_libraries = self.available_libraries.clone();
            ui.label(self.library_catalog_status_text());
            if let Some(error) = self.library_catalog_error.as_deref() {
                ui.colored_label(
                    egui::Color32::from_rgb(190, 65, 55),
                    format!("Catalog error: {error}"),
                );
            }
            if let Some(libraries) = available_libraries.as_ref() {
                ui.horizontal(|ui| {
                    let catalog_combo = egui::ComboBox::from_label("Catalog library")
                        .selected_text(if self.library_picker.is_empty() {
                            "Select library"
                        } else {
                            self.library_picker.as_str()
                        })
                        .show_ui(ui, |ui| {
                            for library in libraries {
                                ui.selectable_value(
                                    &mut self.library_picker,
                                    library.clone(),
                                    library,
                                )
                                .on_hover_text(help_tooltip(self.help_language, "lookup.catalog"));
                            }
                        });
                    catalog_combo
                        .response
                        .on_hover_text(help_tooltip(self.help_language, "lookup.catalog"));
                });
            } else if self.library_worker_receiver.is_none()
                && ui
                    .button("Load local library choices")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.load_catalog"))
                    .clicked()
            {
                self.start_library_catalog_load();
            }
            let default_policy =
                matches!(self.document.config.lookup, EquilibriumLookupDraft::Default);
            ui.horizontal(|ui| {
                if ui
                    .selectable_label(default_policy, "Engine default")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.default"))
                    .clicked()
                    && !default_policy
                {
                    self.document.config.lookup = EquilibriumLookupDraft::Default;
                    self.invalidate_prepared_request();
                }
                if ui
                    .selectable_label(!default_policy, "Explicit policy")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.explicit"))
                    .clicked()
                    && default_policy
                {
                    self.document.config.lookup = EquilibriumLookupDraft::Explicit {
                        priority_libraries: Vec::new(),
                        permitted_libraries: Vec::new(),
                        explicit_search_instructions: Default::default(),
                        search_in_nist: false,
                    };
                    self.invalidate_prepared_request();
                }
            });
            if let EquilibriumLookupDraft::Explicit {
                priority_libraries,
                permitted_libraries,
                search_in_nist,
                ..
            } = &mut self.document.config.lookup
            {
                ui.label("Priority libraries (ordered)")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.priority"));
                let mut remove_priority = None;
                for (index, library) in priority_libraries.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        labeled_text_with_tooltip(
                            ui,
                            &format!("Priority {}", index + 1),
                            library,
                            "lookup.priority_entry",
                            self.help_language,
                        );
                        if ui
                            .button("Remove")
                            .on_hover_text(help_tooltip(self.help_language, "list.remove"))
                            .clicked()
                        {
                            remove_priority = Some(index);
                        }
                    });
                }
                if ui
                    .button("Add priority library")
                    .on_hover_text(help_tooltip(self.help_language, "list.add_library"))
                    .clicked()
                {
                    priority_libraries.push(if self.library_picker.is_empty() {
                        String::new()
                    } else {
                        self.library_picker.clone()
                    });
                    changed = true;
                }
                if let Some(index) = remove_priority {
                    priority_libraries.remove(index);
                    changed = true;
                }

                ui.separator();
                ui.label("Permitted libraries (closed candidate set)")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.permitted"));
                let mut remove_permitted = None;
                for (index, library) in permitted_libraries.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        labeled_text_with_tooltip(
                            ui,
                            &format!("Permitted {}", index + 1),
                            library,
                            "lookup.permitted_entry",
                            self.help_language,
                        );
                        if ui
                            .button("Remove")
                            .on_hover_text(help_tooltip(self.help_language, "list.remove"))
                            .clicked()
                        {
                            remove_permitted = Some(index);
                        }
                    });
                }
                if ui
                    .button("Add permitted library")
                    .on_hover_text(help_tooltip(self.help_language, "list.add_library"))
                    .clicked()
                {
                    permitted_libraries.push(if self.library_picker.is_empty() {
                        String::new()
                    } else {
                        self.library_picker.clone()
                    });
                    changed = true;
                }
                if let Some(index) = remove_permitted {
                    permitted_libraries.remove(index);
                    changed = true;
                }
                if ui
                    .checkbox(search_in_nist, "Allow online NIST fallback")
                    .on_hover_text(help_tooltip(self.help_language, "lookup.nist"))
                    .changed()
                {
                    changed = true;
                }
                ui.label("Library names are canonicalized and validated at request build time");
            }
            self.render_declared_component_lookup(ui);
            if changed {
                self.invalidate_prepared_request();
            }
            self.render_validation_issues_for_prefix(ui, "lookup.");
        });
    }

    /// Renders declared lookup instructions only. Resolved provenance belongs
    /// to an accepted result and must never be fabricated from this draft.
    fn render_declared_component_lookup(&self, ui: &mut egui::Ui) {
        let phases = match &self.document.config.inventory {
            EquilibriumInventoryDraft::ExplicitPhases { phases }
            | EquilibriumInventoryDraft::ElementCandidates {
                assignments: phases,
                ..
            }
            | EquilibriumInventoryDraft::ElementInventory { phases, .. } => phases,
        };
        ui.collapsing("Declared component lookup", |ui| {
            egui::Grid::new("equilibrium-declared-lookup")
                .striped(true)
                .show(ui, |ui| {
                    ui.label("Phase");
                    ui.label("Substance");
                    ui.label("Lookup instruction");
                    ui.end_row();
                    for phase in phases {
                        for component in &phase.components {
                            ui.label(if phase.id.trim().is_empty() {
                                "<unnamed phase>"
                            } else {
                                phase.id.trim()
                            });
                            ui.label(if component.substance.trim().is_empty() {
                                "<unnamed substance>"
                            } else {
                                component.substance.trim()
                            });
                            ui.label(
                                component
                                    .source_library
                                    .as_deref()
                                    .filter(|library| !library.trim().is_empty())
                                    .map(|library| format!("pinned: {library}"))
                                    .unwrap_or_else(|| "engine policy".to_owned()),
                            );
                            ui.end_row();
                        }
                    }
                });
        });
    }

    fn render_phase_policy(&mut self, ui: &mut egui::Ui) {
        ui.collapsing("Phase policy", |ui| {
            let fixed = matches!(
                self.document.config.phase_mode,
                EquilibriumPhaseModeDraft::FixedDeclared
            );
            ui.horizontal(|ui| {
                if ui
                    .selectable_label(fixed, "Fixed declared phases")
                    .on_hover_text(help_tooltip(self.help_language, "phase.fixed"))
                    .clicked()
                    && !fixed
                {
                    self.document.config.phase_mode = EquilibriumPhaseModeDraft::FixedDeclared;
                    self.invalidate_prepared_request();
                }
                if ui
                    .selectable_label(!fixed, "Bounded phase control")
                    .on_hover_text(help_tooltip(self.help_language, "phase.bounded"))
                    .clicked()
                    && fixed
                {
                    self.document.config.phase_mode = EquilibriumPhaseModeDraft::Bounded {
                        phase_epsilon: "1e-12".into(),
                        dg_create: "-1e-6".into(),
                        dg_keep: "1e-8".into(),
                        max_phase_iterations: "20".into(),
                        initial_phase_policy: GuiInitialPhasePolicyDraft::FromInitialMoles,
                    };
                    self.invalidate_prepared_request();
                }
            });
            if let EquilibriumPhaseModeDraft::Bounded {
                phase_epsilon,
                dg_create,
                dg_keep,
                max_phase_iterations,
                initial_phase_policy,
            } = &mut self.document.config.phase_mode
            {
                labeled_text_with_language(ui, "Phase epsilon", phase_epsilon, self.help_language);
                labeled_text_with_language(ui, "Creation driving force", dg_create, self.help_language);
                labeled_text_with_language(ui, "Keep driving force", dg_keep, self.help_language);
                labeled_text_with_language(ui, "Maximum phase iterations", max_phase_iterations, self.help_language);
                ui.label("Initial phase set").on_hover_text(help_tooltip(
                    self.help_language,
                    "phase.initial_set",
                ));
                let initial_phase_set_combo = egui::ComboBox::from_id_salt("equilibrium-initial-phase-set")
                    .selected_text(match initial_phase_policy {
                        GuiInitialPhasePolicyDraft::FromInitialMoles => "Positive inventory",
                        GuiInitialPhasePolicyDraft::AllDeclaredCandidates => {
                            "All declared candidates"
                        }
                    })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            initial_phase_policy,
                            GuiInitialPhasePolicyDraft::FromInitialMoles,
                            "Positive inventory",
                        )
                        .on_hover_text(help_tooltip(
                            self.help_language,
                            "phase.initial_positive",
                        ));
                        ui.selectable_value(
                            initial_phase_policy,
                            GuiInitialPhasePolicyDraft::AllDeclaredCandidates,
                            "All declared candidates",
                        )
                        .on_hover_text(help_tooltip(self.help_language, "phase.initial_all"));
                    });
                initial_phase_set_combo
                    .response
                    .on_hover_text(help_tooltip(self.help_language, "phase.initial_set"));
                ui.label(
                    "All declared candidates permits zero-inventory phases to appear through TPD; phase indices remain engine-owned",
                );
            }
            self.render_validation_issues_for_prefix(ui, "phase_mode.");
        });
    }

    fn render_solver(&mut self, ui: &mut egui::Ui) {
        let mut invalidate = false;
        ui.collapsing("Solver", |ui| {
            if matches!(
                self.document.config.problem,
                EquilibriumProblemDraft::FixedPh { .. }
                    | EquilibriumProblemDraft::FixedPhRange { .. }
            ) {
                let previous_mode = self.document.config.solver.ph_solve_mode;
                ui.label("P,H route")
                    .on_hover_text(help_tooltip(self.help_language, "solver.ph_route"));
                let ph_route_combo = egui::ComboBox::from_id_salt("equilibrium-ph-route")
                    .selected_text(match previous_mode {
                        GuiPhSolveMode::Auto => "Auto",
                        GuiPhSolveMode::Monolithic => "Monolithic",
                        GuiPhSolveMode::NestedTemperature => "Nested temperature",
                    })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut self.document.config.solver.ph_solve_mode,
                            GuiPhSolveMode::Auto,
                            "Auto",
                        )
                        .on_hover_text(help_tooltip(self.help_language, "solver.ph_auto"));
                        ui.selectable_value(
                            &mut self.document.config.solver.ph_solve_mode,
                            GuiPhSolveMode::Monolithic,
                            "Monolithic",
                        )
                        .on_hover_text(help_tooltip(self.help_language, "solver.ph_monolithic"));
                        ui.selectable_value(
                            &mut self.document.config.solver.ph_solve_mode,
                            GuiPhSolveMode::NestedTemperature,
                            "Nested temperature",
                        )
                        .on_hover_text(help_tooltip(self.help_language, "solver.ph_nested"));
                    });
                ph_route_combo
                    .response
                    .on_hover_text(help_tooltip(self.help_language, "solver.ph_route"));
                invalidate |= self.document.config.solver.ph_solve_mode != previous_mode;
                ui.separator();
            }
            ui.label("RST symbolic frontend")
                .on_hover_text(help_tooltip(self.help_language, "solver.rst_frontend"));
            let previous_frontend = self.document.config.solver.rst_symbolic_frontend;
            ui.horizontal(|ui| {
                ui.selectable_value(
                    &mut self.document.config.solver.rst_symbolic_frontend,
                    GuiRstSymbolicFrontend::ExprLegacy,
                    "ExprLegacy",
                )
                .on_hover_text(help_tooltip(self.help_language, "solver.rst_expr_legacy"));
                ui.selectable_value(
                    &mut self.document.config.solver.rst_symbolic_frontend,
                    GuiRstSymbolicFrontend::AtomView,
                    "AtomView",
                )
                .on_hover_text(help_tooltip(self.help_language, "solver.rst_atom_view"));
            });
            invalidate |= self.document.config.solver.rst_symbolic_frontend != previous_frontend;
            let selection = &mut self.document.config.solver.selection;
            let production = matches!(selection, EquilibriumSolverDraft::ProductionDefault);
            if ui
                .selectable_label(production, "Production default cascade")
                .on_hover_text(help_tooltip(self.help_language, "solver.production"))
                .clicked()
                && !production
            {
                *selection = EquilibriumSolverDraft::ProductionDefault;
            }
            let selected_backend = match selection {
                EquilibriumSolverDraft::ProductionDefault => "Production default cascade".into(),
                EquilibriumSolverDraft::SingleBackend { backend } => backend.label().to_string(),
                EquilibriumSolverDraft::CustomCascade { backends } => format!(
                    "Custom cascade ({} backend{})",
                    backends.len(),
                    if backends.len() == 1 { "" } else { "s" }
                ),
            };
            let concrete_backend_combo = egui::ComboBox::from_label("Concrete backend")
                .selected_text(selected_backend)
                .show_ui(ui, |ui| {
                    for backend in GuiSolverBackend::ALL {
                        ui.selectable_value(
                            selection,
                            EquilibriumSolverDraft::SingleBackend { backend },
                            backend.label(),
                        )
                        .on_hover_text(help_tooltip(self.help_language, "solver.backend"));
                    }
                });
            concrete_backend_combo
                .response
                .on_hover_text(help_tooltip(self.help_language, "solver.backend"));
            if ui
                .button("Use custom cascade")
                .on_hover_text(help_tooltip(self.help_language, "solver.custom"))
                .clicked()
                && !matches!(selection, EquilibriumSolverDraft::CustomCascade { .. })
            {
                *selection = EquilibriumSolverDraft::CustomCascade {
                    backends: vec![GuiSolverBackend::NativeNr, GuiSolverBackend::NativeLm],
                };
                invalidate = true;
            }
            if let EquilibriumSolverDraft::CustomCascade { backends } = selection {
                ui.label("Ordered fallback sequence");
                let mut remove_index = None;
                let mut move_up = None;
                let mut move_down = None;
                for index in 0..backends.len() {
                    let backend = backends[index];
                    ui.horizontal(|ui| {
                        ui.label(format!("{}.", index + 1));
                        let cascade_backend_combo =
                            egui::ComboBox::from_id_salt(("equilibrium-cascade", index))
                                .selected_text(backend.label())
                                .show_ui(ui, |ui| {
                                    for candidate in GuiSolverBackend::ALL {
                                        ui.selectable_value(
                                            &mut backends[index],
                                            candidate,
                                            candidate.label(),
                                        )
                                        .on_hover_text(
                                            help_tooltip(self.help_language, "solver.backend"),
                                        );
                                    }
                                });
                        cascade_backend_combo
                            .response
                            .on_hover_text(help_tooltip(self.help_language, "solver.backend"));
                        if ui
                            .small_button("Up")
                            .on_hover_text(help_tooltip(self.help_language, "list.up"))
                            .clicked()
                            && index > 0
                        {
                            move_up = Some(index);
                        }
                        if ui
                            .small_button("Down")
                            .on_hover_text(help_tooltip(self.help_language, "list.down"))
                            .clicked()
                            && index + 1 < backends.len()
                        {
                            move_down = Some(index);
                        }
                        if ui
                            .small_button("Remove")
                            .on_hover_text(help_tooltip(self.help_language, "list.remove"))
                            .clicked()
                        {
                            remove_index = Some(index);
                        }
                    });
                }
                if ui
                    .button("Add backend")
                    .on_hover_text(help_tooltip(self.help_language, "list.add_backend"))
                    .clicked()
                {
                    backends.push(GuiSolverBackend::NativeTr);
                    invalidate = true;
                }
                if let Some(index) = move_up {
                    backends.swap(index - 1, index);
                    invalidate = true;
                }
                if let Some(index) = move_down {
                    backends.swap(index, index + 1);
                    invalidate = true;
                }
                if let Some(index) = remove_index {
                    backends.remove(index);
                    invalidate = true;
                }
            }
            labeled_text_with_language(
                ui,
                "Tolerance override",
                &mut self.document.config.solver.overrides.tolerance,
                self.help_language,
            );
            labeled_text_with_language(
                ui,
                "Max iterations override",
                &mut self.document.config.solver.overrides.max_iterations,
                self.help_language,
            );
            let mut budget_override = self
                .document
                .config
                .solver
                .overrides
                .cascade_budget
                .is_some();
            if ui
                .checkbox(&mut budget_override, "Override cascade budget")
                .on_hover_text(help_tooltip(self.help_language, "solver.budget"))
                .changed()
            {
                self.document.config.solver.overrides.cascade_budget = if budget_override {
                    Some(GuiSolverCascadeBudgetDraft {
                        max_attempts: "2".into(),
                        max_iterations_per_attempt: "100".into(),
                        max_total_iterations: "200".into(),
                    })
                } else {
                    None
                };
            }
            if let Some(budget) = self
                .document
                .config
                .solver
                .overrides
                .cascade_budget
                .as_mut()
            {
                labeled_text_with_language(
                    ui,
                    "Cascade max attempts",
                    &mut budget.max_attempts,
                    self.help_language,
                );
                labeled_text_with_language(
                    ui,
                    "Cascade iterations per attempt",
                    &mut budget.max_iterations_per_attempt,
                    self.help_language,
                );
                labeled_text_with_language(
                    ui,
                    "Cascade total iterations",
                    &mut budget.max_total_iterations,
                    self.help_language,
                );
            }
            ui.checkbox(
                &mut self.document.config.solver.overrides.scaling_enabled,
                "Enable scaling",
            )
            .on_hover_text(help_tooltip(self.help_language, "solver.scaling"));
            let mut trace_override = self
                .document
                .config
                .solver
                .overrides
                .trace_seed_policy
                .is_some();
            if ui
                .checkbox(&mut trace_override, "Override trace-species seed policy")
                .on_hover_text(help_tooltip(self.help_language, "solver.trace_override"))
                .changed()
            {
                self.document.config.solver.overrides.trace_seed_policy = if trace_override {
                    Some(GuiTraceSeedPolicyDraft::Absolute {
                        floor: "1e-30".into(),
                    })
                } else {
                    None
                };
                invalidate = true;
            }
            if self
                .document
                .config
                .solver
                .overrides
                .trace_seed_policy
                .is_some()
            {
                let absolute = matches!(
                    self.document.config.solver.overrides.trace_seed_policy,
                    Some(GuiTraceSeedPolicyDraft::Absolute { .. })
                );
                ui.horizontal(|ui| {
                    ui.label("Trace seed strategy")
                        .on_hover_text(help_tooltip(self.help_language, "solver.trace_seed"));
                    if ui
                        .selectable_label(absolute, "Absolute floor")
                        .on_hover_text(help_tooltip(self.help_language, "solver.trace_absolute"))
                        .clicked()
                        && !absolute
                    {
                        self.document.config.solver.overrides.trace_seed_policy =
                            Some(GuiTraceSeedPolicyDraft::Absolute {
                                floor: "1e-30".into(),
                            });
                        invalidate = true;
                    }
                    if ui
                        .selectable_label(!absolute, "Relative to largest mole")
                        .on_hover_text(help_tooltip(self.help_language, "solver.trace_relative"))
                        .clicked()
                        && absolute
                    {
                        self.document.config.solver.overrides.trace_seed_policy =
                            Some(GuiTraceSeedPolicyDraft::RelativeToLargestInitialMole {
                                fraction: "1e-12".into(),
                                minimum_floor: "1e-30".into(),
                            });
                        invalidate = true;
                    }
                });
            }
            if let Some(policy) = self
                .document
                .config
                .solver
                .overrides
                .trace_seed_policy
                .as_mut()
            {
                match policy {
                    GuiTraceSeedPolicyDraft::Absolute { floor } => {
                        labeled_text_with_tooltip(
                            ui,
                            "Trace floor",
                            floor,
                            "field.trace_floor",
                            self.help_language,
                        );
                    }
                    GuiTraceSeedPolicyDraft::RelativeToLargestInitialMole {
                        fraction,
                        minimum_floor,
                    } => {
                        labeled_text_with_tooltip(
                            ui,
                            "Trace fraction",
                            fraction,
                            "field.trace_fraction",
                            self.help_language,
                        );
                        labeled_text_with_tooltip(
                            ui,
                            "Minimum trace floor",
                            minimum_floor,
                            "field.trace_minimum_floor",
                            self.help_language,
                        );
                    }
                }
            }
            self.render_validation_issues_for_prefix(ui, "solver.");
        });
        if invalidate {
            self.invalidate_prepared_request();
        }
    }

    fn render_diagnostics(&mut self, ui: &mut egui::Ui) {
        let bounded_phase_control = matches!(
            self.document.config.phase_mode,
            EquilibriumPhaseModeDraft::Bounded { .. }
        );
        let temperature_range = matches!(
            self.document.config.problem,
            EquilibriumProblemDraft::FixedPt {
                temperature: TemperatureDraft::Range { .. },
                ..
            }
        );
        ui.collapsing("Diagnostics", |ui| {
            let diagnostics = &mut self.document.config.diagnostics;
            ui.checkbox(&mut diagnostics.collect_timing, "Collect timing")
                .on_hover_text(help_tooltip(self.help_language, "diagnostics.timing"));
            if bounded_phase_control {
                ui.label("Phase lifecycle trace")
                    .on_hover_text(help_tooltip(self.help_language, "diagnostics.phase_trace"));
                let phase_trace_combo =
                    egui::ComboBox::from_id_salt("equilibrium-phase-lifecycle-trace")
                        .selected_text(match diagnostics.phase_lifecycle_trace {
                            GuiPhaseLifecycleTrace::Off => "Off",
                            GuiPhaseLifecycleTrace::Summary => "Summary",
                            GuiPhaseLifecycleTrace::PhaseLifecycle => "Lifecycle",
                            GuiPhaseLifecycleTrace::Detailed => "Detailed",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(
                                &mut diagnostics.phase_lifecycle_trace,
                                GuiPhaseLifecycleTrace::Off,
                                "Off",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "diagnostics.phase_off",
                            ));
                            ui.selectable_value(
                                &mut diagnostics.phase_lifecycle_trace,
                                GuiPhaseLifecycleTrace::Summary,
                                "Summary",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "diagnostics.phase_summary",
                            ));
                            ui.selectable_value(
                                &mut diagnostics.phase_lifecycle_trace,
                                GuiPhaseLifecycleTrace::PhaseLifecycle,
                                "Lifecycle",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "diagnostics.phase_lifecycle",
                            ));
                            ui.selectable_value(
                                &mut diagnostics.phase_lifecycle_trace,
                                GuiPhaseLifecycleTrace::Detailed,
                                "Detailed",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "diagnostics.phase_detailed",
                            ));
                        });
                phase_trace_combo
                    .response
                    .on_hover_text(help_tooltip(self.help_language, "diagnostics.phase_trace"));
                labeled_text_with_language(
                    ui,
                    "Retained lifecycle events override",
                    &mut diagnostics.max_lifecycle_events,
                    self.help_language,
                );
                if temperature_range {
                    ui.label("Range lifecycle trace")
                        .on_hover_text(help_tooltip(self.help_language, "diagnostics.range_trace"));
                    let range_trace_combo =
                        egui::ComboBox::from_id_salt("equilibrium-range-lifecycle-trace")
                            .selected_text(match diagnostics.range_lifecycle_trace {
                                GuiRangeLifecycleTrace::Endpoints => "Endpoints",
                                GuiRangeLifecycleTrace::TransitionsOnly => "Transitions only",
                                GuiRangeLifecycleTrace::EveryPoint => "Every point",
                            })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(
                                    &mut diagnostics.range_lifecycle_trace,
                                    GuiRangeLifecycleTrace::Endpoints,
                                    "Endpoints",
                                )
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "diagnostics.range_endpoints",
                                ));
                                ui.selectable_value(
                                    &mut diagnostics.range_lifecycle_trace,
                                    GuiRangeLifecycleTrace::TransitionsOnly,
                                    "Transitions only",
                                )
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "diagnostics.range_transitions",
                                ));
                                ui.selectable_value(
                                    &mut diagnostics.range_lifecycle_trace,
                                    GuiRangeLifecycleTrace::EveryPoint,
                                    "Every point",
                                )
                                .on_hover_text(help_tooltip(
                                    self.help_language,
                                    "diagnostics.range_every_point",
                                ));
                            });
                    range_trace_combo
                        .response
                        .on_hover_text(help_tooltip(self.help_language, "diagnostics.range_trace"));
                }
            }
            ui.label("Equilibrium-constant validation")
                .on_hover_text(help_tooltip(self.help_language, "diagnostics.keq"));
            let keq_validation_combo = egui::ComboBox::from_id_salt("equilibrium-keq-validation")
                .selected_text(match diagnostics.keq_validation {
                    GuiKeqValidationMode::Off => "Off",
                    GuiKeqValidationMode::WhenApplicable => "When applicable",
                    GuiKeqValidationMode::Required => "Required",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(
                        &mut diagnostics.keq_validation,
                        GuiKeqValidationMode::Off,
                        "Off",
                    )
                    .on_hover_text(help_tooltip(self.help_language, "diagnostics.keq_off"));
                    ui.selectable_value(
                        &mut diagnostics.keq_validation,
                        GuiKeqValidationMode::WhenApplicable,
                        "When applicable",
                    )
                    .on_hover_text(help_tooltip(
                        self.help_language,
                        "diagnostics.keq_when_applicable",
                    ));
                    ui.selectable_value(
                        &mut diagnostics.keq_validation,
                        GuiKeqValidationMode::Required,
                        "Required",
                    )
                    .on_hover_text(help_tooltip(self.help_language, "diagnostics.keq_required"));
                });
            keq_validation_combo
                .response
                .on_hover_text(help_tooltip(self.help_language, "diagnostics.keq"));
            self.render_validation_issues_for_prefix(ui, "diagnostics.");
        });
    }

    fn render_postprocessing(&mut self, ui: &mut egui::Ui) {
        ui.collapsing("Postprocessing and plots", |ui| {
            ui.horizontal(|ui| {
                ui.label("Result basis")
                    .on_hover_text(help_tooltip(self.help_language, "output.basis"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.result_basis,
                    GuiResultBasis::ComponentMoles,
                    "Moles",
                )
                .on_hover_text(help_option_tooltip(self.help_language, "basis.moles"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.result_basis,
                    GuiResultBasis::MoleFractions,
                    "Mole fractions",
                )
                .on_hover_text(help_option_tooltip(self.help_language, "basis.fractions"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.result_basis,
                    GuiResultBasis::PhaseTotals,
                    "Phase totals",
                )
                .on_hover_text(help_option_tooltip(
                    self.help_language,
                    "basis.phase_totals",
                ));
            });
            ui.horizontal(|ui| {
                ui.label("Plot target")
                    .on_hover_text(help_tooltip(self.help_language, "output.plot_target"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::None,
                    "None",
                )
                .on_hover_text(help_tooltip(self.help_language, "output.plot_none"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::Embedded,
                    "Embedded",
                )
                .on_hover_text(help_tooltip(self.help_language, "output.plot_embedded"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::KiThePlot,
                    "KiThePlot",
                )
                .on_hover_text(help_tooltip(self.help_language, "output.plot_kithe_plot"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.plot_target,
                    GuiPlotTarget::Both,
                    "Both",
                )
                .on_hover_text(help_tooltip(self.help_language, "output.plot_both"));
            });
            ui.horizontal(|ui| {
                ui.label("Y scale")
                    .on_hover_text(help_tooltip(self.help_language, "output.scale"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.y_scale,
                    GuiPlotScale::Linear,
                    "Linear",
                )
                .on_hover_text(help_option_tooltip(self.help_language, "scale.linear"));
                ui.selectable_value(
                    &mut self.document.config.postprocessing.y_scale,
                    GuiPlotScale::Log10,
                    "Log10",
                )
                .on_hover_text(help_option_tooltip(self.help_language, "scale.log"));
            });
            ui.horizontal(|ui| {
                ui.label("Result table")
                    .on_hover_text(help_tooltip(self.help_language, "output.table_density"));
                let result_table_combo =
                    egui::ComboBox::from_id_salt("equilibrium-result-table-density")
                        .selected_text(match self.document.config.postprocessing.table_density {
                            GuiResultTableDensity::Detailed => "Detailed: moles + fraction",
                            GuiResultTableDensity::Compact => "Compact: moles",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(
                                &mut self.document.config.postprocessing.table_density,
                                GuiResultTableDensity::Detailed,
                                "Detailed: moles + fraction",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "output.table_detailed",
                            ));
                            ui.selectable_value(
                                &mut self.document.config.postprocessing.table_density,
                                GuiResultTableDensity::Compact,
                                "Compact: moles",
                            )
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "output.table_compact",
                            ));
                        });
                result_table_combo
                    .response
                    .on_hover_text(help_tooltip(self.help_language, "output.table_density"));
            });
            labeled_text_with_language(
                ui,
                "Hide below mole fraction (display only)",
                &mut self.document.config.postprocessing.display_fraction_cutoff,
                self.help_language,
            );
            let plot_labels = self.plot_series_labels();
            if !plot_labels.is_empty() {
                ui.collapsing("Visible plot series", |ui| {
                    ui.label("Display filters do not change the accepted solver result");
                    for label in plot_labels {
                        let mut visible = self.plot_series_visible(&label);
                        if ui
                            .checkbox(&mut visible, &label)
                            .on_hover_text(help_tooltip(
                                self.help_language,
                                "output.visible_series",
                            ))
                            .changed()
                        {
                            self.set_plot_series_visible(label, visible);
                        }
                    }
                });
            }
            let supports_resampling = matches!(
                self.document.config.problem,
                EquilibriumProblemDraft::FixedPt {
                    temperature: TemperatureDraft::Range { .. },
                    ..
                }
            );
            if supports_resampling {
                let mut pchip = matches!(
                    self.document.config.postprocessing.resampling,
                    GuiResamplingDraft::Pchip { .. }
                );
                if ui
                    .checkbox(&mut pchip, "PCHIP display resampling")
                    .on_hover_text(help_tooltip(self.help_language, "output.pchip"))
                    .changed()
                {
                    self.document.config.postprocessing.resampling = if pchip {
                        GuiResamplingDraft::Pchip {
                            output_points: "200".into(),
                            interpolation_space: GuiInterpolationSpace::Linear,
                            clamp: false,
                        }
                    } else {
                        GuiResamplingDraft::None
                    };
                }
                if let GuiResamplingDraft::Pchip {
                    output_points,
                    interpolation_space,
                    clamp,
                } = &mut self.document.config.postprocessing.resampling
                {
                    labeled_text_with_language(
                        ui,
                        "Display points",
                        output_points,
                        self.help_language,
                    );
                    ui.horizontal(|ui| {
                        ui.label("Interpolation space").on_hover_text(help_tooltip(
                            self.help_language,
                            "output.interpolation",
                        ));
                        ui.selectable_value(
                            interpolation_space,
                            GuiInterpolationSpace::Linear,
                            "Linear",
                        )
                        .on_hover_text(help_option_tooltip(
                            self.help_language,
                            "interpolation.linear",
                        ));
                        ui.selectable_value(interpolation_space, GuiInterpolationSpace::Log, "Log")
                            .on_hover_text(help_option_tooltip(
                                self.help_language,
                                "interpolation.log",
                            ));
                    });
                    ui.checkbox(clamp, "Clamp display values to solved range")
                        .on_hover_text(help_tooltip(self.help_language, "output.clamp"));
                }
            }
            self.render_validation_issues_for_prefix(ui, "postprocessing.");
        });
    }

    /// Presents accepted solver data without exposing mutable engine objects
    /// or editable numeric result fields. The same snapshot is later consumed
    /// by both plot adapters.
    fn render_results(&self, ui: &mut egui::Ui) {
        // Results is a dedicated tab, so keeping its root section open avoids
        // hiding the useful no-result state behind a second click.
        egui::CollapsingHeader::new("Results")
            .default_open(true)
            .show(ui, |ui| {
                let Some(snapshot) = self.result_snapshot() else {
                    ui.label("No accepted equilibrium result yet");
                    return;
                };

                ui.label(format!(
                    "{} accepted point(s), {} phase-qualified component(s)",
                    snapshot.points().len(),
                    snapshot.component_labels().len()
                ));
                if let Some(enthalpy) = snapshot.enthalpy() {
                    ui.collapsing("P,H energy contract", |ui| {
                        egui::Grid::new("equilibrium-ph-result")
                            .striped(true)
                            .show(ui, |ui| {
                                ui.label("Target total enthalpy [J]");
                                ui.label(format!("{:.8e}", enthalpy.target_enthalpy_j()));
                                ui.end_row();
                                ui.label("Calculated total enthalpy [J]");
                                ui.label(format!("{:.8e}", enthalpy.calculated_enthalpy_j()));
                                ui.end_row();
                                ui.label("Absolute error [J]");
                                ui.label(format!("{:.8e}", enthalpy.enthalpy_error_j()));
                                ui.end_row();
                                ui.label("Relative error");
                                ui.label(format!("{:.8e}", enthalpy.relative_enthalpy_error()));
                                ui.end_row();
                            });
                    });
                }
                if let Some(report) = snapshot.ph_range_report() {
                    ui.collapsing("P,H range continuation", |ui| {
                        egui::Grid::new("equilibrium-ph-range-summary")
                            .striped(true)
                            .show(ui, |ui| {
                                ui.label("Direction");
                                ui.label(format!("{:?}", report.direction()));
                                ui.end_row();
                                ui.label("Accepted points");
                                ui.label(report.point_count().to_string());
                                ui.end_row();
                                ui.label("Continuation points");
                                ui.label(report.continuation_points().to_string());
                                ui.end_row();
                                ui.label("Formulation builds / reuses");
                                ui.label(format!(
                                    "{} / {}",
                                    report.formulation_builds(),
                                    report.formulation_reuses()
                                ));
                                ui.end_row();
                                ui.label("Small-scale preconditioning");
                                ui.label(report.small_scale_preconditioned_points().to_string());
                                ui.end_row();
                                ui.label("Numerical normalization recoveries");
                                ui.label(report.numerical_normalization_recoveries().to_string());
                                ui.end_row();
                                ui.label("Phase-control transitions");
                                ui.label(report.phase_control_transitions().to_string());
                                ui.end_row();
                                ui.label("Point time total [ms]");
                                ui.label(format!(
                                    "{:.3}",
                                    report.point_timing().total().as_secs_f64() * 1000.0
                                ));
                                ui.end_row();
                                ui.label("Point time worst [ms]");
                                ui.label(format!(
                                    "{:.3}",
                                    report.point_timing().worst().as_secs_f64() * 1000.0
                                ));
                                ui.end_row();
                            });
                    });
                }
                if let Some(diagnostics) = snapshot.ph_diagnostics() {
                    ui.collapsing("P,H solve diagnostics", |ui| {
                        egui::Grid::new("equilibrium-ph-diagnostics")
                            .striped(true)
                            .show(ui, |ui| {
                                ui.label("Solved temperature [K]");
                                ui.label(format!("{:.8}", diagnostics.solved_temperature_k()));
                                ui.end_row();
                                ui.label("Outer solve path");
                                ui.label(diagnostics.solve_path());
                                ui.end_row();
                                ui.label("Outer iterations");
                                ui.label(diagnostics.iterations().to_string());
                                ui.end_row();
                                if diagnostics.monolithic().is_none() {
                                    ui.label("Temperature trials");
                                    ui.label(diagnostics.trial_count().to_string());
                                    ui.end_row();
                                }
                                ui.label("Inner backend attempts");
                                ui.label(diagnostics.inner_backend_attempts().to_string());
                                ui.end_row();
                                ui.label("Inner nonlinear iterations");
                                ui.label(diagnostics.inner_nonlinear_iterations().to_string());
                                ui.end_row();
                                ui.label("Phase-control transitions");
                                ui.label(diagnostics.phase_control_transitions().to_string());
                                ui.end_row();
                                ui.label("Formulation builds");
                                ui.label(diagnostics.fixed_formulation_builds().to_string());
                                ui.end_row();
                                ui.label("Formulation reuses");
                                ui.label(diagnostics.fixed_formulation_reuses().to_string());
                                ui.end_row();
                                ui.label("Accepted error limit [J]");
                                ui.label(format!(
                                    "{:.8e}",
                                    diagnostics.accepted_enthalpy_error_limit_j()
                                ));
                                ui.end_row();
                                if diagnostics.timing_enabled() {
                                    ui.label("Outer timing [ms]");
                                    ui.label(format!("{:.3}", diagnostics.timing_total_ms()));
                                    ui.end_row();
                                }
                                if let Some(reason) = diagnostics.fallback_reason() {
                                    ui.label("Fallback reason");
                                    ui.label(reason);
                                    ui.end_row();
                                }
                            });
                        if let Some(monolithic) = diagnostics.monolithic() {
                            ui.collapsing("P,H monolithic evidence", |ui| {
                                ui.label(format!(
                                    "{} backend attempt(s)",
                                    monolithic.backend_attempts().len()
                                ));
                                egui::Grid::new("equilibrium-ph-monolithic-summary")
                                    .striped(true)
                                    .show(ui, |ui| {
                                        ui.label("Accepted backend");
                                        ui.label(monolithic.accepted_backend());
                                        ui.end_row();
                                        ui.label("Residual evaluations");
                                        ui.label(monolithic.residual_evaluations().to_string());
                                        ui.end_row();
                                        ui.label("Jacobian evaluations");
                                        ui.label(monolithic.jacobian_evaluations().to_string());
                                        ui.end_row();
                                        ui.label("Inner timing [ms]");
                                        ui.label(format!("{:.3}", monolithic.inner_timing_ms()));
                                        ui.end_row();
                                    });
                                ui.collapsing("Backend attempts", |ui| {
                                    for attempt in monolithic.backend_attempts() {
                                        ui.label(attempt);
                                    }
                                });
                                if !monolithic.acceptance_rows().is_empty() {
                                    ui.collapsing("Acceptance", |ui| {
                                        egui::Grid::new("equilibrium-ph-monolithic-acceptance")
                                            .striped(true)
                                            .show(ui, |ui| {
                                                for (label, value) in monolithic.acceptance_rows() {
                                                    ui.label(label);
                                                    ui.label(value);
                                                    ui.end_row();
                                                }
                                            });
                                    });
                                }
                                if !monolithic.phase_control_rows().is_empty() {
                                    ui.collapsing("Phase control", |ui| {
                                        egui::Grid::new("equilibrium-ph-monolithic-phases")
                                            .striped(true)
                                            .show(ui, |ui| {
                                                for (label, value) in
                                                    monolithic.phase_control_rows()
                                                {
                                                    ui.label(label);
                                                    ui.label(value);
                                                    ui.end_row();
                                                }
                                            });
                                    });
                                }
                            });
                        }
                        if !diagnostics.route_decisions().is_empty() {
                            ui.collapsing("P,H route decisions", |ui| {
                                egui::Grid::new("equilibrium-ph-route-decisions")
                                    .striped(true)
                                    .show(ui, |ui| {
                                        ui.label("From");
                                        ui.label("To");
                                        ui.label("Reason");
                                        ui.end_row();
                                        for decision in diagnostics.route_decisions() {
                                            ui.label(decision.from_route());
                                            ui.label(decision.to_route());
                                            ui.label(decision.reason());
                                            ui.end_row();
                                        }
                                    });
                            });
                        }
                        if diagnostics.monolithic().is_none() && !diagnostics.trials().is_empty() {
                            ui.collapsing("P,H temperature trials", |ui| {
                                ui.label(format!("{} trial(s)", diagnostics.trials().len()));
                                egui::ScrollArea::vertical()
                                    .max_height(240.0)
                                    .show(ui, |ui| {
                                        egui::Grid::new("equilibrium-ph-trials")
                                            .striped(true)
                                            .show(ui, |ui| {
                                                for heading in [
                                                    "Trial",
                                                    "Temperature [K]",
                                                    "Step",
                                                    "H(T) [J]",
                                                    "Error [J]",
                                                    "Scaled error",
                                                    "Inner attempts",
                                                    "Transitions",
                                                    "Time [ms]",
                                                ] {
                                                    ui.label(heading);
                                                }
                                                ui.end_row();
                                                for (index, trial) in
                                                    diagnostics.trials().iter().enumerate()
                                                {
                                                    ui.label((index + 1).to_string());
                                                    ui.label(format!(
                                                        "{:.6}",
                                                        trial.temperature_k()
                                                    ));
                                                    ui.label(trial.step_kind());
                                                    ui.label(format!(
                                                        "{:.6e}",
                                                        trial.total_enthalpy_j()
                                                    ));
                                                    ui.label(format!(
                                                        "{:.6e}",
                                                        trial.enthalpy_error_j()
                                                    ));
                                                    ui.label(format!(
                                                        "{:.6e}",
                                                        trial.scaled_error()
                                                    ));
                                                    ui.label(
                                                        trial.inner_backend_attempts().to_string(),
                                                    );
                                                    ui.label(
                                                        trial
                                                            .phase_control_transitions()
                                                            .to_string(),
                                                    );
                                                    ui.label(format!("{:.3}", trial.total_ms()));
                                                    ui.end_row();
                                                }
                                            });
                                    });
                            });
                        }
                    });
                }
                if let Some(range_report) = snapshot.range_report() {
                    ui.label(format!(
                        "Range: {:?}, builds={}, reuses={}, transitions={}",
                        range_report.direction(),
                        range_report.formulation_builds(),
                        range_report.formulation_reuses(),
                        range_report.phase_control_transitions()
                    ));
                }

                for (point_index, point) in snapshot.points().iter().enumerate() {
                    let detailed_table = matches!(
                        self.document.config.postprocessing.table_density,
                        GuiResultTableDensity::Detailed
                    );
                    ui.collapsing(
                        format!("Point {}: {:.6} K", point_index + 1, point.temperature_k()),
                        |ui| {
                            egui::Grid::new(("equilibrium-result", point_index))
                                .striped(true)
                                .show(ui, |ui| {
                                    ui.label("Component");
                                    ui.label("Moles [mol]");
                                    if detailed_table {
                                        ui.label("Mole fraction");
                                    }
                                    ui.end_row();
                                    for (index, label) in
                                        snapshot.component_labels().iter().enumerate()
                                    {
                                        let cutoff = self
                                            .document
                                            .config
                                            .postprocessing
                                            .display_fraction_cutoff
                                            .parse::<f64>()
                                            .unwrap_or(0.0);
                                        if point.mole_fractions()[index] < cutoff {
                                            continue;
                                        }
                                        ui.label(label);
                                        ui.label(format!("{:.8e}", point.component_moles()[index]));
                                        if detailed_table {
                                            ui.label(format!("{:.8e}", point.mole_fractions()[index]));
                                        }
                                        ui.end_row();
                                    }
                                });
                            ui.label(format!(
                                "Phase status: {}",
                                point.phase_statuses().join(", ")
                            ));
                            ui.label(format!(
                                "Solver attempts: {}",
                                point.source().solve_report().attempt_count()
                            ));
                            ui.collapsing("Solve diagnostics", |ui| {
                                // Keep these as separate evidence sections. A
                                // single mixed table made it too easy to miss
                                // conservation or fallback failures while
                                // scanning a successful-looking result.
                                let validation = point.source().accepted_solution().validation();
                                ui.collapsing("Conservation", |ui| {
                                    egui::Grid::new(("equilibrium-conservation", point_index))
                                        .striped(true)
                                        .show(ui, |ui| {
                                            ui.label("Maximum elemental-balance error");
                                            ui.label(format!(
                                                "{:.6e}",
                                                validation.max_abs_element_balance_error
                                            ));
                                            ui.end_row();
                                            ui.label("Minimum reconstructed moles");
                                            ui.label(format!("{:.6e}", validation.min_moles));
                                            ui.end_row();
                                        });
                                });
                                ui.collapsing("Residuals", |ui| {
                                    egui::Grid::new(("equilibrium-residuals", point_index))
                                        .striped(true)
                                        .show(ui, |ui| {
                                            ui.label("Scaled residual L2 norm");
                                            ui.label(format!(
                                                "{:.6e}",
                                                validation.residual_l2_norm
                                            ));
                                            ui.end_row();
                                            ui.label("Raw residual L2 norm");
                                            ui.label(format!(
                                                "{:.6e}",
                                                validation.raw_residual_l2_norm
                                            ));
                                            ui.end_row();
                                            ui.label("Maximum residual");
                                            ui.label(format!(
                                                "{:.6e}",
                                                validation.max_abs_residual
                                            ));
                                            ui.end_row();
                                        });
                                });
                                ui.collapsing("Fallback attempts", |ui| {
                                    let report = point.source().solve_report();
                                    egui::Grid::new(("equilibrium-fallback", point_index))
                                        .striped(true)
                                        .show(ui, |ui| {
                                            ui.label("Backend attempts");
                                            ui.label(report.attempt_count().to_string());
                                            ui.end_row();
                                            ui.label("Started attempts");
                                            ui.label(report.started_attempt_count().to_string());
                                            ui.end_row();
                                            ui.label("Fallback attempts");
                                            ui.label(report.fallback_attempt_count().to_string());
                                            ui.end_row();
                                            ui.label("Accepted after fallback");
                                            ui.label(report.accepted_after_fallback().to_string());
                                            ui.end_row();
                                        });
                                    for index in 0..report.attempt_count() {
                                        if let Some(attempt) = report.attempt(index) {
                                            ui.label(attempt.summary());
                                        }
                                    }
                                });
                                ui.collapsing("K_eq validation", |ui| {
                                    let status = point
                                        .source()
                                        .keq_validation_status()
                                        .map(|status| format!("{status:?}"))
                                        .unwrap_or_else(|| "not requested".to_string());
                                    ui.label(status);
                                });
                                ui.collapsing("Phase and acceptance evidence", |ui| {
                                    egui::Grid::new(("equilibrium-phase-evidence", point_index))
                                        .striped(true)
                                        .show(ui, |ui| {
                                            for row in
                                                point.source().summary_rows().into_iter().filter(
                                                    |row| {
                                                        matches!(
                                                            row.section,
                                                            "backend"
                                                                | "phase"
                                                                | "phase_control"
                                                                | "acceptance"
                                                                | "complementarity"
                                                                | "phase_stability"
                                                        )
                                                    },
                                                )
                                            {
                                                ui.label(row.section);
                                                ui.label(row.label);
                                                ui.label(row.value);
                                                ui.end_row();
                                            }
                                        });
                                });
                            });
                            if let Some(trace) = point.lifecycle_trace() {
                                ui.collapsing("Phase lifecycle", |ui| {
                                    ui.label(format!(
                                        "{} trace: {} retained event(s)",
                                        trace.mode(),
                                        trace.events().len()
                                    ));
                                    egui::ScrollArea::vertical()
                                        .max_height(260.0)
                                        .show(ui, |ui| {
                                            egui::Grid::new((
                                                "equilibrium-lifecycle-trace",
                                                point_index,
                                            ))
                                            .striped(true)
                                            .show(ui, |ui| {
                                                ui.label("Decision");
                                                ui.label("Evidence");
                                                ui.end_row();
                                                for event in trace.events() {
                                                    ui.label(event.title());
                                                    ui.label(event.detail());
                                                    ui.end_row();
                                                }
                                            });
                                        });
                                    if trace.dropped_events() > 0 {
                                        ui.label(format!(
                                            "{} additional event(s) were omitted by the retention limit",
                                            trace.dropped_events()
                                        ));
                                    }
                                });
                            }
                            ui.collapsing("Lookup provenance", |ui| {
                                egui::Grid::new(("equilibrium-provenance", point_index))
                                    .striped(true)
                                    .show(ui, |ui| {
                                        ui.label("Component");
                                        ui.label("Library");
                                        ui.label("Record");
                                        ui.label("State");
                                        ui.end_row();
                                        for component in point.source().build_report().components()
                                        {
                                            let source = component.thermo_source();
                                            ui.label(component.component().label());
                                            ui.label(source.library());
                                            ui.label(source.record_key());
                                            ui.label(source.state());
                                            ui.end_row();
                                        }
                                    });
                            });
                        },
                    );
                }
            });
    }

    fn invalidate_prepared_request(&mut self) {
        if let Some(ticket) = self.execution.active_ticket() {
            if let Some(control) = &self.execution_control {
                control.request_cancel();
            }
            self.execution.cancel(ticket);
            self.status = "Editor changed; active equilibrium run is being cancelled".into();
        }
        self.prepared_request = None;
        self.prepared_fingerprint = None;
    }
}

fn format_progress(event: EquilibriumProgressEvent) -> String {
    match event.stage() {
        EquilibriumProgressStage::RepositoryLookup => "Progress: repository lookup complete".into(),
        EquilibriumProgressStage::FormulationPreparation => {
            if let Some(count) = event.point_count() {
                format!("Progress: formulation ready for {count} point(s)")
            } else {
                "Progress: formulation preparation complete".into()
            }
        }
        EquilibriumProgressStage::PointStarted => format_point_progress("started", event),
        EquilibriumProgressStage::PointAccepted => format_point_progress("accepted", event),
        EquilibriumProgressStage::TemperatureTrialStarted => {
            format_point_progress("temperature trial started", event)
        }
        EquilibriumProgressStage::TemperatureTrialAccepted => {
            format_point_progress("temperature trial accepted", event)
        }
        EquilibriumProgressStage::TemperatureTrialRejected => {
            format_point_progress("temperature trial rejected", event)
        }
        EquilibriumProgressStage::InnerSolveStarted => {
            format_point_progress("inner P,T solve started", event)
        }
        EquilibriumProgressStage::InnerSolveCompleted => {
            format_point_progress("inner P,T solve completed", event)
        }
        EquilibriumProgressStage::PhaseTransitionAccepted => {
            format_point_progress("phase transition accepted", event)
        }
        EquilibriumProgressStage::PublicationStarted => {
            "Progress: P,H publication validation started".into()
        }
        EquilibriumProgressStage::PublicationCompleted => "Progress: P,H result published".into(),
        EquilibriumProgressStage::InnerBackendAttemptStarted => {
            "Progress: nonlinear backend attempt started".into()
        }
        EquilibriumProgressStage::InnerBackendAttemptFinished => {
            "Progress: nonlinear backend attempt finished".into()
        }
    }
}

/// Produces a short transient worker message without duplicating the
/// phase-qualified renderer used by accepted snapshots. During a solve the
/// worker may not yet have an accepted layout; after publication the GUI uses
/// `EquilibriumGuiLifecycleTraceSnapshot` instead.
fn format_live_diagnostic_event(event: &EquilibriumDiagnosticEvent) -> String {
    match event {
        EquilibriumDiagnosticEvent::SolveStarted { .. } => "Solve started".into(),
        EquilibriumDiagnosticEvent::OuterIterationStarted { iteration, .. } => {
            format!("Outer iteration {iteration} started")
        }
        EquilibriumDiagnosticEvent::ActiveSetCandidateAccepted { iteration, .. } => {
            format!("Fixed active-set candidate accepted at iteration {iteration}")
        }
        EquilibriumDiagnosticEvent::ActiveSetCandidateRejected {
            iteration, message, ..
        } => format!("Candidate rejected at iteration {iteration}: {message}"),
        EquilibriumDiagnosticEvent::StabilityEvaluated { iteration, .. } => {
            format!("TPD stability evaluated at iteration {iteration}")
        }
        EquilibriumDiagnosticEvent::TransitionAccepted {
            iteration, reason, ..
        } => {
            format!("Phase transition accepted at iteration {iteration}: {reason:?}")
        }
        EquilibriumDiagnosticEvent::TransitionHeldByHysteresis {
            iteration,
            phase_index,
        } => format!("Hysteresis retained phase {phase_index} at iteration {iteration}"),
        EquilibriumDiagnosticEvent::RecoveryProbeStarted {
            iteration,
            removed_phase_index,
            ..
        } => format!(
            "Boundary recovery started at iteration {iteration}: remove phase {removed_phase_index}"
        ),
        EquilibriumDiagnosticEvent::RecoveryProbeAccepted {
            iteration,
            phase_index,
            ..
        } => format!(
            "Boundary recovery accepted at iteration {iteration}: removed phase {phase_index}"
        ),
        EquilibriumDiagnosticEvent::RecoveryProbeRejected {
            iteration,
            removed_phase_index,
            message,
        } => format!(
            "Boundary recovery rejected at iteration {iteration}: remove phase {removed_phase_index}; {message}"
        ),
        EquilibriumDiagnosticEvent::ContinuationRestored { retained_seed, .. } => {
            format!("Continuation restored; seed_retained={retained_seed}")
        }
        EquilibriumDiagnosticEvent::PhaseControlBudgetExhausted {
            max_outer_iterations,
        } => format!("Phase-control budget exhausted after {max_outer_iterations} iteration(s)"),
        EquilibriumDiagnosticEvent::PhaseControlCycleDetected { iteration, .. } => {
            format!("Phase-control cycle detected at iteration {iteration}")
        }
        EquilibriumDiagnosticEvent::PhRouteFallback {
            from_route,
            to_route,
            error_kind,
            ..
        } => format!("P,H route fallback: {from_route:?} -> {to_route:?} ({error_kind:?})"),
        EquilibriumDiagnosticEvent::PhRouteFailed {
            route, error_kind, ..
        } => format!("P,H route failed: {route:?} ({error_kind:?})"),
        EquilibriumDiagnosticEvent::ExtensiveNormalizationRecoveryAccepted {
            physical_inventory_scale,
            discovery_backend,
            physical_retry_backend,
            reconstructed_physical_boundary,
            ..
        } => format!(
            "Extensive normalization accepted: scale={physical_inventory_scale:.3e} mol, discovery={discovery_backend}, physical_retry={}, reconstructed={reconstructed_physical_boundary}",
            physical_retry_backend.as_deref().unwrap_or("none"),
        ),
        EquilibriumDiagnosticEvent::SolveFailed {
            continuation_restored,
            message,
        } => format!("Solve failed; continuation_restored={continuation_restored}; {message}"),
        EquilibriumDiagnosticEvent::SolveAccepted {
            outer_iterations,
            transition_count,
            ..
        } => format!(
            "Solve accepted: outer_iterations={outer_iterations}, transitions={transition_count}"
        ),
    }
}

fn format_point_progress(verb: &str, event: EquilibriumProgressEvent) -> String {
    match (
        event.point_index(),
        event.point_count(),
        event.temperature(),
    ) {
        (Some(index), Some(count), Some(temperature)) => format!(
            "Progress: point {}/{} {verb} at {temperature:.6} K",
            index + 1,
            count
        ),
        _ => format!("Progress: point {verb}"),
    }
}

fn labeled_text_with_language(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut String,
    language: EquilibriumHelpLanguage,
) {
    let tooltip = help_field_tooltip(language, label);
    ui.horizontal(|ui| {
        ui.label(label).on_hover_text(tooltip);
        ui.text_edit_singleline(value).on_hover_text(tooltip);
    });
}

/// Renders a dynamic field whose visible label is not a stable help key.
///
/// Ordered library rows and trace-seed variants include runtime text or share
/// names with other controls, so deriving help from their labels would silently
/// degrade to the generic fallback.
fn labeled_text_with_tooltip(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut String,
    tooltip_key: &str,
    language: EquilibriumHelpLanguage,
) {
    let tooltip = help_tooltip(language, tooltip_key);
    ui.horizontal(|ui| {
        ui.label(label).on_hover_text(tooltip);
        ui.text_edit_singleline(value).on_hover_text(tooltip);
    });
}

/// Returns whether an issue is already rendered in the tab and editor section
/// that owns the relevant configuration field.
fn validation_field_has_local_section(field: &str) -> bool {
    [
        "problem.",
        "temperature.",
        "inventory.",
        "lookup.",
        "phase_mode.",
        "solver.",
        "diagnostics.",
        "postprocessing.",
    ]
    .iter()
    .any(|prefix| field.starts_with(prefix))
}

/// Returns a stable egui scope for a phase editor row.
///
/// The semantic phase ID survives reorder operations. An empty ID is still
/// common while the user is typing, so the index is used only as a temporary
/// deterministic fallback until validation can assign the semantic identity.
fn editor_phase_key(phase: &crate::gui::equilibrium_gui_model::PhaseDraft, index: usize) -> String {
    let id = phase.id.trim();
    if id.is_empty() {
        format!("anonymous-{index}")
    } else {
        format!("id-{id}")
    }
}

/// Returns a stable egui scope for a component row within one phase.
fn editor_component_key(phase_key: &str, component: &ComponentDraft, index: usize) -> String {
    let substance = component.substance.trim();
    if substance.is_empty() {
        format!("{phase_key}-anonymous-{index}")
    } else {
        format!("{phase_key}-substance-{substance}")
    }
}

/// Returns a stable egui scope for an editable element row.
fn editor_element_key(element: &str, index: usize) -> String {
    let element = element.trim();
    if element.is_empty() {
        format!("anonymous-{index}")
    } else {
        format!("symbol-{element}")
    }
}

fn normalize_library_choices(libraries: &[String]) -> Vec<String> {
    let mut choices = libraries
        .iter()
        .map(|library| library.trim().to_string())
        .filter(|library| !library.is_empty())
        .collect::<Vec<_>>();
    choices.sort();
    choices.dedup();
    choices
}

fn render_temperature(
    ui: &mut egui::Ui,
    temperature: &mut TemperatureDraft,
    language: EquilibriumHelpLanguage,
) {
    let is_point = matches!(temperature, TemperatureDraft::Point { .. });
    ui.horizontal(|ui| {
        if ui
            .selectable_label(is_point, "Point")
            .on_hover_text(help_tooltip(language, "temperature.point"))
            .clicked()
            && !is_point
        {
            *temperature = TemperatureDraft::Point {
                temperature_k: "1000".into(),
            };
        }
        if ui
            .selectable_label(!is_point, "Range")
            .on_hover_text(help_tooltip(language, "temperature.range"))
            .clicked()
            && is_point
        {
            *temperature = TemperatureDraft::Range {
                start_k: "300".into(),
                end_k: "1500".into(),
                point_count: "20".into(),
            };
        }
    });
    match temperature {
        TemperatureDraft::Point { temperature_k } => {
            labeled_text_with_language(ui, "Temperature [K]", temperature_k, language);
        }
        TemperatureDraft::Range {
            start_k,
            end_k,
            point_count,
        } => {
            labeled_text_with_language(ui, "Start [K]", start_k, language);
            labeled_text_with_language(ui, "End [K]", end_k, language);
            labeled_text_with_language(ui, "Solved points", point_count, language);
        }
    }
}

fn render_ph_temperature_bounds(
    ui: &mut egui::Ui,
    bounds: &mut PhTemperatureBoundsDraft,
    language: EquilibriumHelpLanguage,
) {
    ui.label("P,H temperature solve");
    labeled_text_with_language(ui, "Lower bound [K]", &mut bounds.lower_k, language);
    labeled_text_with_language(ui, "Upper bound [K]", &mut bounds.upper_k, language);
    labeled_text_with_language(ui, "Initial seed [K]", &mut bounds.seed_k, language);
}

fn set_ph_range_mode(problem: &mut EquilibriumProblemDraft, range: bool) {
    match (problem.clone(), range) {
        (
            EquilibriumProblemDraft::FixedPh {
                pressure_pa,
                reference_pressure_pa,
                target_enthalpy_j,
                temperature_bounds,
            },
            true,
        ) => {
            let start = target_enthalpy_j.parse::<f64>().unwrap_or(0.0);
            let step = start.abs().max(1.0) * 0.01;
            *problem = EquilibriumProblemDraft::FixedPhRange {
                pressure_pa,
                reference_pressure_pa,
                start_enthalpy_j: target_enthalpy_j,
                end_enthalpy_j: (start + step).to_string(),
                point_count: "5".into(),
                temperature_bounds,
            };
        }
        (
            EquilibriumProblemDraft::FixedPhRange {
                pressure_pa,
                reference_pressure_pa,
                start_enthalpy_j,
                temperature_bounds,
                ..
            },
            false,
        ) => {
            *problem = EquilibriumProblemDraft::FixedPh {
                pressure_pa,
                reference_pressure_pa,
                target_enthalpy_j: start_enthalpy_j,
                temperature_bounds,
            };
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::{EquilibriumApp, EquilibriumGuiLibraryWorkerEvent, normalize_library_choices};
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_diagnostics::EquilibriumDiagnosticEvent;
    use std::sync::mpsc;

    #[test]
    fn library_choices_are_trimmed_sorted_and_deduplicated() {
        let choices = normalize_library_choices(&[
            " NASA_gas ".into(),
            "NIST".into(),
            "NASA_gas".into(),
            "".into(),
        ]);
        assert_eq!(choices, vec!["NASA_gas", "NIST"]);
    }

    #[test]
    fn library_catalog_health_retains_failures_and_recovers_on_publication() {
        let mut app = EquilibriumApp::new();
        let (failure_sender, failure_receiver) = mpsc::channel();
        app.library_worker_receiver = Some(failure_receiver);
        failure_sender
            .send(EquilibriumGuiLibraryWorkerEvent::Failed {
                error: "offline catalog fixture is unavailable".into(),
            })
            .expect("test receiver must be alive");
        app.poll_library_worker();

        assert_eq!(
            app.library_catalog_status_text(),
            "Local catalog: unavailable"
        );
        assert_eq!(
            app.library_catalog_error.as_deref(),
            Some("offline catalog fixture is unavailable")
        );
        assert!(app.available_libraries.is_none());

        let (success_sender, success_receiver) = mpsc::channel();
        app.library_worker_receiver = Some(success_receiver);
        success_sender
            .send(EquilibriumGuiLibraryWorkerEvent::Loaded {
                libraries: vec!["NASA_cond".into(), "NASA_gas".into()],
            })
            .expect("test receiver must be alive");
        app.poll_library_worker();

        assert_eq!(
            app.library_catalog_status_text(),
            "Local catalog: 2 libraries loaded"
        );
        assert!(app.library_catalog_error.is_none());
        assert_eq!(app.library_picker, "NASA_cond");
    }

    #[test]
    fn live_diagnostic_sink_view_is_bounded_and_keeps_recent_events() {
        let mut app = EquilibriumApp::new();
        for max_outer_iterations in 0..65 {
            app.push_live_diagnostic(EquilibriumDiagnosticEvent::PhaseControlBudgetExhausted {
                max_outer_iterations,
            });
        }

        assert_eq!(app.live_diagnostic_events.len(), 64);
        assert_eq!(
            app.live_diagnostic_events.first().map(String::as_str),
            Some("Phase-control budget exhausted after 1 iteration(s)")
        );
        assert_eq!(
            app.live_diagnostic_events.last().map(String::as_str),
            Some("Phase-control budget exhausted after 64 iteration(s)")
        );
    }
}
