//! Deterministic candidate selection for element-defined equilibrium systems.
//!
//! Element search is deliberately kept separate from solving.  A catalog can
//! tell us that a name occurs under an element, but that fact alone does not
//! decide which library record, physical state, or temperature interval is
//! suitable for a production equilibrium problem.  This module makes those
//! decisions explicit and returns an auditable report instead of mutating
//! `SubsData` or the repository.

use crate::Thermodynamics::ChemEquilibrium::equilibrium_element_inventory::ElementInventory;
use crate::Thermodynamics::DBhandlers::{
    NASAdata::NASAdata, NISTdata::NISTdata, thermo_api::temperature_intervals_cover_range,
};
use crate::Thermodynamics::User_PhaseOrSolution::{
    PhaseModel, PhaseSpec, SubstanceSystemFactoryError, SubstanceSystemSpec,
};
use crate::Thermodynamics::phase_layout::PhaseId;
use crate::Thermodynamics::physical_state::PhysicalState;
use crate::Thermodynamics::thermo_lib_api::{ElementSearchMode, ThermoData, ThermoRepository};
use serde_json::Value;
use std::collections::{HashMap, HashSet};
use std::fmt;
use std::sync::Arc;
use tabled::settings::Style;
use tabled::{Table, Tabled};

/// A requested temperature interval for candidate screening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CandidateTemperatureRange {
    lower: f64,
    upper: f64,
}

impl CandidateTemperatureRange {
    /// Creates a finite, positive, non-empty temperature interval.
    pub fn new(lower: f64, upper: f64) -> Result<Self, CandidateSelectionError> {
        if !lower.is_finite() || !upper.is_finite() || lower <= 0.0 || lower > upper {
            return Err(CandidateSelectionError::InvalidPolicy(
                "temperature interval must be finite, positive, and lower <= upper".into(),
            ));
        }
        Ok(Self { lower, upper })
    }

    pub fn lower(self) -> f64 {
        self.lower
    }

    pub fn upper(self) -> f64 {
        self.upper
    }
}

/// How much temperature metadata was available in a catalog record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CandidateTemperatureSupport {
    /// The union of the stored coefficient intervals covers the requested range.
    Supported,
    /// Stored intervals exist, but none covers the requested range.
    Unsupported,
    /// The library schema does not expose a recognizable interval field.
    Unknown,
}

/// Policy controlling conversion from an element query to equilibrium
/// candidates.
#[derive(Debug, Clone, PartialEq)]
pub struct EquilibriumCandidatePolicy {
    element_mode: ElementSearchMode,
    allowed_libraries: Vec<String>,
    physical_states: Option<Vec<PhysicalState>>,
    temperature_range: Option<CandidateTemperatureRange>,
    max_candidates: Option<usize>,
}

impl Default for EquilibriumCandidatePolicy {
    fn default() -> Self {
        Self {
            element_mode: ElementSearchMode::SubsetOf,
            allowed_libraries: Vec::new(),
            physical_states: None,
            temperature_range: None,
            max_candidates: None,
        }
    }
}

impl EquilibriumCandidatePolicy {
    pub fn new(element_mode: ElementSearchMode) -> Self {
        Self {
            element_mode,
            ..Self::default()
        }
    }

    /// Restricts candidate discovery to these local libraries, in deterministic
    /// search order. This is an allowlist, not a soft preference.
    pub fn with_allowed_libraries(mut self, libraries: Vec<String>) -> Self {
        self.allowed_libraries = libraries;
        self
    }

    pub fn with_physical_states(mut self, states: Vec<PhysicalState>) -> Self {
        self.physical_states = Some(states);
        self
    }

    pub fn with_temperature_range(
        mut self,
        lower: f64,
        upper: f64,
    ) -> Result<Self, CandidateSelectionError> {
        self.temperature_range = Some(CandidateTemperatureRange::new(lower, upper)?);
        Ok(self)
    }

    pub fn with_max_candidates(mut self, limit: usize) -> Result<Self, CandidateSelectionError> {
        if limit == 0 {
            return Err(CandidateSelectionError::InvalidPolicy(
                "max_candidates must be greater than zero".into(),
            ));
        }
        self.max_candidates = Some(limit);
        Ok(self)
    }

    pub fn element_mode(&self) -> ElementSearchMode {
        self.element_mode
    }

    pub fn allowed_libraries(&self) -> &[String] {
        &self.allowed_libraries
    }

    pub fn physical_states(&self) -> Option<&[PhysicalState]> {
        self.physical_states.as_deref()
    }

    pub fn temperature_range(&self) -> Option<CandidateTemperatureRange> {
        self.temperature_range
    }

    pub fn max_candidates(&self) -> Option<usize> {
        self.max_candidates
    }
}

/// Why a catalog record was not selected.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CandidateRejectionReason {
    ElementSetMismatch,
    LibraryNotPreferred,
    PhysicalStateMismatch,
    TemperatureUnsupported,
    MissingRecord,
    CandidateLimit,
}

/// One rejected record retained for diagnostics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CandidateRejection {
    substance: String,
    library: String,
    reason: CandidateRejectionReason,
}

impl CandidateRejection {
    pub fn substance(&self) -> &str {
        &self.substance
    }

    pub fn library(&self) -> &str {
        &self.library
    }

    pub fn reason(&self) -> &CandidateRejectionReason {
        &self.reason
    }
}

/// Indexed element-query coverage for one requested element.
///
/// This describes entries present in the element index, not a full audit of
/// thermochemistry payloads that may be absent from that index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CandidateElementIndexCoverage {
    element: String,
    indexed_pair_count: usize,
    indexed_libraries: Vec<String>,
    libraries_without_indexed_pairs: Vec<String>,
}

impl CandidateElementIndexCoverage {
    pub fn element(&self) -> &str {
        &self.element
    }

    pub fn indexed_pair_count(&self) -> usize {
        self.indexed_pair_count
    }

    pub fn indexed_libraries(&self) -> &[String] {
        &self.indexed_libraries
    }

    pub fn libraries_without_indexed_pairs(&self) -> &[String] {
        &self.libraries_without_indexed_pairs
    }
}

/// A record that passed the candidate policy and can be used to construct a
/// `PhaseSpec`/lookup request.
#[derive(Debug, Clone, PartialEq)]
pub struct EquilibriumCandidate {
    substance: String,
    library: String,
    record_key: String,
    physical_state: Option<PhysicalState>,
    elements: Vec<String>,
    temperature_support: CandidateTemperatureSupport,
    temperature_intervals: Vec<(f64, f64)>,
    library_rank: usize,
}

impl EquilibriumCandidate {
    pub fn substance(&self) -> &str {
        &self.substance
    }

    pub fn library(&self) -> &str {
        &self.library
    }

    pub fn record_key(&self) -> &str {
        &self.record_key
    }

    pub fn physical_state(&self) -> Option<PhysicalState> {
        self.physical_state
    }

    pub fn elements(&self) -> &[String] {
        &self.elements
    }

    pub fn temperature_support(&self) -> CandidateTemperatureSupport {
        self.temperature_support
    }

    /// Coefficient intervals found in the selected record when a temperature
    /// range was screened. Empty means the schema exposed no recognized range
    /// or no range was requested.
    pub fn temperature_intervals(&self) -> &[(f64, f64)] {
        &self.temperature_intervals
    }

    pub fn library_rank(&self) -> usize {
        self.library_rank
    }
}

/// Complete immutable evidence from one candidate-selection transaction.
#[derive(Debug, Clone, PartialEq)]
pub struct EquilibriumCandidateSelectionReport {
    requested_elements: Vec<String>,
    policy: EquilibriumCandidatePolicy,
    index_coverage: Vec<CandidateElementIndexCoverage>,
    selected: Vec<EquilibriumCandidate>,
    rejected: Vec<CandidateRejection>,
    truncated: bool,
}

/// Immutable automatic-selection evidence tied to the closed elemental
/// inventory that initiated it.
///
/// The nested report remains reusable for ordinary catalog queries, while this
/// wrapper preserves the physical `b` required to reproduce an element-defined
/// equilibrium problem after candidate selection is complete.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementInventoryCandidateSelection {
    inventory: ElementInventory,
    report: EquilibriumCandidateSelectionReport,
}

impl ElementInventoryCandidateSelection {
    pub fn inventory(&self) -> &ElementInventory {
        &self.inventory
    }

    pub fn report(&self) -> &EquilibriumCandidateSelectionReport {
        &self.report
    }

    pub fn into_parts(self) -> (ElementInventory, EquilibriumCandidateSelectionReport) {
        (self.inventory, self.report)
    }
}

impl EquilibriumCandidateSelectionReport {
    pub fn requested_elements(&self) -> &[String] {
        &self.requested_elements
    }

    pub fn policy(&self) -> &EquilibriumCandidatePolicy {
        &self.policy
    }

    pub fn index_coverage(&self) -> &[CandidateElementIndexCoverage] {
        &self.index_coverage
    }

    pub fn selected(&self) -> &[EquilibriumCandidate] {
        &self.selected
    }

    pub fn rejected(&self) -> &[CandidateRejection] {
        &self.rejected
    }

    /// Whether `max_candidates` excluded otherwise eligible records.
    pub fn is_truncated(&self) -> bool {
        self.truncated
    }

    /// Renders the policy, index coverage, selected sources, and rejections.
    pub fn render_table(&self) -> String {
        let policy = &self.policy;
        let libraries = if policy.allowed_libraries().is_empty() {
            "repository thermochemistry order".to_string()
        } else {
            policy.allowed_libraries().join(", ")
        };
        let physical_states = policy
            .physical_states()
            .map(|states| format!("{states:?}"))
            .unwrap_or_else(|| "any indexed state".to_string());
        let temperature_range = policy
            .temperature_range()
            .map(|range| format!("{}..{} K", range.lower(), range.upper()))
            .unwrap_or_else(|| "not requested".to_string());
        let max_candidates = policy
            .max_candidates()
            .map(|limit| limit.to_string())
            .unwrap_or_else(|| "unlimited".to_string());
        let mut output = format!(
            "Candidate selection: elements={:?}; mode={:?}; libraries={}; phases={}; temperature={}; max_candidates={}; selected={}; rejected={}; truncated={}",
            self.requested_elements,
            policy.element_mode(),
            libraries,
            physical_states,
            temperature_range,
            max_candidates,
            self.selected.len(),
            self.rejected.len(),
            self.truncated,
        );

        #[derive(Tabled)]
        struct IndexRow {
            element: String,
            indexed_pairs: usize,
            indexed_libraries: String,
            libraries_without_indexed_pairs: String,
        }

        let coverage_rows = self
            .index_coverage
            .iter()
            .map(|coverage| IndexRow {
                element: coverage.element.clone(),
                indexed_pairs: coverage.indexed_pair_count,
                indexed_libraries: display_or_dash(&coverage.indexed_libraries),
                libraries_without_indexed_pairs: display_or_dash(
                    &coverage.libraries_without_indexed_pairs,
                ),
            })
            .collect::<Vec<_>>();
        output.push_str("\nElement-index coverage (index entries only; not a payload audit):\n");
        output.push_str(
            &Table::new(coverage_rows)
                .with(Style::modern_rounded())
                .to_string(),
        );

        #[derive(Tabled)]
        struct RecordRow {
            outcome: String,
            substance: String,
            library: String,
            record_key: String,
            rank: String,
            elements: String,
            physical_state: String,
            temperature_support: String,
            coefficient_intervals: String,
            reason: String,
        }

        #[derive(Tabled)]
        struct RejectionSummaryRow {
            reason: String,
            records: usize,
        }

        let mut rejection_counts = std::collections::BTreeMap::<String, usize>::new();
        for candidate in &self.rejected {
            *rejection_counts
                .entry(format!("{:?}", candidate.reason))
                .or_default() += 1;
        }
        let rejection_summary = rejection_counts
            .into_iter()
            .map(|(reason, records)| RejectionSummaryRow { reason, records })
            .collect::<Vec<_>>();
        output.push_str("\nRejected candidates by reason:\n");
        output.push_str(
            &Table::new(rejection_summary)
                .with(Style::modern_rounded())
                .to_string(),
        );

        const REJECTION_DETAIL_LIMIT: usize = 20;
        let visible_rejections = self.rejected.len().min(REJECTION_DETAIL_LIMIT);
        let mut rows = Vec::with_capacity(self.selected.len() + visible_rejections);
        rows.extend(self.selected.iter().map(|candidate| {
            RecordRow {
                outcome: "Selected".to_string(),
                substance: candidate.substance.clone(),
                library: candidate.library.clone(),
                record_key: candidate.record_key.clone(),
                rank: candidate.library_rank.to_string(),
                elements: candidate.elements.join(", "),
                physical_state: candidate
                    .physical_state
                    .map(|state| format!("{state:?}"))
                    .unwrap_or_else(|| "unknown".to_string()),
                temperature_support: format!("{:?}", candidate.temperature_support),
                coefficient_intervals: display_intervals(&candidate.temperature_intervals),
                reason: "-".to_string(),
            }
        }));
        rows.extend(
            self.rejected
                .iter()
                .take(visible_rejections)
                .map(|candidate| RecordRow {
                    outcome: "Rejected".to_string(),
                    substance: candidate.substance.clone(),
                    library: candidate.library.clone(),
                    record_key: "-".to_string(),
                    rank: "-".to_string(),
                    elements: "-".to_string(),
                    physical_state: "-".to_string(),
                    temperature_support: "-".to_string(),
                    coefficient_intervals: "-".to_string(),
                    reason: format!("{:?}", candidate.reason),
                }),
        );
        output.push_str(&format!(
            "\nSelection decisions ({} of {} rejected details shown):\n",
            visible_rejections,
            self.rejected.len()
        ));
        output.push_str(&Table::new(rows).with(Style::modern_rounded()).to_string());
        output
    }
}

fn display_or_dash(values: &[String]) -> String {
    if values.is_empty() {
        "-".to_string()
    } else {
        values.join(", ")
    }
}

fn display_intervals(intervals: &[(f64, f64)]) -> String {
    if intervals.is_empty() {
        return "-".to_string();
    }
    intervals
        .iter()
        .map(|(lower, upper)| format!("{lower}..{upper} K"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// Explicit assignment of selected records to one physical phase.
///
/// Candidate selection answers "which records satisfy the catalog policy?";
/// it must not answer "which activity model should this phase use?".  This
/// value keeps that decision visible at the production boundary.  Components
/// are identified by their exact `record_key`, not by a broadened base name,
/// so condensed polymorphs such as `Fe(a)` and `Fe(c)` cannot be silently
/// substituted for one another.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EquilibriumCandidatePhaseAssignment {
    phase_id: PhaseId,
    physical_state: PhysicalState,
    model: PhaseModel,
    record_keys: Vec<String>,
}

impl EquilibriumCandidatePhaseAssignment {
    /// Creates one explicit phase assignment.
    pub fn new(
        phase_id: PhaseId,
        physical_state: PhysicalState,
        model: PhaseModel,
        record_keys: Vec<String>,
    ) -> Self {
        Self {
            phase_id,
            physical_state,
            model,
            record_keys,
        }
    }

    /// Convenience constructor for the currently supported ideal-gas model.
    pub fn ideal_gas(phase_id: PhaseId, record_keys: Vec<String>) -> Self {
        Self::new(
            phase_id,
            PhysicalState::Gas,
            PhaseModel::IdealGas,
            record_keys,
        )
    }

    /// Convenience constructor for a one-component pure condensed phase.
    pub fn pure_condensed(
        phase_id: PhaseId,
        physical_state: PhysicalState,
        record_keys: Vec<String>,
    ) -> Self {
        Self::new(
            phase_id,
            physical_state,
            PhaseModel::PureCondensed,
            record_keys,
        )
    }

    /// Convenience constructor for an explicitly ideal condensed solution.
    pub fn ideal_solution(
        phase_id: PhaseId,
        physical_state: PhysicalState,
        record_keys: Vec<String>,
    ) -> Self {
        Self::new(
            phase_id,
            physical_state,
            PhaseModel::IdealSolution,
            record_keys,
        )
    }

    pub fn phase_id(&self) -> &PhaseId {
        &self.phase_id
    }

    pub fn physical_state(&self) -> PhysicalState {
        self.physical_state
    }

    pub fn model(&self) -> PhaseModel {
        self.model
    }

    pub fn record_keys(&self) -> &[String] {
        &self.record_keys
    }
}

/// Physical phase plan that turns selected catalog records into a solver
/// specification.
///
/// The plan is deliberately separate from [`EquilibriumCandidatePolicy`].
/// The former is a user/model decision; the latter is a repository search
/// decision.  Keeping them separate prevents a broad element search from
/// accidentally creating an ideal-gas phase or a solution model.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EquilibriumCandidatePhasePlan {
    assignments: Vec<EquilibriumCandidatePhaseAssignment>,
}

impl EquilibriumCandidatePhasePlan {
    pub fn new(assignments: Vec<EquilibriumCandidatePhaseAssignment>) -> Self {
        Self { assignments }
    }

    pub fn assignments(&self) -> &[EquilibriumCandidatePhaseAssignment] {
        &self.assignments
    }

    /// Builds a typed specification and pins each selected record to the
    /// library reported by the selection transaction.
    pub fn build_spec(
        &self,
        selection: &EquilibriumCandidateSelectionReport,
    ) -> Result<SubstanceSystemSpec, SubstanceSystemFactoryError> {
        let selected_by_key: HashMap<_, _> = selection
            .selected()
            .iter()
            .map(|candidate| (candidate.record_key().to_string(), candidate))
            .collect();
        if selected_by_key.len() != selection.selected().len() {
            return Err(invalid_plan(
                "candidate selection contains duplicate record keys",
            ));
        }

        let mut assigned = HashSet::new();
        let mut phase_specs = Vec::with_capacity(self.assignments.len());
        let mut explicit_libraries = HashMap::with_capacity(selected_by_key.len());
        let mut library_order = selection
            .selected()
            .iter()
            .map(|candidate| (candidate.library_rank(), candidate.library().to_string()))
            .collect::<Vec<_>>();
        library_order.sort_by_key(|(rank, _)| *rank);
        library_order.dedup_by(|left, right| left.1 == right.1);

        for assignment in &self.assignments {
            let mut components = Vec::with_capacity(assignment.record_keys.len());
            for record_key in &assignment.record_keys {
                let Some(candidate) = selected_by_key.get(record_key) else {
                    return Err(invalid_plan(format!(
                        "phase {:?} references unselected record '{}'",
                        assignment.phase_id.as_option(),
                        record_key
                    )));
                };
                if !assigned.insert(record_key.clone()) {
                    return Err(invalid_plan(format!(
                        "record '{}' is assigned to more than one phase",
                        record_key
                    )));
                }
                components.push(record_key.clone());
                explicit_libraries.insert(record_key.clone(), candidate.library().to_string());
            }
            let phase = PhaseSpec::new(
                assignment.phase_id.clone(),
                components,
                assignment.physical_state,
                assignment.model,
            )
            .map_err(|error| invalid_plan(error.to_string()))?;
            phase_specs.push(phase);
        }

        if assigned.len() != selected_by_key.len() {
            let missing = selected_by_key
                .keys()
                .filter(|record_key| !assigned.contains(*record_key))
                .cloned()
                .collect::<Vec<_>>();
            return Err(invalid_plan(format!(
                "selected records were not assigned to a phase: {missing:?}"
            )));
        }

        SubstanceSystemSpec::from_phases(phase_specs).map(|spec| {
            spec.with_lookup_policy(
                library_order
                    .iter()
                    .map(|(_, library)| library.clone())
                    .collect(),
                library_order
                    .iter()
                    .map(|(_, library)| library.clone())
                    .collect(),
                Some(explicit_libraries),
                false,
            )
        })
    }
}

fn invalid_plan(reason: impl Into<String>) -> SubstanceSystemFactoryError {
    SubstanceSystemFactoryError::InvalidSpecification {
        field: "candidate phase plan".to_string(),
        reason: reason.into(),
    }
}

/// Typed errors raised before any equilibrium problem is constructed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CandidateSelectionError {
    InvalidPolicy(String),
    EmptyElementSet,
    UnknownLibrary(String),
}

impl fmt::Display for CandidateSelectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPolicy(message) => write!(f, "invalid candidate policy: {message}"),
            Self::EmptyElementSet => write!(f, "candidate selection requires at least one element"),
            Self::UnknownLibrary(library) => {
                write!(f, "unknown thermochemical library '{library}'")
            }
        }
    }
}

impl std::error::Error for CandidateSelectionError {}

/// Selects real thermochemical records without mutating the repository.
pub struct EquilibriumCandidateSelector {
    repository: Arc<ThermoRepository>,
}

impl EquilibriumCandidateSelector {
    pub fn new(repository: Arc<ThermoRepository>) -> Self {
        Self { repository }
    }

    pub fn repository(&self) -> &Arc<ThermoRepository> {
        &self.repository
    }

    /// Selects records for a validated closed elemental inventory.
    ///
    /// Only the nonzero element directions in the inventory are used for the
    /// catalog query. Amounts remain physical conservation data for the later
    /// bridge and are never interpreted as species amounts by this selector.
    pub fn select_inventory(
        &self,
        inventory: &ElementInventory,
        policy: EquilibriumCandidatePolicy,
    ) -> Result<EquilibriumCandidateSelectionReport, CandidateSelectionError> {
        let elements = inventory
            .element_labels()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        self.select(&elements, policy)
    }

    /// Performs typed selection while retaining both the immutable physical
    /// inventory and the full catalog selected/rejected report.
    pub fn select_inventory_with_provenance(
        &self,
        inventory: ElementInventory,
        policy: EquilibriumCandidatePolicy,
    ) -> Result<ElementInventoryCandidateSelection, CandidateSelectionError> {
        let report = self.select_inventory(&inventory, policy)?;
        Ok(ElementInventoryCandidateSelection { inventory, report })
    }

    /// Performs one deterministic, auditable selection transaction.
    pub fn select(
        &self,
        elements: &[String],
        policy: EquilibriumCandidatePolicy,
    ) -> Result<EquilibriumCandidateSelectionReport, CandidateSelectionError> {
        let requested_elements = normalize_elements(elements)?;
        let libraries = ordered_libraries(&self.repository, &policy)?;
        let library_ranks: HashMap<_, _> = libraries
            .iter()
            .enumerate()
            .map(|(rank, library)| (library.clone(), rank))
            .collect();
        let requested_set: HashSet<_> = requested_elements.iter().cloned().collect();

        let mut element_sets: HashMap<(String, String), HashSet<String>> = HashMap::new();
        for (element, pairs) in self.repository.ElementsData.iter() {
            for pair in pairs {
                if pair.len() < 2 {
                    continue;
                }
                let library = ThermoData::canonical_library_name(&pair[1]);
                if library_ranks.contains_key(&library) {
                    element_sets
                        .entry((library, pair[0].clone()))
                        .or_default()
                        .insert(element.clone());
                }
            }
        }

        let mut indexed_pairs_by_element: HashMap<String, HashSet<(String, String)>> =
            requested_elements
                .iter()
                .cloned()
                .map(|element| (element, HashSet::new()))
                .collect();
        for ((library, substance), elements) in &element_sets {
            for element in elements {
                if let Some(indexed_pairs) = indexed_pairs_by_element.get_mut(element) {
                    indexed_pairs.insert((library.clone(), substance.clone()));
                }
            }
        }
        let index_coverage = requested_elements
            .iter()
            .map(|element| {
                let indexed_pairs = &indexed_pairs_by_element[element];
                let indexed_libraries = libraries
                    .iter()
                    .filter(|library| {
                        indexed_pairs
                            .iter()
                            .any(|(indexed_library, _)| indexed_library == *library)
                    })
                    .cloned()
                    .collect::<Vec<_>>();
                let libraries_without_indexed_pairs = libraries
                    .iter()
                    .filter(|library| !indexed_libraries.contains(library))
                    .cloned()
                    .collect();
                CandidateElementIndexCoverage {
                    element: element.clone(),
                    indexed_pair_count: indexed_pairs.len(),
                    indexed_libraries,
                    libraries_without_indexed_pairs,
                }
            })
            .collect::<Vec<_>>();

        let mut keys: Vec<_> = element_sets.keys().cloned().collect();
        keys.sort_by(|left, right| {
            library_ranks[&left.0]
                .cmp(&library_ranks[&right.0])
                .then_with(|| left.1.cmp(&right.1))
        });

        let mut selected = Vec::new();
        let mut rejected = Vec::new();
        let mut truncated = false;
        let mut selected_substances = HashSet::new();
        for (library, substance) in keys {
            let elements = &element_sets[&(library.clone(), substance.clone())];
            if !element_match(&requested_set, elements, policy.element_mode()) {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::ElementSetMismatch,
                ));
                continue;
            }
            let Some(records) = self.repository.LibThermoData.get(&library) else {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::MissingRecord,
                ));
                continue;
            };
            let Some(data) = records.get(&substance) else {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::MissingRecord,
                ));
                continue;
            };
            let query = crate::Thermodynamics::physical_state::ThermoRecordQuery::new(&substance);
            let Some(record) = self
                .repository
                .resolve_thermo_record(&library, &query)
                .map_err(|_| CandidateSelectionError::UnknownLibrary(library.clone()))?
            else {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::MissingRecord,
                ));
                continue;
            };
            if !physical_state_match(record.physical_state, policy.physical_states()) {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::PhysicalStateMismatch,
                ));
                continue;
            }
            let (support, intervals) =
                temperature_support(&library, data, policy.temperature_range());
            if support == CandidateTemperatureSupport::Unsupported {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::TemperatureUnsupported,
                ));
                continue;
            }
            if selected_substances.contains(&substance) {
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::LibraryNotPreferred,
                ));
                continue;
            }
            if policy
                .max_candidates()
                .is_some_and(|limit| selected.len() >= limit)
            {
                truncated = true;
                rejected.push(rejection(
                    &substance,
                    &library,
                    CandidateRejectionReason::CandidateLimit,
                ));
                continue;
            }
            let library_rank = library_ranks[&library];
            let mut elements = elements.iter().cloned().collect::<Vec<_>>();
            elements.sort();
            selected.push(EquilibriumCandidate {
                substance: substance.clone(),
                library,
                record_key: record.record_key,
                physical_state: record.physical_state,
                elements,
                temperature_support: support,
                temperature_intervals: intervals,
                library_rank,
            });
            selected_substances.insert(substance);
        }

        Ok(EquilibriumCandidateSelectionReport {
            requested_elements,
            policy,
            index_coverage,
            selected,
            rejected,
            truncated,
        })
    }
}

fn normalize_elements(elements: &[String]) -> Result<Vec<String>, CandidateSelectionError> {
    let mut normalized: Vec<_> = elements
        .iter()
        .map(|element| element.trim().to_string())
        .filter(|element| !element.is_empty())
        .collect();
    normalized.sort();
    normalized.dedup();
    if normalized.is_empty() {
        return Err(CandidateSelectionError::EmptyElementSet);
    }
    Ok(normalized)
}

fn ordered_libraries(
    repository: &ThermoRepository,
    policy: &EquilibriumCandidatePolicy,
) -> Result<Vec<String>, CandidateSelectionError> {
    let source = if policy.allowed_libraries().is_empty() {
        repository.thermo_libs.as_ref().clone()
    } else {
        policy.allowed_libraries().to_vec()
    };
    let mut libraries = Vec::new();
    for library in source {
        let canonical = ThermoData::canonical_library_name(&library);
        if !repository.LibThermoData.contains_key(&canonical) {
            return Err(CandidateSelectionError::UnknownLibrary(library));
        }
        if !libraries.contains(&canonical) {
            libraries.push(canonical);
        }
    }
    Ok(libraries)
}

fn element_match(
    requested: &HashSet<String>,
    candidate: &HashSet<String>,
    mode: ElementSearchMode,
) -> bool {
    match mode {
        ElementSearchMode::AnyRequested => !requested.is_disjoint(candidate),
        ElementSearchMode::SubsetOf => candidate.is_subset(requested),
        ElementSearchMode::ExactSet => candidate == requested,
    }
}

fn physical_state_match(
    observed: Option<PhysicalState>,
    requested: Option<&[PhysicalState]>,
) -> bool {
    requested.is_none_or(|states| {
        observed.is_some_and(|observed| states.iter().any(|state| state.accepts(observed)))
    })
}

fn rejection(
    substance: &str,
    library: &str,
    reason: CandidateRejectionReason,
) -> CandidateRejection {
    CandidateRejection {
        substance: substance.to_string(),
        library: library.to_string(),
        reason,
    }
}

fn temperature_support(
    library: &str,
    data: &Value,
    requested: Option<CandidateTemperatureRange>,
) -> (CandidateTemperatureSupport, Vec<(f64, f64)>) {
    let Some(requested) = requested else {
        return (CandidateTemperatureSupport::Unknown, Vec::new());
    };
    let has_native_format = matches!(
        ThermoData::canonical_library_name(library).as_str(),
        "NASA_gas" | "NASA_cond" | "NIST"
    );
    let ranges = if has_native_format {
        native_temperature_ranges(library, data).unwrap_or_default()
    } else {
        temperature_ranges(data)
    };
    if ranges.is_empty() {
        return (CandidateTemperatureSupport::Unknown, ranges);
    }
    let support =
        if temperature_intervals_cover_range(&ranges, requested.lower(), requested.upper()) {
            CandidateTemperatureSupport::Supported
        } else {
            CandidateTemperatureSupport::Unsupported
        };
    (support, ranges)
}

fn native_temperature_ranges(library: &str, data: &Value) -> Option<Vec<(f64, f64)>> {
    match ThermoData::canonical_library_name(library).as_str() {
        "NASA_gas" | "NASA_cond" => NASAdata::temperature_intervals_from_payload(data),
        "NIST" => NISTdata::temperature_intervals_from_payload(data),
        _ => None,
    }
}

/// Extracts only interval-like fields, avoiding accidental interpretation of
/// arbitrary coefficient arrays as temperature ranges.
fn temperature_ranges(value: &Value) -> Vec<(f64, f64)> {
    let mut ranges = Vec::new();
    if let Value::Object(object) = value {
        for (key, value) in object {
            let key_lower = key.to_ascii_lowercase();
            let hinted =
                key == "T" || key_lower.contains("temperature") || key_lower.contains("range");
            if hinted {
                collect_ranges(value, &mut ranges);
            }
        }
    }
    ranges.sort_by(|left, right| left.partial_cmp(right).unwrap_or(std::cmp::Ordering::Equal));
    ranges.dedup();
    ranges
}

fn collect_ranges(value: &Value, ranges: &mut Vec<(f64, f64)>) {
    match value {
        Value::Array(values) if values.len() == 2 => {
            if let (Some(lower), Some(upper)) = (values[0].as_f64(), values[1].as_f64()) {
                if lower.is_finite() && upper.is_finite() && lower > 0.0 && lower <= upper {
                    ranges.push((lower, upper));
                    return;
                }
            }
            for value in values {
                collect_ranges(value, ranges);
            }
        }
        Value::Array(values) => {
            for value in values {
                collect_ranges(value, ranges);
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Thermodynamics::DBhandlers::thermo_api::ThermoCalculator;
    use serde_json::json;
    use std::collections::HashMap;

    #[test]
    fn policy_validates_temperature_and_candidate_limits() {
        assert!(CandidateTemperatureRange::new(300.0, 1000.0).is_ok());
        assert!(CandidateTemperatureRange::new(0.0, 1000.0).is_err());
        assert!(
            EquilibriumCandidatePolicy::default()
                .with_max_candidates(0)
                .is_err()
        );
    }

    #[test]
    fn temperature_metadata_is_conservative() {
        let data = serde_json::json!({"T": [[200.0, 1000.0], [1000.0, 6000.0]], "Cp": [1.0]});
        assert_eq!(
            temperature_support(
                "metadata_only",
                &data,
                Some(CandidateTemperatureRange::new(300.0, 500.0).unwrap())
            ),
            (
                CandidateTemperatureSupport::Supported,
                vec![(200.0, 1000.0), (1000.0, 6000.0)]
            )
        );
        assert_eq!(
            temperature_support(
                "metadata_only",
                &data,
                Some(CandidateTemperatureRange::new(7000.0, 8000.0).unwrap())
            ),
            (
                CandidateTemperatureSupport::Unsupported,
                vec![(200.0, 1000.0), (1000.0, 6000.0)]
            )
        );
        assert_eq!(
            temperature_support(
                "NASA_gas",
                &serde_json::json!({"Cp": [1.0]}),
                Some(CandidateTemperatureRange::new(300.0, 500.0).unwrap())
            ),
            (CandidateTemperatureSupport::Unknown, Vec::new())
        );
        assert_eq!(
            temperature_support(
                "NASA_gas",
                &data,
                Some(CandidateTemperatureRange::new(300.0, 500.0).unwrap())
            ),
            (CandidateTemperatureSupport::Unknown, Vec::new()),
            "generic metadata must not override a malformed known-native payload"
        );
    }

    #[test]
    fn adjacent_temperature_intervals_cover_range_but_gaps_do_not() {
        assert!(temperature_intervals_cover_range(
            &[(200.0, 1000.0), (1000.0, 6000.0)],
            300.0,
            5500.0
        ));
        assert!(!temperature_intervals_cover_range(
            &[(200.0, 900.0), (1000.0, 6000.0)],
            300.0,
            5500.0
        ));
        assert!(temperature_intervals_cover_range(
            &[(200.0, 300.0), (400.0, 2000.0)],
            500.0,
            1500.0
        ));
        assert!(!temperature_intervals_cover_range(
            &[(200.0, 300.0), (400.0, 2000.0)],
            350.0,
            1500.0
        ));
        assert!(!temperature_intervals_cover_range(
            &[(300.0, 1000.0), (1000.0, 6000.0)],
            250.0,
            5500.0
        ));
        assert!(temperature_intervals_cover_range(
            &[(200.0, 1000.0)],
            200.0,
            1000.0
        ));
        assert!(temperature_intervals_cover_range(
            &[(200.0, 1000.0)],
            1000.0,
            1000.0
        ));
        assert!(!temperature_intervals_cover_range(
            &[(200.0, 1000.0)],
            1000.1,
            1000.1
        ));
    }

    #[test]
    fn bundled_nasa_payload_temperature_screen_uses_native_coefficient_ranges() {
        let repository = ThermoData::try_default_repository().unwrap();
        let payload = &repository.LibThermoData["NASA_gas"]["H2O"];
        let intervals = native_temperature_ranges("NASA_gas", payload)
            .expect("NASA payload should expose native intervals");
        assert_eq!(intervals, vec![(200.0, 1000.0), (1000.0, 6000.0)]);
        let mut handler = NASAdata::new();
        handler.from_serde(payload.clone()).unwrap();
        handler.parse_coefficients().unwrap();
        assert_eq!(
            handler.valid_temperature_intervals().unwrap(),
            intervals,
            "discovery extractor must match the production handler"
        );
        assert_eq!(
            temperature_support(
                "NASA_gas",
                payload,
                Some(CandidateTemperatureRange::new(900.0, 1500.0).unwrap()),
            ),
            (
                CandidateTemperatureSupport::Supported,
                vec![(200.0, 1000.0), (1000.0, 6000.0)]
            )
        );
        assert_eq!(
            temperature_support(
                "NASA_gas",
                payload,
                Some(CandidateTemperatureRange::new(100.0, 300.0).unwrap()),
            ),
            (
                CandidateTemperatureSupport::Unsupported,
                vec![(200.0, 1000.0), (1000.0, 6000.0)]
            )
        );
    }

    #[test]
    fn bundled_nasa_temperature_extractor_matches_every_native_record() {
        let repository = ThermoData::try_default_repository().unwrap();
        let mut comparable = 0;
        let mut unsupported = 0;
        for library in ["NASA_gas", "NASA_cond"] {
            for (substance, payload) in &repository.LibThermoData[library] {
                let mut handler = NASAdata::new();
                handler.from_serde(payload.clone()).unwrap();
                match handler.parse_coefficients() {
                    Ok(()) => {
                        let fast = NASAdata::temperature_intervals_from_payload(payload)
                            .unwrap_or_else(|| {
                                panic!("missing intervals for {library}/{substance}")
                            });
                        assert_eq!(
                            fast,
                            handler.valid_temperature_intervals().unwrap(),
                            "interval mismatch for {library}/{substance}"
                        );
                        comparable += 1;
                    }
                    Err(_) => {
                        assert!(
                            NASAdata::temperature_intervals_from_payload(payload).is_none(),
                            "fast extractor must not claim support where the native parser rejects {library}/{substance}"
                        );
                        unsupported += 1;
                    }
                }
            }
        }
        assert_eq!(comparable + unsupported, 1_130);
        assert!(comparable > 1_000);
    }

    #[test]
    #[ignore = "manual release-only catalog performance diagnostic; no timing threshold"]
    fn report_nasa_candidate_interval_screening_cost() {
        use std::hint::black_box;
        use std::time::Instant;

        let repository = ThermoData::try_default_repository().unwrap();
        let records = ["NASA_gas", "NASA_cond"]
            .into_iter()
            .flat_map(|library| {
                repository.LibThermoData[library]
                    .iter()
                    .map(move |(name, payload)| (library, name, payload))
            })
            .filter(|(_, _, payload)| {
                let mut handler = NASAdata::new();
                handler.from_serde((*payload).clone()).is_ok()
                    && handler.parse_coefficients().is_ok()
            })
            .collect::<Vec<_>>();
        let rounds = 20;

        let old_started = Instant::now();
        for _ in 0..rounds {
            for (library, _, payload) in &records {
                let mut calculator =
                    crate::Thermodynamics::DBhandlers::thermo_api::create_thermal_by_name(library);
                calculator.from_serde((*payload).clone()).unwrap();
                calculator.parse_coefficients().unwrap();
                black_box(calculator.valid_temperature_intervals().unwrap());
            }
        }
        let old_elapsed = old_started.elapsed();

        let fast_started = Instant::now();
        for _ in 0..rounds {
            for (library, _, payload) in &records {
                black_box(native_temperature_ranges(library, payload).unwrap());
            }
        }
        let fast_elapsed = fast_started.elapsed();
        let speedup = old_elapsed.as_secs_f64() / fast_elapsed.as_secs_f64();

        println!(
            "NASA discovery interval screening ({rounds} rounds, {} records): full handlers={:.3} ms; lightweight payload scan={:.3} ms; speedup={speedup:.2}x",
            records.len(),
            old_elapsed.as_secs_f64() * 1_000.0,
            fast_elapsed.as_secs_f64() * 1_000.0,
        );
    }

    #[test]
    fn lightweight_native_interval_extractors_reject_malformed_ranges() {
        assert_eq!(
            NASAdata::temperature_intervals_from_payload(
                &json!({"Cp": [200.0, 1000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]})
            ),
            Some(vec![(200.0, 1000.0)])
        );
        assert!(
            NASAdata::temperature_intervals_from_payload(&json!({"Cp": [200.0, 1000.0]})).is_none()
        );
        assert!(
            NASAdata::temperature_intervals_from_payload(
                &json!({"Cp": [0.0, 1000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]})
            )
            .is_none()
        );
        assert_eq!(
            NISTdata::temperature_intervals_from_payload(
                &json!({"T": [[200.0, 1000.0], [1000.0, 6000.0]]})
            ),
            Some(vec![(200.0, 1000.0), (1000.0, 6000.0)])
        );
        let nist_payload = json!({
            "T": [[200.0, 1000.0], [1000.0, 6000.0]],
            "cp": [[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]],
            "dh": 0.0,
            "ds": 0.0
        });
        let mut nist_handler = NISTdata::new();
        nist_handler.from_serde(nist_payload.clone()).unwrap();
        nist_handler.parse_coefficients().unwrap();
        assert_eq!(
            NISTdata::temperature_intervals_from_payload(&nist_payload).unwrap(),
            nist_handler.valid_temperature_intervals().unwrap()
        );
        assert!(NISTdata::temperature_intervals_from_payload(&json!({"T": [[200.0]]})).is_none());
        assert!(
            NISTdata::temperature_intervals_from_payload(&json!({"T": [[1000.0, 200.0]]}))
                .is_none()
        );
    }

    #[test]
    fn selector_is_exact_state_aware_and_does_not_mutate_repository() {
        let repository = Arc::new(ThermoRepository::from_parts(
            vec![
                ("NASA_gas".into(), "CO".into()),
                ("NASA_gas".into(), "CO2".into()),
                ("NASA_cond".into(), "CO2(s)".into()),
            ],
            HashMap::from([
                (
                    "NASA_gas".into(),
                    HashMap::from([
                        (
                            "CO".into(),
                            json!({"T": [[200.0, 6000.0]], "model": "NASA"}),
                        ),
                        (
                            "CO2".into(),
                            json!({"T": [[200.0, 6000.0]], "model": "NASA"}),
                        ),
                    ]),
                ),
                (
                    "NASA_cond".into(),
                    HashMap::from([(
                        "CO2(s)".into(),
                        json!({"Cp": [200.0, 1000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0], "model": "NASA"}),
                    )]),
                ),
            ]),
            HashMap::from([
                (
                    "C".into(),
                    vec![
                        vec!["CO".into(), "NASA_gas".into()],
                        vec!["CO2".into(), "NASA_gas".into()],
                        vec!["CO2(s)".into(), "NASA_cond".into()],
                    ],
                ),
                (
                    "O".into(),
                    vec![
                        vec!["CO".into(), "NASA_gas".into()],
                        vec!["CO2".into(), "NASA_gas".into()],
                        vec!["CO2(s)".into(), "NASA_cond".into()],
                    ],
                ),
            ]),
            vec!["NASA_gas".into(), "NASA_cond".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_gas".into(), "NASA_cond".into()],
            Vec::new(),
        ));
        let before = repository.ElementsData.as_ref().clone();
        let selector = EquilibriumCandidateSelector::new(Arc::clone(&repository));
        let policy = EquilibriumCandidatePolicy::new(ElementSearchMode::ExactSet)
            .with_allowed_libraries(vec!["NASA_cond".into(), "NASA_gas".into()])
            .with_physical_states(vec![PhysicalState::Solid])
            .with_temperature_range(300.0, 900.0)
            .unwrap();
        let report = selector
            .select(&["O".into(), "C".into(), "C".into()], policy)
            .unwrap();

        assert_eq!(report.selected().len(), 1);
        assert_eq!(report.selected()[0].substance(), "CO2(s)");
        assert_eq!(report.selected()[0].library(), "NASA_cond");
        assert_eq!(report.selected()[0].record_key(), "CO2(s)");
        assert_eq!(
            report.selected()[0].temperature_support(),
            CandidateTemperatureSupport::Supported
        );
        assert_eq!(
            report.selected()[0].temperature_intervals(),
            &[(200.0, 1000.0)]
        );
        assert_eq!(
            report.selected()[0].elements(),
            &["C".to_string(), "O".to_string()]
        );
        assert_eq!(report.index_coverage().len(), 2);
        assert!(
            report
                .index_coverage()
                .iter()
                .all(|coverage| coverage.indexed_pair_count() == 3)
        );
        let rendered = report.render_table();
        assert!(rendered.contains("Element-index coverage"));
        assert!(rendered.contains("index entries only; not a payload audit"));
        assert!(rendered.contains("NASA_cond"));
        assert!(rendered.contains("CO2(s)"));
        assert!(rendered.contains("Supported"));
        assert!(rendered.contains("200..1000 K"));
        assert_eq!(repository.ElementsData.as_ref(), &before);
    }

    #[test]
    fn typed_element_inventory_uses_the_same_deterministic_catalog_query() {
        let repository = Arc::new(ThermoRepository::from_parts(
            vec![("NASA_gas".into(), "H2O".into())],
            HashMap::from([(
                "NASA_gas".into(),
                HashMap::from([(
                    "H2O".into(),
                    json!({"T": [[200.0, 6000.0]], "model": "NASA"}),
                )]),
            )]),
            HashMap::from([
                ("H".into(), vec![vec!["H2O".into(), "NASA_gas".into()]]),
                ("O".into(), vec![vec!["H2O".into(), "NASA_gas".into()]]),
            ]),
            vec!["NASA_gas".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_gas".into()],
            Vec::new(),
        ));
        let selector = EquilibriumCandidateSelector::new(repository);
        let inventory = ElementInventory::from_amounts([("O", 1.0), ("H", 2.0)]).unwrap();
        let typed = selector
            .select_inventory(&inventory, EquilibriumCandidatePolicy::default())
            .unwrap();
        let strings = selector
            .select(
                &["H".into(), "O".into()],
                EquilibriumCandidatePolicy::default(),
            )
            .unwrap();

        assert_eq!(typed, strings);
        assert_eq!(typed.requested_elements(), ["H", "O"]);
        assert_eq!(typed.selected()[0].substance(), "H2O");

        let provenance = selector
            .select_inventory_with_provenance(
                inventory.clone(),
                EquilibriumCandidatePolicy::default(),
            )
            .unwrap();
        assert_eq!(provenance.inventory(), &inventory);
        assert_eq!(provenance.report(), &typed);
    }

    #[test]
    fn element_modes_library_allowlist_and_duplicate_source_order_are_explicit() {
        fn repository() -> Arc<ThermoRepository> {
            let gas_records: HashMap<String, Value> = HashMap::from([
                (
                    "H2".into(),
                    json!({"Cp": [200.0, 6000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
                ),
                (
                    "O2".into(),
                    json!({"Cp": [200.0, 6000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
                ),
                (
                    "H2O".into(),
                    json!({"Cp": [200.0, 6000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
                ),
                (
                    "CO".into(),
                    json!({"Cp": [200.0, 6000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
                ),
                (
                    "CH4".into(),
                    json!({"Cp": [200.0, 6000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
                ),
            ]);
            let condensed_records: HashMap<String, Value> = HashMap::from([(
                "H2O".into(),
                json!({"Cp": [200.0, 1000.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]}),
            )]);
            let mut addresses = gas_records
                .keys()
                .map(|name| ("NASA_gas".into(), name.clone()))
                .collect::<Vec<_>>();
            addresses.push(("NASA_cond".into(), "H2O".into()));
            let elements = HashMap::from([
                (
                    "H".into(),
                    vec![
                        vec!["H2".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_gas".into()],
                        vec!["CH4".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_cond".into()],
                    ],
                ),
                (
                    "O".into(),
                    vec![
                        vec!["O2".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_gas".into()],
                        vec!["CO".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_cond".into()],
                    ],
                ),
                (
                    "C".into(),
                    vec![
                        vec!["CO".into(), "NASA_gas".into()],
                        vec!["CH4".into(), "NASA_gas".into()],
                    ],
                ),
            ]);
            Arc::new(ThermoRepository::from_parts(
                addresses,
                HashMap::from([
                    ("NASA_gas".into(), gas_records),
                    ("NASA_cond".into(), condensed_records),
                ]),
                elements,
                vec!["NASA_gas".into(), "NASA_cond".into()],
                HashMap::new(),
                HashMap::new(),
                vec!["NASA_gas".into(), "NASA_cond".into()],
                Vec::new(),
            ))
        }

        let selector = EquilibriumCandidateSelector::new(repository());
        let requested = ["H".into(), "O".into()];

        let any_requested = selector
            .select(
                &requested,
                EquilibriumCandidatePolicy::new(ElementSearchMode::AnyRequested)
                    .with_allowed_libraries(vec!["NASA_gas".into()]),
            )
            .unwrap();
        let any_names = any_requested
            .selected()
            .iter()
            .map(|candidate| candidate.substance())
            .collect::<HashSet<_>>();
        assert_eq!(any_names, HashSet::from(["H2", "O2", "H2O", "CO", "CH4"]));
        assert!(
            any_requested
                .selected()
                .iter()
                .all(|candidate| candidate.library() == "NASA_gas")
        );
        assert!(
            !any_requested
                .selected()
                .iter()
                .any(|candidate| candidate.library() == "NASA_cond")
        );

        let subset = selector
            .select(
                &requested,
                EquilibriumCandidatePolicy::new(ElementSearchMode::SubsetOf)
                    .with_allowed_libraries(vec!["NASA_gas".into()]),
            )
            .unwrap();
        let subset_names = subset
            .selected()
            .iter()
            .map(|candidate| candidate.substance())
            .collect::<HashSet<_>>();
        assert_eq!(subset_names, HashSet::from(["H2", "O2", "H2O"]));
        assert!(subset.rejected().iter().any(|candidate| {
            candidate.substance() == "CO"
                && candidate.reason() == &CandidateRejectionReason::ElementSetMismatch
        }));

        let exact = selector
            .select(
                &requested,
                EquilibriumCandidatePolicy::new(ElementSearchMode::ExactSet)
                    .with_allowed_libraries(vec!["NASA_gas".into()]),
            )
            .unwrap();
        assert_eq!(
            exact
                .selected()
                .iter()
                .map(|candidate| candidate.substance())
                .collect::<Vec<_>>(),
            vec!["H2O"]
        );

        let alias = selector
            .select(
                &requested,
                EquilibriumCandidatePolicy::new(ElementSearchMode::ExactSet)
                    .with_allowed_libraries(vec!["Cantera_nasa_base_gas".into()]),
            )
            .unwrap();
        assert_eq!(alias.selected().len(), 1);
        assert_eq!(alias.selected()[0].library(), "NASA_gas");

        for (preference, expected_library) in [
            (vec!["NASA_gas".into(), "NASA_cond".into()], "NASA_gas"),
            (vec!["NASA_cond".into(), "NASA_gas".into()], "NASA_cond"),
        ] {
            let duplicate_report = selector
                .select(
                    &requested,
                    EquilibriumCandidatePolicy::new(ElementSearchMode::ExactSet)
                        .with_allowed_libraries(preference),
                )
                .unwrap();
            assert_eq!(duplicate_report.selected().len(), 1);
            assert_eq!(duplicate_report.selected()[0].substance(), "H2O");
            assert_eq!(duplicate_report.selected()[0].library(), expected_library);
            assert!(duplicate_report.rejected().iter().any(|candidate| {
                candidate.substance() == "H2O"
                    && candidate.reason() == &CandidateRejectionReason::LibraryNotPreferred
            }));
        }
    }

    #[test]
    fn subset_inventory_selection_is_deterministic_and_excludes_absent_elements() {
        fn repository() -> Arc<ThermoRepository> {
            let records = ["H2", "O2", "H2O", "OH", "CO", "CO2", "N2"];
            Arc::new(ThermoRepository::from_parts(
                records
                    .iter()
                    .map(|substance| ("NASA_gas".into(), (*substance).into()))
                    .collect(),
                HashMap::from([(
                    "NASA_gas".into(),
                    records
                        .iter()
                        .map(|substance| ((*substance).into(), json!({"T": [[200.0, 6000.0]]})))
                        .collect(),
                )]),
                HashMap::from([
                    (
                        "H".into(),
                        vec![
                            vec!["H2".into(), "NASA_gas".into()],
                            vec!["H2O".into(), "NASA_gas".into()],
                            vec!["OH".into(), "NASA_gas".into()],
                            vec!["CO".into(), "NASA_gas".into()],
                            vec!["CO2".into(), "NASA_gas".into()],
                        ],
                    ),
                    (
                        "O".into(),
                        vec![
                            vec!["O2".into(), "NASA_gas".into()],
                            vec!["H2O".into(), "NASA_gas".into()],
                            vec!["OH".into(), "NASA_gas".into()],
                            vec!["CO".into(), "NASA_gas".into()],
                            vec!["CO2".into(), "NASA_gas".into()],
                        ],
                    ),
                    (
                        "C".into(),
                        vec![
                            vec!["CO".into(), "NASA_gas".into()],
                            vec!["CO2".into(), "NASA_gas".into()],
                        ],
                    ),
                    ("N".into(), vec![vec!["N2".into(), "NASA_gas".into()]]),
                ]),
                vec!["NASA_gas".into()],
                HashMap::new(),
                HashMap::new(),
                vec!["NASA_gas".into()],
                Vec::new(),
            ))
        }

        let policy = EquilibriumCandidatePolicy::default()
            .with_temperature_range(300.0, 1200.0)
            .unwrap();
        let inventory = ElementInventory::from_amounts([("O", 2.0), ("H", 4.0)]).unwrap();
        let first = EquilibriumCandidateSelector::new(repository())
            .select_inventory(&inventory, policy.clone())
            .unwrap();
        let second = EquilibriumCandidateSelector::new(repository())
            .select_inventory(&inventory, policy.clone())
            .unwrap();

        assert_eq!(first, second);
        assert_eq!(
            first
                .selected()
                .iter()
                .map(|candidate| candidate.substance())
                .collect::<Vec<_>>(),
            vec!["H2", "H2O", "O2", "OH"]
        );
        assert!(first.selected().iter().all(|candidate| {
            candidate
                .elements()
                .iter()
                .all(|element| element == "H" || element == "O")
        }));
        assert!(first.rejected().iter().any(|rejection| {
            rejection.substance() == "CO"
                && rejection.reason() == &CandidateRejectionReason::ElementSetMismatch
        }));
        assert!(first.rejected().iter().any(|rejection| {
            rejection.substance() == "N2"
                && rejection.reason() == &CandidateRejectionReason::ElementSetMismatch
        }));

        let limited = EquilibriumCandidateSelector::new(repository())
            .select_inventory(&inventory, policy.with_max_candidates(2).unwrap())
            .unwrap();
        assert_eq!(limited.selected().len(), 2);
        assert!(limited.is_truncated());
        assert!(
            limited
                .rejected()
                .iter()
                .any(|rejection| rejection.reason() == &CandidateRejectionReason::CandidateLimit)
        );
    }

    #[test]
    fn candidate_limit_can_remove_the_only_inventory_representable_candidate_set() {
        let records = ["H2", "H2O", "O2"];
        let repository = Arc::new(ThermoRepository::from_parts(
            records
                .iter()
                .map(|substance| ("NASA_gas".into(), (*substance).into()))
                .collect(),
            HashMap::from([(
                "NASA_gas".into(),
                records
                    .iter()
                    .map(|substance| ((*substance).into(), json!({"T": [[200.0, 6000.0]]})))
                    .collect(),
            )]),
            HashMap::from([
                (
                    "H".into(),
                    vec![
                        vec!["H2".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_gas".into()],
                    ],
                ),
                (
                    "O".into(),
                    vec![
                        vec!["H2O".into(), "NASA_gas".into()],
                        vec!["O2".into(), "NASA_gas".into()],
                    ],
                ),
            ]),
            vec!["NASA_gas".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_gas".into()],
            Vec::new(),
        ));
        let selector = EquilibriumCandidateSelector::new(repository);
        let inventory = ElementInventory::from_amounts([("H", 2.0), ("O", 4.0)]).unwrap();
        let policy = EquilibriumCandidatePolicy::default();

        let capped = selector
            .select_inventory(&inventory, policy.clone().with_max_candidates(2).unwrap())
            .unwrap();
        assert_eq!(
            capped
                .selected()
                .iter()
                .map(|candidate| candidate.substance())
                .collect::<Vec<_>>(),
            vec!["H2", "H2O"]
        );
        assert!(capped.is_truncated());
        assert!(capped.rejected().iter().any(|candidate| {
            candidate.substance() == "O2"
                && candidate.reason() == &CandidateRejectionReason::CandidateLimit
        }));

        // With only H2 and H2O, the O balance forces n(H2O)=4 and therefore
        // consumes at least 8 mol of H atoms, exceeding the requested 2 mol.
        // Keeping O2 restores representability: H2O=1, O2=1.5.
        assert!(2.0 * inventory.amount("O").unwrap() > inventory.amount("H").unwrap());
        let uncapped = selector
            .select_inventory(&inventory, policy.with_max_candidates(3).unwrap())
            .unwrap();
        assert_eq!(
            uncapped
                .selected()
                .iter()
                .map(|candidate| candidate.substance())
                .collect::<Vec<_>>(),
            vec!["H2", "H2O", "O2"]
        );
        assert!(!uncapped.is_truncated());
        let represented_inventory = (2.0 * 1.0, 1.0 + 2.0 * 1.5);
        assert_eq!(represented_inventory.0, inventory.amount("H").unwrap());
        assert_eq!(represented_inventory.1, inventory.amount("O").unwrap());
    }

    #[test]
    fn duplicate_lower_priority_record_does_not_count_as_candidate_truncation() {
        let repository = Arc::new(ThermoRepository::from_parts(
            vec![
                ("NASA_gas".into(), "H2O".into()),
                ("NASA_cond".into(), "H2O".into()),
            ],
            HashMap::from([
                (
                    "NASA_gas".into(),
                    HashMap::from([("H2O".into(), json!({}))]),
                ),
                (
                    "NASA_cond".into(),
                    HashMap::from([("H2O".into(), json!({}))]),
                ),
            ]),
            HashMap::from([
                (
                    "H".into(),
                    vec![
                        vec!["H2O".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_cond".into()],
                    ],
                ),
                (
                    "O".into(),
                    vec![
                        vec!["H2O".into(), "NASA_gas".into()],
                        vec!["H2O".into(), "NASA_cond".into()],
                    ],
                ),
            ]),
            vec!["NASA_gas".into(), "NASA_cond".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_gas".into(), "NASA_cond".into()],
            Vec::new(),
        ));
        let selector = EquilibriumCandidateSelector::new(repository);
        let elements = ["H".into(), "O".into()];
        let policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into(), "NASA_cond".into()])
            .with_max_candidates(1)
            .unwrap();

        let uncapped = selector
            .select(&elements, policy.clone().with_max_candidates(2).unwrap())
            .unwrap();
        let capped = selector.select(&elements, policy).unwrap();

        assert_eq!(uncapped.selected().len(), 1);
        assert_eq!(capped.selected(), uncapped.selected());
        assert!(!capped.is_truncated());
        assert!(capped.rejected().iter().any(|entry| {
            entry.substance() == "H2O"
                && entry.library() == "NASA_cond"
                && entry.reason() == &CandidateRejectionReason::LibraryNotPreferred
        }));
        assert!(
            !capped
                .rejected()
                .iter()
                .any(|entry| entry.reason() == &CandidateRejectionReason::CandidateLimit)
        );
    }

    #[test]
    fn distinct_state_qualified_records_survive_candidate_selection() {
        let repository = Arc::new(ThermoRepository::from_parts(
            vec![
                ("NASA_cond".into(), "Fe(a)".into()),
                ("NASA_cond".into(), "Fe(c)".into()),
            ],
            HashMap::from([(
                "NASA_cond".into(),
                HashMap::from([
                    ("Fe(a)".into(), json!({"T": [[200.0, 1800.0]]})),
                    ("Fe(c)".into(), json!({"T": [[200.0, 1800.0]]})),
                ]),
            )]),
            HashMap::from([(
                "Fe".into(),
                vec![
                    vec!["Fe(a)".into(), "NASA_cond".into()],
                    vec!["Fe(c)".into(), "NASA_cond".into()],
                ],
            )]),
            vec!["NASA_cond".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_cond".into()],
            Vec::new(),
        ));

        let report = EquilibriumCandidateSelector::new(repository)
            .select(
                &["Fe".into()],
                EquilibriumCandidatePolicy::new(ElementSearchMode::SubsetOf)
                    .with_physical_states(vec![PhysicalState::Solid]),
            )
            .unwrap();

        assert_eq!(
            report
                .selected()
                .iter()
                .map(|candidate| candidate.record_key())
                .collect::<Vec<_>>(),
            vec!["Fe(a)", "Fe(c)"]
        );
    }

    #[test]
    fn phase_plan_preserves_exact_record_and_library_provenance() {
        let repository = Arc::new(ThermoRepository::from_parts(
            vec![("NASA_cond".into(), "CO2(s)".into())],
            HashMap::from([(
                "NASA_cond".into(),
                HashMap::from([("CO2(s)".into(), json!({"T": [[200.0, 1000.0]]}))]),
            )]),
            HashMap::from([
                (
                    "C".into(),
                    vec![vec!["CO2(s)".to_string(), "NASA_cond".to_string()]],
                ),
                (
                    "O".into(),
                    vec![vec!["CO2(s)".to_string(), "NASA_cond".to_string()]],
                ),
            ]),
            vec!["NASA_cond".into()],
            HashMap::new(),
            HashMap::new(),
            vec!["NASA_cond".into()],
            Vec::new(),
        ));
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
            .select(
                &["C".to_string(), "O".to_string()],
                EquilibriumCandidatePolicy::new(ElementSearchMode::ExactSet)
                    .with_physical_states(vec![PhysicalState::Solid]),
            )
            .unwrap();
        assert_eq!(selection.selected().len(), 1);

        let plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::pure_condensed(
                PhaseId::new(Some("solid".to_string())),
                PhysicalState::Solid,
                vec!["CO2(s)".into()],
            ),
        ]);
        let spec = plan.build_spec(&selection).unwrap();

        assert_eq!(spec.phases()[0].components(), &["CO2(s)".to_string()]);
        assert_eq!(spec.library_priorities(), &["NASA_cond".to_string()]);
        assert_eq!(spec.permitted_libraries(), &["NASA_cond".to_string()]);
        assert_eq!(
            spec.explicit_search_instructions()
                .and_then(|instructions| instructions.get("CO2(s)")),
            Some(&"NASA_cond".to_string())
        );
        assert!(!spec.search_in_nist());
    }

    #[test]
    fn phase_plan_rejects_unassigned_duplicate_and_unknown_records() {
        let selection = EquilibriumCandidateSelectionReport {
            requested_elements: vec!["C".into()],
            policy: EquilibriumCandidatePolicy::default(),
            index_coverage: Vec::new(),
            selected: vec![EquilibriumCandidate {
                substance: "C(gr)".into(),
                library: "NASA_cond".into(),
                record_key: "C(gr)".into(),
                physical_state: Some(PhysicalState::Solid),
                elements: vec!["C".into()],
                temperature_support: CandidateTemperatureSupport::Unknown,
                temperature_intervals: Vec::new(),
                library_rank: 0,
            }],
            rejected: Vec::new(),
            truncated: false,
        };

        let omitted = EquilibriumCandidatePhasePlan::new(Vec::new());
        assert!(omitted.build_spec(&selection).is_err());

        let unknown = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::pure_condensed(
                PhaseId::new(Some("solid".to_string())),
                PhysicalState::Solid,
                vec!["missing".into()],
            ),
        ]);
        assert!(unknown.build_spec(&selection).is_err());

        let duplicate = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::pure_condensed(
                PhaseId::new(Some("first".to_string())),
                PhysicalState::Solid,
                vec!["C(gr)".into()],
            ),
            EquilibriumCandidatePhaseAssignment::pure_condensed(
                PhaseId::new(Some("second".to_string())),
                PhysicalState::Solid,
                vec!["C(gr)".into()],
            ),
        ]);
        assert!(duplicate.build_spec(&selection).is_err());
    }
}
