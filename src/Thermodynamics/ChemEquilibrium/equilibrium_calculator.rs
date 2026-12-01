//! High-level application facade for the canonical equilibrium workflows.
//!
//! The lower-level `ResolvedPhase*Request` types deliberately expose every
//! physical and numerical boundary. They are appropriate for integrations and
//! diagnostics, but unnecessarily verbose for an application that begins with
//! phase declarations, an inventory, and one requested thermodynamic mode.
//! This module owns only request assembly:
//!
//! ```text
//! phase declarations + lookup policy + inventory + conditions/options
//!                              |
//!                              v
//!              resolve -> canonical P,T/P,H workflow -> typed outcome
//! ```
//!
//! It never implements a solver, fallback, or cache. The returned outcomes
//! retain the resolved system, lookup provenance, numerical reports, and all
//! phase-control evidence from the canonical workflows.

use std::collections::HashMap;
use std::sync::Arc;

use thiserror::Error;

use crate::Thermodynamics::ChemEquilibrium::equilibrium_candidate_selection::{
    CandidateSelectionError, CandidateTemperatureRange, EquilibriumCandidatePhasePlan,
    EquilibriumCandidatePolicy, EquilibriumCandidateSelectionReport, EquilibriumCandidateSelector,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_constraints::{
    EquilibriumConstraint, TemperatureBounds, TotalEnthalpyJoules,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_diagnostics::{
    EquilibriumDiagnosticsMode, EquilibriumDiagnosticsOptions, EquilibriumRangeDiagnosticsPolicy,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_element_inventory::ElementInventory;
use crate::Thermodynamics::ChemEquilibrium::equilibrium_execution::EquilibriumExecutionControl;
use crate::Thermodynamics::ChemEquilibrium::equilibrium_instrumentation::{
    EquilibriumInstrumentationMode, EquilibriumInstrumentationReport, capture_if_enabled,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_multiphase_domain::{
    MultiphaseEquilibriumLayout, MultiphaseInitialComposition,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_nonlinear::ReactionExtentError;
use crate::Thermodynamics::ChemEquilibrium::equilibrium_ph_range::{
    PhEnthalpyGrid, PhRangeError, PhRangeRequest, PhRangeSolution,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_ph_workflow::{
    FixedPressureEnthalpySolution, PhSolveMode, PhTemperatureSolveOptions,
    PreparedPhContinuationState, ResolvedPhaseEnthalpyRequest, ResolvedThermochemistry,
    solve_resolved_ph_transaction,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_problem::{
    EquilibriumConditions, LogMolesInitialGuess,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_solver_policy::SolverPolicy;
use crate::Thermodynamics::ChemEquilibrium::equilibrium_temperature_postprocessing::{
    TemperaturePostprocessingPolicy, TemperaturePostprocessingResult,
    postprocess_temperature_range_solution,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_temperature_range::{
    TemperatureGrid, TemperatureRangeRequest, TemperatureRangeSolution,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_timing::{
    EquilibriumTimingCollector, EquilibriumTimingStage,
};
use crate::Thermodynamics::ChemEquilibrium::equilibrium_timing::{
    EquilibriumTimingMode, EquilibriumTimingReport,
};
use crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_problem::{
    PhaseEquilibriumBuildRequest, PreparedPhaseEquilibriumTemplate, SupportedPhaseModelPolicy,
    build_phase_equilibrium_problem, build_phase_equilibrium_problem_with_timing,
};
use crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_solution::MultiphaseEquilibriumSolution;
use crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_workflow::{
    EquilibriumSolveOptions, PhaseControlPolicy, ResolvedPhaseEquilibriumRequest,
    solve_resolved_pt, solve_resolved_pt_transaction_with_bundle,
};
use crate::Thermodynamics::User_PhaseOrSolution::{
    PhaseSpec, ResolvedPhaseSystem, SubstanceSystemFactoryError, SubstanceSystemSpec,
};
use crate::Thermodynamics::phase_layout::{PhaseComponentId, PhaseId};
use crate::Thermodynamics::physical_state::{NistFallbackPolicy, PhysicalState};
use crate::Thermodynamics::thermo_lib_api::ThermoData;
use crate::Thermodynamics::thermo_lib_api::ThermoRepository;

/// Creates an application-facing equilibrium request.
pub struct EquilibriumCalculator;

impl EquilibriumCalculator {
    /// Starts an empty builder. A calculation must declare at least one phase,
    /// either molecular initial amounts or an elemental inventory,
    /// pressure/reference pressure, and one mode.
    pub fn builder() -> EquilibriumCalculatorBuilder {
        EquilibriumCalculatorBuilder::default()
    }

    /// Starts a builder from already validated phase declarations.
    ///
    /// This is the intended bridge for editors such as the GUI: validation of
    /// editable fields stays in the editor, while lookup and all numerical
    /// validation remain owned by the calculator facade.
    pub fn from_phases<I>(phases: I) -> EquilibriumCalculatorBuilder
    where
        I: IntoIterator<Item = PhaseSpec>,
    {
        EquilibriumCalculatorBuilder {
            phases: phases.into_iter().collect(),
            ..EquilibriumCalculatorBuilder::default()
        }
    }
}

/// A requested terminal calculation mode.
#[derive(Debug, Clone)]
pub enum EquilibriumCalculationMode {
    /// One fixed-pressure, fixed-temperature equilibrium point.
    PtPoint { temperature_kelvin: f64 },
    /// A fixed-pressure temperature continuation with accepted-state reuse.
    PtRange { temperatures: TemperatureGrid },
    /// One fixed-pressure, fixed-total-enthalpy equilibrium point.
    PhPoint {
        target_enthalpy: TotalEnthalpyJoules,
        initial_temperature_kelvin: f64,
        temperature_bounds: TemperatureBounds,
    },
    /// A fixed-pressure continuation over total-enthalpy targets.
    PhRange {
        target_enthalpies: PhEnthalpyGrid,
        initial_temperature_kelvin: f64,
        temperature_bounds: TemperatureBounds,
    },
}

/// Defines how the real species/phase universe is assembled at the facade
/// boundary. Once resolved, downstream workflows receive only the ordered
/// [`ResolvedPhaseSystem`] and do not branch on this policy.
#[derive(Debug, Clone)]
pub enum EquilibriumSpeciesUniversePolicy {
    /// Use the phase declarations already supplied to the builder.
    Explicit,
    /// Select records from the closed elemental inventory, then apply the
    /// reviewed phase plan without inferring a phase model from chemistry.
    FromElements {
        candidate_policy: EquilibriumCandidatePolicy,
        phase_plan: EquilibriumCandidatePhasePlan,
    },
}

/// Named application policies for observation of an equilibrium run.
///
/// Presets configure existing timing and diagnostic value objects only. They
/// do not alter equations, tolerances, backend order, phase policy, or the
/// accepted physical result. Individual builder methods can override a preset
/// afterwards.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EquilibriumCalculatorPreset {
    /// No timing and no retained lifecycle events.
    Silent,
    /// Measure stage timing while retaining no lifecycle event trace.
    Timed,
    /// Retain bounded phase-control/TPD lifecycle evidence for one solve.
    LifecycleDiagnostics,
    /// Keep timing and every point's bounded summary for range
    /// characterization runs.
    RangeCharacterization,
}

/// Fluent assembly boundary for the production equilibrium calculator.
///
/// It keeps physical input and policy choices explicit while hiding repetitive
/// layout construction, thermochemistry preparation, and hand-off between the
/// resolved P,T/P,H request types.
#[derive(Clone)]
pub struct EquilibriumCalculatorBuilder {
    phases: Vec<PhaseSpec>,
    species_universe_policy: EquilibriumSpeciesUniversePolicy,
    initial_moles: Option<Vec<f64>>,
    sparse_initial_moles: Option<Vec<(PhaseComponentId, f64)>>,
    element_inventory: Option<ElementInventory>,
    element_numerical_seed: Option<MultiphaseInitialComposition>,
    library_priorities: Vec<String>,
    permitted_libraries: Vec<String>,
    component_library_instructions: Option<HashMap<String, String>>,
    nist_fallback_policy: NistFallbackPolicy,
    repository: Option<Arc<ThermoRepository>>,
    pressure_pa: Option<f64>,
    reference_pressure_pa: Option<f64>,
    mode: Option<EquilibriumCalculationMode>,
    solve_options: EquilibriumSolveOptions,
    phase_control_policy: Option<PhaseControlPolicy>,
    ph_solve_mode: PhSolveMode,
    ph_temperature_options: PhTemperatureSolveOptions,
    temperature_postprocessing: Option<TemperaturePostprocessingPolicy>,
}

impl Default for EquilibriumCalculatorBuilder {
    fn default() -> Self {
        Self {
            phases: Vec::new(),
            species_universe_policy: EquilibriumSpeciesUniversePolicy::Explicit,
            initial_moles: None,
            sparse_initial_moles: None,
            element_inventory: None,
            element_numerical_seed: None,
            library_priorities: Vec::new(),
            permitted_libraries: Vec::new(),
            component_library_instructions: None,
            nist_fallback_policy: NistFallbackPolicy::Disabled,
            repository: None,
            pressure_pa: None,
            reference_pressure_pa: None,
            mode: None,
            solve_options: EquilibriumSolveOptions::default(),
            phase_control_policy: None,
            ph_solve_mode: PhSolveMode::default(),
            ph_temperature_options: PhTemperatureSolveOptions::default(),
            temperature_postprocessing: None,
        }
    }
}

impl EquilibriumCalculatorBuilder {
    /// Validates an elemental physical input against the resolved species
    /// universe without starting a nonlinear solver.
    ///
    /// Applications can use this as a preflight step to report a
    /// non-representable `b` beside the inventory editor rather than waiting
    /// for the solve worker to reject the request.
    pub fn validate_element_inventory(&self) -> Result<(), EquilibriumCalculatorError> {
        let Some(inventory) = self.element_inventory.clone() else {
            return Ok(());
        };
        let mode = self
            .mode
            .clone()
            .ok_or(EquilibriumCalculatorError::MissingMode)?;
        let pressure_pa = self
            .pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingPressure)?;
        let reference_pressure_pa = self
            .reference_pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingReferencePressure)?;
        let temperature_kelvin = match &mode {
            EquilibriumCalculationMode::PtPoint { temperature_kelvin }
            | EquilibriumCalculationMode::PhPoint {
                initial_temperature_kelvin: temperature_kelvin,
                ..
            } => *temperature_kelvin,
            EquilibriumCalculationMode::PtRange { temperatures } => temperatures.values()[0],
            EquilibriumCalculationMode::PhRange {
                initial_temperature_kelvin: temperature_kelvin,
                ..
            } => *temperature_kelvin,
        };
        let conditions =
            EquilibriumConditions::new(temperature_kelvin, pressure_pa, reference_pressure_pa)?;
        let (resolved, _) = self.resolve_system_with_selection(Some(&mode))?;
        build_phase_equilibrium_problem(PhaseEquilibriumBuildRequest::from_element_inventory(
            &resolved,
            conditions,
            inventory,
            self.solve_options.trace_seed_policy(),
            SupportedPhaseModelPolicy::default(),
        )?)?;
        Ok(())
    }

    /// Applies a named observation preset. Numerical and physical policies are
    /// intentionally left untouched.
    pub fn preset(mut self, preset: EquilibriumCalculatorPreset) -> Self {
        match preset {
            EquilibriumCalculatorPreset::Silent => {
                self.solve_options = self
                    .solve_options
                    .with_timing_mode(EquilibriumTimingMode::Disabled)
                    .with_diagnostics(EquilibriumDiagnosticsOptions::disabled());
            }
            EquilibriumCalculatorPreset::Timed => {
                self.solve_options = self
                    .solve_options
                    .with_timing_mode(EquilibriumTimingMode::Enabled)
                    .with_diagnostics(EquilibriumDiagnosticsOptions::disabled());
            }
            EquilibriumCalculatorPreset::LifecycleDiagnostics => {
                self.solve_options = self
                    .solve_options
                    .with_timing_mode(EquilibriumTimingMode::Enabled)
                    .with_diagnostics(EquilibriumDiagnosticsOptions::enabled(
                        EquilibriumDiagnosticsMode::PhaseLifecycle,
                    ));
            }
            EquilibriumCalculatorPreset::RangeCharacterization => {
                self.solve_options = self
                    .solve_options
                    .with_timing_mode(EquilibriumTimingMode::Enabled)
                    .with_diagnostics(
                        EquilibriumDiagnosticsOptions::enabled(EquilibriumDiagnosticsMode::Summary)
                            .with_range_policy(EquilibriumRangeDiagnosticsPolicy::EveryPoint),
                    );
            }
        }
        self
    }

    /// Adds an anonymous ideal-gas phase, suitable for ordinary one-gas-phase
    /// equilibrium calculations.
    pub fn single_ideal_gas<I, S>(
        mut self,
        components: I,
    ) -> Result<Self, EquilibriumCalculatorError>
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.phases.push(PhaseSpec::ideal_gas(
            PhaseId::new(None),
            components.into_iter().map(Into::into).collect(),
        )?);
        Ok(self)
    }

    /// Adds one named ideal-gas phase to a multiphase declaration.
    pub fn ideal_gas_phase<I, S>(
        mut self,
        name: impl Into<String>,
        components: I,
    ) -> Result<Self, EquilibriumCalculatorError>
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.phases.push(PhaseSpec::ideal_gas(
            PhaseId::new(Some(name.into())),
            components.into_iter().map(Into::into).collect(),
        )?);
        Ok(self)
    }

    /// Adds a named multicomponent ideal condensed solution phase.
    pub fn ideal_solution_phase<I, S>(
        mut self,
        name: impl Into<String>,
        components: I,
        physical_state: PhysicalState,
    ) -> Result<Self, EquilibriumCalculatorError>
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.phases.push(PhaseSpec::ideal_solution(
            PhaseId::new(Some(name.into())),
            components.into_iter().map(Into::into).collect(),
            physical_state,
        )?);
        Ok(self)
    }

    /// Adds a one-component pure condensed phase without exposing the legacy
    /// container/phase-nature compatibility API.
    pub fn pure_condensed_phase(
        mut self,
        name: impl Into<String>,
        component: impl Into<String>,
        physical_state: PhysicalState,
    ) -> Result<Self, EquilibriumCalculatorError> {
        self.phases.push(PhaseSpec::pure_condensed(
            PhaseId::new(Some(name.into())),
            vec![component.into()],
            physical_state,
        )?);
        Ok(self)
    }

    /// Adds an already validated phase declaration for advanced activity-model
    /// integrations.
    pub fn phase(mut self, phase: PhaseSpec) -> Self {
        self.phases.push(phase);
        self
    }

    /// Chooses the species-universe assembly policy for this request.
    ///
    /// `FromElements` requires [`Self::element_inventory`] and uses the
    /// candidate selector plus the supplied physical phase plan. `Explicit`
    /// keeps the builder's declared phases as the complete universe.
    pub fn species_universe_policy(mut self, policy: EquilibriumSpeciesUniversePolicy) -> Self {
        self.species_universe_policy = policy;
        self
    }

    /// Supplies moles in the canonical declared component order.
    ///
    /// For a single phase this is exactly the order passed to
    /// [`Self::single_ideal_gas`]. Named multi-phase systems retain canonical
    /// phase ordering; use explicit [`PhaseSpec`] declarations when that order
    /// needs to be reviewed alongside the application model.
    pub fn initial_moles(mut self, moles: impl Into<Vec<f64>>) -> Self {
        self.initial_moles = Some(moles.into());
        self
    }

    /// Supplies a closed elemental inventory. The selected phase declarations
    /// remain the complete real species universe; the inventory is not turned
    /// into a synthetic species or an implicit catalog entry.
    pub fn element_inventory(mut self, inventory: ElementInventory) -> Self {
        self.element_inventory = Some(inventory);
        self
    }

    /// Supplies a numerical seed for an element-defined request.
    ///
    /// The seed is only a solver starting point. The physical conservation
    /// vector remains the separately supplied [`ElementInventory`], and the
    /// accepted build report therefore continues to identify the request as
    /// element-defined. This is useful for multiphase systems where an
    /// answer-independent feasible projection is too far from the desired
    /// phase basin.
    pub fn element_numerical_seed(mut self, seed: MultiphaseInitialComposition) -> Self {
        self.element_numerical_seed = Some(seed);
        self
    }

    /// Supplies phase-qualified initial amounts without relying on dense
    /// canonical layout order. Components omitted from the list are physical
    /// zeroes; duplicate and unknown identities are rejected during solve.
    /// This method is mutually exclusive with [`Self::initial_moles`].
    pub fn initial_phase_moles<I>(mut self, entries: I) -> Self
    where
        I: IntoIterator<Item = (PhaseComponentId, f64)>,
    {
        self.sparse_initial_moles = Some(entries.into_iter().collect());
        self
    }

    /// Selects primary local libraries in caller-supplied lookup order.
    ///
    /// If either this list or `permit_libraries` is non-empty, the union of
    /// those lists is the complete local-source allowlist. Permitted sources
    /// are searched only for properties not found in the primary list.
    pub fn prefer_libraries<I, S>(mut self, libraries: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.library_priorities = libraries.into_iter().map(Into::into).collect();
        self
    }

    /// Selects fallback local libraries, searched in caller order after all
    /// primary libraries. If either source list is non-empty, libraries outside
    /// their union are excluded.
    pub fn permit_libraries<I, S>(mut self, libraries: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.permitted_libraries = libraries.into_iter().map(Into::into).collect();
        self
    }

    /// Supplies component-specific library choices produced by a candidate
    /// selector or an editor. These instructions are lookup metadata only;
    /// they do not bypass phase-state validation or provenance reporting.
    pub fn component_library_instructions(
        mut self,
        instructions: impl IntoIterator<Item = (String, String)>,
    ) -> Self {
        self.component_library_instructions = Some(instructions.into_iter().collect());
        self
    }

    /// Uses only resolved local records and never initiates a NIST request.
    pub fn offline_only(mut self) -> Self {
        self.nist_fallback_policy = NistFallbackPolicy::Disabled;
        self
    }

    /// Enables exact-state NIST fallback after local lookup failure.
    pub fn with_exact_state_nist_fallback(mut self) -> Self {
        self.nist_fallback_policy = NistFallbackPolicy::ExactRequestedState;
        self
    }

    /// Uses an application-owned immutable repository for every phase lookup.
    pub fn with_repository(mut self, repository: Arc<ThermoRepository>) -> Self {
        self.repository = Some(repository);
        self
    }

    /// Sets the system pressure in Pa.
    pub fn pressure_pa(mut self, pressure_pa: f64) -> Self {
        self.pressure_pa = Some(pressure_pa);
        self
    }

    /// Sets the activity standard-state pressure in Pa.
    ///
    /// This is intentionally distinct from system pressure. The facade never
    /// silently sets `P0 = P`, which would erase ideal-gas pressure dependence.
    pub fn reference_pressure_pa(mut self, reference_pressure_pa: f64) -> Self {
        self.reference_pressure_pa = Some(reference_pressure_pa);
        self
    }

    /// Selects one fixed-temperature calculation.
    pub fn at_temperature(mut self, temperature_kelvin: f64) -> Self {
        self.mode = Some(EquilibriumCalculationMode::PtPoint { temperature_kelvin });
        self
    }

    /// Selects a fixed-pressure temperature continuation.
    pub fn over_temperature_range(
        mut self,
        temperatures: impl Into<Vec<f64>>,
    ) -> Result<Self, EquilibriumCalculatorError> {
        self.mode = Some(EquilibriumCalculationMode::PtRange {
            temperatures: TemperatureGrid::new(temperatures.into())?,
        });
        Ok(self)
    }

    /// Selects one fixed-pressure, fixed-total-enthalpy calculation.
    pub fn at_total_enthalpy(
        mut self,
        target_enthalpy: TotalEnthalpyJoules,
        initial_temperature_kelvin: f64,
        temperature_bounds: TemperatureBounds,
    ) -> Self {
        self.mode = Some(EquilibriumCalculationMode::PhPoint {
            target_enthalpy,
            initial_temperature_kelvin,
            temperature_bounds,
        });
        self
    }

    /// Selects a fixed-pressure continuation over total-enthalpy targets.
    pub fn over_enthalpy_range(
        mut self,
        target_enthalpies: impl Into<Vec<f64>>,
        initial_temperature_kelvin: f64,
        temperature_bounds: TemperatureBounds,
    ) -> Result<Self, EquilibriumCalculatorError> {
        self.mode = Some(EquilibriumCalculationMode::PhRange {
            target_enthalpies: PhEnthalpyGrid::new(target_enthalpies.into())?,
            initial_temperature_kelvin,
            temperature_bounds,
        });
        Ok(self)
    }

    /// Uses the default RST-first production cascade with retained legacy
    /// numerical fallbacks.
    pub fn production_cascade(mut self) -> Self {
        self.solve_options = self.solve_options.with_production_cascade();
        self
    }

    /// Selects an explicit solver policy for every inner nonlinear solve.
    pub fn solver_policy(
        mut self,
        policy: SolverPolicy,
    ) -> Result<Self, EquilibriumCalculatorError> {
        self.solve_options = self.solve_options.with_solver_policy(policy)?;
        Ok(self)
    }

    /// Selects the symbolic frontend used when an RST backend is prepared.
    /// ExprLegacy remains the default; AtomView is an explicit opt-in.
    pub fn rst_symbolic_frontend(
        mut self,
        frontend: crate::Thermodynamics::ChemEquilibrium::equilibrium_rst_backend::RstSymbolicFrontend,
    ) -> Self {
        self.solve_options = self.solve_options.with_rst_symbolic_frontend(frontend);
        self
    }

    /// Replaces the shared canonical solve options.
    pub fn solve_options(mut self, options: EquilibriumSolveOptions) -> Self {
        self.solve_options = options;
        self
    }

    /// Enables or disables measured workflow timing.
    pub fn timing(mut self, mode: EquilibriumTimingMode) -> Self {
        self.solve_options = self.solve_options.with_timing_mode(mode);
        self
    }

    /// Enables fine-grained evaluation counters on the returned facade
    /// outcome. The default leaves instrumentation disabled.
    pub fn instrumentation(mut self, mode: EquilibriumInstrumentationMode) -> Self {
        self.solve_options = self.solve_options.with_instrumentation_mode(mode);
        self
    }

    /// Attaches cooperative cancellation and progress reporting to the
    /// eventual worker transaction.
    pub fn execution_control(mut self, control: EquilibriumExecutionControl) -> Self {
        self.solve_options = self.solve_options.with_execution_control(control);
        self
    }

    /// Attaches a live diagnostic sink while retaining the immutable bounded
    /// report configured by the selected preset/options.
    pub fn diagnostic_sink<F>(mut self, sink: F) -> Self
    where
        F: Fn(crate::Thermodynamics::ChemEquilibrium::equilibrium_diagnostics::EquilibriumDiagnosticEvent)
            + Send
            + Sync
            + 'static,
{
        let diagnostics = self
            .solve_options
            .diagnostics_options()
            .clone()
            .with_sink(sink);
        self.solve_options = self.solve_options.with_diagnostics(diagnostics);
        self
    }

    /// Enables bounded typed lifecycle diagnostics without changing numerical
    /// settings or accepted-state publication.
    pub fn diagnostics(mut self, options: EquilibriumDiagnosticsOptions) -> Self {
        self.solve_options = self.solve_options.with_diagnostics(options);
        self
    }

    /// Enables bounded phase creation/deactivation for all relevant point or
    /// continuation solves.
    pub fn phase_control(mut self, policy: PhaseControlPolicy) -> Self {
        self.phase_control_policy = Some(policy);
        self
    }

    /// Selects the P,H route. `Auto`, `Monolithic`, and `NestedTemperature`
    /// preserve their existing canonical semantics.
    pub fn ph_solve_mode(mut self, mode: PhSolveMode) -> Self {
        self.ph_solve_mode = mode;
        self
    }

    /// Replaces outer P,H scalar/coupled-solver controls.
    pub fn ph_temperature_options(mut self, options: PhTemperatureSolveOptions) -> Self {
        self.ph_temperature_options = options;
        self
    }

    /// Requests presentation-only PCHIP postprocessing after a successful
    /// P,T temperature range. Resampling across an accepted phase transition
    /// remains rejected by the existing postprocessing contract.
    pub fn temperature_postprocessing(mut self, policy: TemperaturePostprocessingPolicy) -> Self {
        self.temperature_postprocessing = Some(policy);
        self
    }

    /// Prepares a reusable fixed-phase P,T session for sequential points.
    ///
    /// Resolution, elemental feasibility, thermochemistry topology, numerical
    /// formulation, and the parameterized RST graph are built once. Subsequent
    /// calls on [`PreparedEquilibriumPtSession`] update only the point
    /// temperature and numeric Gibbs parameters before solving from the last
    /// accepted seed. The ordinary one-shot [`Self::solve`] path is unchanged.
    ///
    /// This first session boundary deliberately excludes bounded phase control,
    /// P,H modes, and temperature-range postprocessing. Those routes have their
    /// own lifecycle and continuation contracts and must be benchmarked before
    /// sharing this ownership model.
    pub fn prepare_pt_session(
        self,
    ) -> Result<PreparedEquilibriumPtSession, EquilibriumCalculatorError> {
        let mode = self
            .mode
            .clone()
            .ok_or(EquilibriumCalculatorError::MissingMode)?;
        let EquilibriumCalculationMode::PtPoint { temperature_kelvin } = mode.clone() else {
            return Err(EquilibriumCalculatorError::PreparedSessionRequiresPtPoint);
        };
        if self.phase_control_policy.is_some() {
            return Err(EquilibriumCalculatorError::PreparedSessionRequiresFixedPhases);
        }
        if self.temperature_postprocessing.is_some() {
            return Err(EquilibriumCalculatorError::PreparedSessionRequiresPtPoint);
        }
        let pressure_pa = self
            .pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingPressure)?;
        let reference_pressure_pa = self
            .reference_pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingReferencePressure)?;
        if self.element_inventory.is_some()
            && (self.initial_moles.is_some() || self.sparse_initial_moles.is_some())
        {
            return Err(EquilibriumCalculatorError::ConflictingPhysicalInputs);
        }
        if self.element_numerical_seed.is_some() && self.element_inventory.is_none() {
            return Err(EquilibriumCalculatorError::MissingElementInventoryForNumericalSeed);
        }

        let conditions =
            EquilibriumConditions::new(temperature_kelvin, pressure_pa, reference_pressure_pa)?;
        let timing_mode = self.solve_options.timing_mode();
        let (resolved, candidate_selection) = self.resolve_system_with_selection(Some(&mode))?;
        let layout = MultiphaseEquilibriumLayout::new(resolved.phase_specs().to_vec())?;
        let build_request = if let Some(inventory) = self.element_inventory.clone() {
            let build_request = PhaseEquilibriumBuildRequest::from_element_inventory(
                &resolved,
                conditions,
                inventory,
                self.solve_options.trace_seed_policy(),
                SupportedPhaseModelPolicy::default(),
            )?;
            match self.element_numerical_seed.clone() {
                Some(seed) => build_request.with_numerical_seed(seed)?,
                None => build_request,
            }
        } else {
            let dense_initial_moles = self.initial_moles.clone();
            let sparse_initial_moles = self.sparse_initial_moles.clone();
            let initial = match (dense_initial_moles, sparse_initial_moles) {
                (Some(moles), None) => MultiphaseInitialComposition::from_dense(&layout, moles)?,
                (None, Some(entries)) => {
                    MultiphaseInitialComposition::from_sparse(&layout, entries)?
                }
                (None, None) => return Err(EquilibriumCalculatorError::MissingInitialMoles),
                (Some(_), Some(_)) => {
                    return Err(EquilibriumCalculatorError::ConflictingInitialComposition);
                }
            };
            PhaseEquilibriumBuildRequest::new(
                &resolved,
                conditions,
                initial,
                self.solve_options.trace_seed_policy(),
                SupportedPhaseModelPolicy::default(),
            )?
        };
        let build_request = match candidate_selection {
            Some(selection) => build_request.with_candidate_selection(selection),
            None => build_request,
        };
        let bundle = build_phase_equilibrium_problem_with_timing(build_request, timing_mode)?;
        let seed = bundle.problem().initial_log_moles().clone();
        let template = bundle.into_temperature_template(
            self.solve_options.prepares_rst_backend(),
            timing_mode,
            self.solve_options.rst_symbolic_frontend(),
        )?;

        Ok(PreparedEquilibriumPtSession {
            resolved,
            template,
            solve_options: self.solve_options,
            pressure_pa,
            reference_pressure_pa,
            seed,
        })
    }

    /// Prepares a reusable fixed-phase monolithic P,H session for sequential
    /// enthalpy targets.
    ///
    /// Resolution, thermochemistry capabilities, the fixed-active numerical
    /// formulation, and the parameterized RST P,H graph are built once.
    /// [`PreparedEquilibriumPhSession::solve_at_total_enthalpy`] then updates
    /// only the target and the last accepted continuation seed. Bounded phase
    /// control, automatic nested fallback, and range postprocessing remain
    /// outside this first public ownership boundary.
    pub fn prepare_ph_session(
        self,
    ) -> Result<PreparedEquilibriumPhSession, EquilibriumCalculatorError> {
        let mode = self
            .mode
            .clone()
            .ok_or(EquilibriumCalculatorError::MissingMode)?;
        let EquilibriumCalculationMode::PhPoint {
            target_enthalpy,
            initial_temperature_kelvin,
            temperature_bounds,
        } = mode.clone()
        else {
            return Err(EquilibriumCalculatorError::PreparedPhSessionRequiresPhPoint);
        };
        if self.ph_solve_mode != PhSolveMode::Monolithic {
            return Err(EquilibriumCalculatorError::PreparedPhSessionRequiresMonolithic);
        }
        if self.phase_control_policy.is_some() {
            return Err(EquilibriumCalculatorError::PreparedSessionRequiresFixedPhases);
        }
        if self.temperature_postprocessing.is_some() {
            return Err(EquilibriumCalculatorError::PreparedPhSessionRequiresPhPoint);
        }
        let pressure_pa = self
            .pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingPressure)?;
        let reference_pressure_pa = self
            .reference_pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingReferencePressure)?;
        if self.element_inventory.is_some()
            && (self.initial_moles.is_some() || self.sparse_initial_moles.is_some())
        {
            return Err(EquilibriumCalculatorError::ConflictingPhysicalInputs);
        }
        if self.element_numerical_seed.is_some() && self.element_inventory.is_none() {
            return Err(EquilibriumCalculatorError::MissingElementInventoryForNumericalSeed);
        }

        let (resolved, candidate_selection) = self.resolve_system_with_selection(Some(&mode))?;
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(&resolved)
            .map_err(EquilibriumCalculatorError::Preparation)?;
        let constraint = EquilibriumConstraint::ph_joules(
            pressure_pa,
            reference_pressure_pa,
            target_enthalpy,
            initial_temperature_kelvin,
        )?;
        let mut request = if let Some(inventory) = self.element_inventory.clone() {
            ResolvedPhaseEnthalpyRequest::from_element_inventory(
                &resolved,
                inventory,
                constraint,
                temperature_bounds,
                thermochemistry,
            )?
        } else {
            let layout = MultiphaseEquilibriumLayout::new(resolved.phase_specs().to_vec())?;
            let initial = match (
                self.initial_moles.clone(),
                self.sparse_initial_moles.clone(),
            ) {
                (Some(moles), None) => MultiphaseInitialComposition::from_dense(&layout, moles)?,
                (None, Some(entries)) => {
                    MultiphaseInitialComposition::from_sparse(&layout, entries)?
                }
                (None, None) => return Err(EquilibriumCalculatorError::MissingInitialMoles),
                (Some(_), Some(_)) => {
                    return Err(EquilibriumCalculatorError::ConflictingInitialComposition);
                }
            };
            ResolvedPhaseEnthalpyRequest::from_resolved_thermochemistry(
                &resolved,
                initial,
                constraint,
                temperature_bounds,
                thermochemistry,
            )?
        };
        if let Some(seed) = self.element_numerical_seed {
            request = request.with_initial_composition(seed)?;
        }
        request = request
            .with_solve_options(self.solve_options)
            .with_ph_solve_mode(PhSolveMode::Monolithic)
            .with_temperature_options(self.ph_temperature_options)?;
        if let Some(selection) = candidate_selection {
            request = request.with_candidate_selection(selection);
        }
        let initial_composition = request.initial_composition().clone();
        let prepared = PreparedPhContinuationState::new(&request)
            .map_err(EquilibriumCalculatorError::Preparation)?;

        Ok(PreparedEquilibriumPhSession {
            resolved,
            request,
            prepared,
            initial_composition,
            next_temperature: initial_temperature_kelvin,
        })
    }

    /// Resolves phase data once and executes the selected canonical workflow.
    pub fn solve(self) -> Result<EquilibriumCalculatorOutcome, EquilibriumCalculatorError> {
        let instrumentation_mode = self.solve_options.instrumentation_mode();
        let timing_mode = self.solve_options.timing_mode();
        let started =
            matches!(timing_mode, EquilibriumTimingMode::Enabled).then(std::time::Instant::now);
        let (captured, instrumentation) = capture_if_enabled(instrumentation_mode, || {
            let mut timing = EquilibriumTimingCollector::new(timing_mode);
            let outcome = self.solve_inner(&mut timing);
            if let Some(started) = started {
                timing.set_total(started.elapsed());
            }
            (outcome, timing.finish())
        });
        let (outcome, facade_timing) = captured;
        outcome.map(|outcome| {
            outcome
                .with_instrumentation(instrumentation)
                .with_facade_timing(facade_timing)
        })
    }

    fn solve_inner(
        self,
        timing: &mut EquilibriumTimingCollector,
    ) -> Result<EquilibriumCalculatorOutcome, EquilibriumCalculatorError> {
        let mode = self
            .mode
            .clone()
            .ok_or(EquilibriumCalculatorError::MissingMode)?;
        if self.temperature_postprocessing.is_some()
            && !matches!(mode, EquilibriumCalculationMode::PtRange { .. })
        {
            return Err(EquilibriumCalculatorError::PostprocessingRequiresPtRange);
        }
        let pressure_pa = self
            .pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingPressure)?;
        let reference_pressure_pa = self
            .reference_pressure_pa
            .ok_or(EquilibriumCalculatorError::MissingReferencePressure)?;
        if self.element_inventory.is_some()
            && (self.initial_moles.is_some() || self.sparse_initial_moles.is_some())
        {
            return Err(EquilibriumCalculatorError::ConflictingPhysicalInputs);
        }
        if self.element_numerical_seed.is_some() && self.element_inventory.is_none() {
            return Err(EquilibriumCalculatorError::MissingElementInventoryForNumericalSeed);
        }
        if let Some(inventory) = self.element_inventory.clone() {
            let (resolved, candidate_selection) = timing
                .measure(EquilibriumTimingStage::FacadeResolution, || {
                    self.resolve_system_with_selection(Some(&mode))
                })?;
            match mode {
                EquilibriumCalculationMode::PtPoint { temperature_kelvin } => {
                    let conditions = EquilibriumConditions::new(
                        temperature_kelvin,
                        pressure_pa,
                        reference_pressure_pa,
                    )?;
                    let (request, bundle) =
                        timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                            let build_request =
                                PhaseEquilibriumBuildRequest::from_element_inventory(
                                    &resolved,
                                    conditions,
                                    inventory.clone(),
                                    self.solve_options.trace_seed_policy(),
                                    SupportedPhaseModelPolicy::default(),
                                )?;
                            let build_request = match self.element_numerical_seed.clone() {
                                Some(seed) => build_request.with_numerical_seed(seed)?,
                                None => build_request,
                            };
                            let build_request = match candidate_selection.clone() {
                                Some(selection) => {
                                    build_request.with_candidate_selection(selection)
                                }
                                None => build_request,
                            };
                            let bundle = build_phase_equilibrium_problem_with_timing(
                                build_request,
                                self.solve_options.timing_mode(),
                            )?;
                            let layout =
                                MultiphaseEquilibriumLayout::new(resolved.phase_specs().to_vec())?;
                            let numerical_seed = MultiphaseInitialComposition::from_dense(
                                &layout,
                                bundle.problem().initial_moles().to_vec(),
                            )?;
                            let request = ResolvedPhaseEquilibriumRequest::new(
                                &resolved,
                                conditions,
                                numerical_seed,
                            )
                            .with_element_inventory(inventory)
                            .with_candidate_selection(candidate_selection.clone())
                            .with_solve_options(self.solve_options);
                            let request = match self.phase_control_policy {
                                Some(policy) => request.with_phase_control_policy(policy),
                                None => request,
                            };
                            Ok::<_, EquilibriumCalculatorError>((request, bundle))
                        })?;
                    let solution = solve_resolved_pt_transaction_with_bundle(request, bundle)?;
                    let outcome = timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                        EquilibriumCalculatorOutcome::PtPoint(EquilibriumCalculatorPoint {
                            resolved,
                            solution,
                            instrumentation: EquilibriumInstrumentationReport::default(),
                            facade_timing: EquilibriumTimingReport::default(),
                        })
                    });
                    return Ok(outcome);
                }
                EquilibriumCalculationMode::PhPoint {
                    target_enthalpy,
                    initial_temperature_kelvin,
                    temperature_bounds,
                } => {
                    let thermochemistry = timing
                        .measure(EquilibriumTimingStage::ThermochemistryPreparation, || {
                            ResolvedThermochemistry::from_resolved_system(&resolved)
                        })?;
                    let request =
                        timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                            let request = ResolvedPhaseEnthalpyRequest::from_element_inventory(
                                &resolved,
                                inventory,
                                EquilibriumConstraint::ph_joules(
                                    pressure_pa,
                                    reference_pressure_pa,
                                    target_enthalpy,
                                    initial_temperature_kelvin,
                                )?,
                                temperature_bounds,
                                thermochemistry,
                            )?;
                            let request = match self.element_numerical_seed.clone() {
                                Some(seed) => request.with_initial_composition(seed)?,
                                None => request,
                            }
                            .with_solve_options(self.solve_options)
                            .with_ph_solve_mode(self.ph_solve_mode)
                            .with_temperature_options(self.ph_temperature_options)?;
                            let request = match candidate_selection.clone() {
                                Some(selection) => request.with_candidate_selection(selection),
                                None => request,
                            };
                            let request = match self.phase_control_policy {
                                Some(policy) => request.with_phase_control_policy(policy),
                                None => request,
                            };
                            Ok::<_, EquilibriumCalculatorError>(request)
                        })?;
                    let solution = solve_resolved_ph_transaction(request)?;
                    let outcome = timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                        EquilibriumCalculatorOutcome::PhPoint(EquilibriumCalculatorPhPoint {
                            resolved,
                            solution,
                            instrumentation: EquilibriumInstrumentationReport::default(),
                            facade_timing: EquilibriumTimingReport::default(),
                        })
                    });
                    return Ok(outcome);
                }
                EquilibriumCalculationMode::PhRange {
                    target_enthalpies,
                    initial_temperature_kelvin,
                    temperature_bounds,
                } => {
                    let thermochemistry = timing
                        .measure(EquilibriumTimingStage::ThermochemistryPreparation, || {
                            ResolvedThermochemistry::from_resolved_system(&resolved)
                        })?;
                    let request =
                        timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                            let request = PhRangeRequest::from_element_inventory(
                                &resolved,
                                inventory,
                                pressure_pa,
                                reference_pressure_pa,
                                target_enthalpies,
                                temperature_bounds,
                                initial_temperature_kelvin,
                                thermochemistry,
                            )?;
                            let request = match self.element_numerical_seed.clone() {
                                Some(seed) => request.with_initial_composition(seed)?,
                                None => request,
                            }
                            .with_solve_options(self.solve_options)
                            .with_ph_solve_mode(self.ph_solve_mode)
                            .with_temperature_options(self.ph_temperature_options)?;
                            let request = match candidate_selection.clone() {
                                Some(selection) => request.with_candidate_selection(selection),
                                None => request,
                            };
                            let request = match self.phase_control_policy {
                                Some(policy) => request.with_phase_control_policy(policy),
                                None => request,
                            };
                            Ok::<_, EquilibriumCalculatorError>(request)
                        })?;
                    let solution = request.solve()?;
                    let outcome = timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                        EquilibriumCalculatorOutcome::PhRange(EquilibriumCalculatorPhRange {
                            resolved,
                            solution,
                            instrumentation: EquilibriumInstrumentationReport::default(),
                            facade_timing: EquilibriumTimingReport::default(),
                        })
                    });
                    return Ok(outcome);
                }
                EquilibriumCalculationMode::PtRange { temperatures } => {
                    let request =
                        timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                            let request = TemperatureRangeRequest::from_element_inventory(
                                &resolved,
                                inventory,
                                pressure_pa,
                                reference_pressure_pa,
                                temperatures,
                            )?;
                            let request = match self.element_numerical_seed.clone() {
                                Some(seed) => request.with_initial_composition(seed)?,
                                None => request,
                            }
                            .with_solve_options(self.solve_options);
                            let request = match candidate_selection.clone() {
                                Some(selection) => request.with_candidate_selection(selection),
                                None => request,
                            };
                            let request = match self.phase_control_policy {
                                Some(policy) => request.with_phase_control_policy(policy),
                                None => request,
                            };
                            Ok::<_, EquilibriumCalculatorError>(request)
                        })?;
                    let solution = request.solve()?;
                    let postprocessing = self
                        .temperature_postprocessing
                        .as_ref()
                        .map(|policy| postprocess_temperature_range_solution(&solution, policy))
                        .transpose()?;
                    let outcome = timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                        EquilibriumCalculatorOutcome::PtRange(
                            EquilibriumCalculatorTemperatureRange {
                                resolved,
                                solution,
                                postprocessing,
                                instrumentation: EquilibriumInstrumentationReport::default(),
                                facade_timing: EquilibriumTimingReport::default(),
                            },
                        )
                    });
                    return Ok(outcome);
                }
            }
        }
        let (resolved, initial) = timing
            .measure(EquilibriumTimingStage::FacadeResolution, || {
                self.resolve_and_prepare_initial()
            })?;

        match mode {
            EquilibriumCalculationMode::PtPoint { temperature_kelvin } => {
                let conditions = EquilibriumConditions::new(
                    temperature_kelvin,
                    pressure_pa,
                    reference_pressure_pa,
                )?;
                let request = timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                    Ok::<_, EquilibriumCalculatorError>(
                        self.pt_request(&resolved, conditions, initial),
                    )
                })?;
                let solution = solve_resolved_pt(request)?;
                Ok(timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                    EquilibriumCalculatorOutcome::PtPoint(EquilibriumCalculatorPoint {
                        resolved,
                        solution,
                        instrumentation: EquilibriumInstrumentationReport::default(),
                        facade_timing: EquilibriumTimingReport::default(),
                    })
                }))
            }
            EquilibriumCalculationMode::PtRange { temperatures } => {
                let request = timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                    let request = TemperatureRangeRequest::new(
                        &resolved,
                        initial,
                        pressure_pa,
                        reference_pressure_pa,
                        temperatures,
                    )
                    .map_err(EquilibriumCalculatorError::from)?
                    .with_solve_options(self.solve_options);
                    let request = match self.phase_control_policy {
                        Some(policy) => request.with_phase_control_policy(policy),
                        None => request,
                    };
                    Ok::<_, EquilibriumCalculatorError>(request)
                })?;
                let solution = request.solve()?;
                let postprocessing = self
                    .temperature_postprocessing
                    .as_ref()
                    .map(|policy| postprocess_temperature_range_solution(&solution, policy))
                    .transpose()?;
                Ok(timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                    EquilibriumCalculatorOutcome::PtRange(EquilibriumCalculatorTemperatureRange {
                        resolved,
                        solution,
                        postprocessing,
                        instrumentation: EquilibriumInstrumentationReport::default(),
                        facade_timing: EquilibriumTimingReport::default(),
                    })
                }))
            }
            EquilibriumCalculationMode::PhPoint {
                target_enthalpy,
                initial_temperature_kelvin,
                temperature_bounds,
            } => {
                let thermochemistry = timing
                    .measure(EquilibriumTimingStage::ThermochemistryPreparation, || {
                        ResolvedThermochemistry::from_resolved_system(&resolved)
                    })?;
                let request = timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                    let request = ResolvedPhaseEnthalpyRequest::from_resolved_thermochemistry(
                        &resolved,
                        initial,
                        EquilibriumConstraint::ph_joules(
                            pressure_pa,
                            reference_pressure_pa,
                            target_enthalpy,
                            initial_temperature_kelvin,
                        )?,
                        temperature_bounds,
                        thermochemistry,
                    )?
                    .with_solve_options(self.solve_options)
                    .with_ph_solve_mode(self.ph_solve_mode)
                    .with_temperature_options(self.ph_temperature_options)?;
                    let request = match self.phase_control_policy {
                        Some(policy) => request.with_phase_control_policy(policy),
                        None => request,
                    };
                    Ok::<_, EquilibriumCalculatorError>(request)
                })?;
                let solution = solve_resolved_ph_transaction(request)?;
                Ok(timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                    EquilibriumCalculatorOutcome::PhPoint(EquilibriumCalculatorPhPoint {
                        resolved,
                        solution,
                        instrumentation: EquilibriumInstrumentationReport::default(),
                        facade_timing: EquilibriumTimingReport::default(),
                    })
                }))
            }
            EquilibriumCalculationMode::PhRange {
                target_enthalpies,
                initial_temperature_kelvin,
                temperature_bounds,
            } => {
                let thermochemistry = timing
                    .measure(EquilibriumTimingStage::ThermochemistryPreparation, || {
                        ResolvedThermochemistry::from_resolved_system(&resolved)
                    })?;
                let request = timing.measure(EquilibriumTimingStage::RequestPreparation, || {
                    let request = PhRangeRequest::from_resolved_thermochemistry(
                        &resolved,
                        initial,
                        pressure_pa,
                        reference_pressure_pa,
                        target_enthalpies,
                        temperature_bounds,
                        initial_temperature_kelvin,
                        thermochemistry,
                    )?
                    .with_solve_options(self.solve_options)
                    .with_ph_solve_mode(self.ph_solve_mode)
                    .with_temperature_options(self.ph_temperature_options)?;
                    let request = match self.phase_control_policy {
                        Some(policy) => request.with_phase_control_policy(policy),
                        None => request,
                    };
                    Ok::<_, EquilibriumCalculatorError>(request)
                })?;
                let solution = request.solve()?;
                Ok(timing.measure(EquilibriumTimingStage::ResultAssembly, || {
                    EquilibriumCalculatorOutcome::PhRange(EquilibriumCalculatorPhRange {
                        resolved,
                        solution,
                        instrumentation: EquilibriumInstrumentationReport::default(),
                        facade_timing: EquilibriumTimingReport::default(),
                    })
                }))
            }
        }
    }

    fn resolve_and_prepare_initial(
        &self,
    ) -> Result<(ResolvedPhaseSystem, MultiphaseInitialComposition), EquilibriumCalculatorError>
    {
        let resolved = self.resolve_system()?;
        let layout = MultiphaseEquilibriumLayout::new(resolved.phase_specs().to_vec())?;
        if self.initial_moles.is_none() && self.sparse_initial_moles.is_none() {
            return Err(EquilibriumCalculatorError::MissingInitialMoles);
        }
        let dense_initial_moles = self.initial_moles.clone();
        let sparse_initial_moles = self.sparse_initial_moles.clone();
        let initial = match (dense_initial_moles, sparse_initial_moles) {
            (Some(moles), None) => MultiphaseInitialComposition::from_dense(&layout, moles)?,
            (None, Some(entries)) => MultiphaseInitialComposition::from_sparse(&layout, entries)?,
            _ => unreachable!("initial composition conflict is checked above"),
        };
        Ok((resolved, initial))
    }

    fn resolve_system(&self) -> Result<ResolvedPhaseSystem, EquilibriumCalculatorError> {
        self.resolve_system_with_selection(None)
            .map(|(resolved, _)| resolved)
    }

    fn resolve_system_with_selection(
        &self,
        mode: Option<&EquilibriumCalculationMode>,
    ) -> Result<
        (
            ResolvedPhaseSystem,
            Option<EquilibriumCandidateSelectionReport>,
        ),
        EquilibriumCalculatorError,
    > {
        if let EquilibriumSpeciesUniversePolicy::FromElements {
            candidate_policy,
            phase_plan,
        } = &self.species_universe_policy
        {
            if !self.library_priorities.is_empty()
                || !self.permitted_libraries.is_empty()
                || self.component_library_instructions.is_some()
                || self.nist_fallback_policy.enabled()
            {
                return Err(
                    EquilibriumCalculatorError::LookupPolicyNotApplicableToElementDiscovery,
                );
            }
            if !self.phases.is_empty() {
                return Err(EquilibriumCalculatorError::ConflictingSpeciesUniverseDeclarations);
            }
            let inventory = self
                .element_inventory
                .as_ref()
                .ok_or(EquilibriumCalculatorError::MissingElementInventoryForUniverseSelection)?;
            let repository = match self.repository.clone() {
                Some(repository) => repository,
                None => ThermoData::try_default_repository()
                    .map_err(SubstanceSystemFactoryError::Repository)?,
            };
            let candidate_policy = Self::candidate_policy_for_mode(
                candidate_policy,
                mode.ok_or(EquilibriumCalculatorError::MissingMode)?,
            )?;
            let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
                .select_inventory(inventory, candidate_policy)?;
            let spec = phase_plan.build_spec(&selection)?;
            let resolved = spec.resolve_with_repository(repository)?;
            return Ok((resolved, Some(selection)));
        }
        if self.phases.is_empty() {
            return Err(EquilibriumCalculatorError::MissingPhases);
        }
        if self.initial_moles.is_some() && self.sparse_initial_moles.is_some() {
            return Err(EquilibriumCalculatorError::ConflictingInitialComposition);
        }
        let mut spec = SubstanceSystemSpec::from_phases(self.phases.clone())?;
        // An empty builder lookup section means "use the repository default";
        // it must not replace the default catalog policy with empty lists.
        if !self.library_priorities.is_empty()
            || !self.permitted_libraries.is_empty()
            || self.component_library_instructions.is_some()
        {
            spec = spec.with_lookup_policy(
                self.library_priorities.clone(),
                self.permitted_libraries.clone(),
                self.component_library_instructions.clone(),
                false,
            );
        }
        let spec = spec.with_nist_fallback_policy(self.nist_fallback_policy);
        let resolved = match self.repository.clone() {
            Some(repository) => spec.resolve_with_repository(repository)?,
            None => spec.resolve()?,
        };
        Ok((resolved, None))
    }

    fn candidate_policy_for_mode(
        policy: &EquilibriumCandidatePolicy,
        mode: &EquilibriumCalculationMode,
    ) -> Result<EquilibriumCandidatePolicy, CandidateSelectionError> {
        let (required_lower, required_upper) = match mode {
            EquilibriumCalculationMode::PtPoint { temperature_kelvin } => {
                (*temperature_kelvin, *temperature_kelvin)
            }
            EquilibriumCalculationMode::PtRange { temperatures } => (
                temperatures
                    .values()
                    .iter()
                    .copied()
                    .fold(f64::INFINITY, f64::min),
                temperatures
                    .values()
                    .iter()
                    .copied()
                    .fold(f64::NEG_INFINITY, f64::max),
            ),
            EquilibriumCalculationMode::PhPoint {
                temperature_bounds, ..
            }
            | EquilibriumCalculationMode::PhRange {
                temperature_bounds, ..
            } => (temperature_bounds.lower(), temperature_bounds.upper()),
        };
        let required = CandidateTemperatureRange::new(required_lower, required_upper)?;
        match policy.temperature_range() {
            Some(configured)
                if configured.lower() <= required.lower()
                    && configured.upper() >= required.upper() =>
            {
                Ok(policy.clone())
            }
            Some(configured) => Err(CandidateSelectionError::InvalidPolicy(format!(
                "candidate temperature range [{:.6}, {:.6}] does not cover calculation range [{:.6}, {:.6}]",
                configured.lower(),
                configured.upper(),
                required.lower(),
                required.upper(),
            ))),
            None => policy
                .clone()
                .with_temperature_range(required.lower(), required.upper()),
        }
    }

    fn pt_request<'a>(
        &self,
        resolved: &'a ResolvedPhaseSystem,
        conditions: EquilibriumConditions,
        initial: MultiphaseInitialComposition,
    ) -> ResolvedPhaseEquilibriumRequest<'a> {
        let request = ResolvedPhaseEquilibriumRequest::new(resolved, conditions, initial)
            .with_solve_options(self.solve_options.clone());
        match self.phase_control_policy.clone() {
            Some(policy) => request.with_phase_control_policy(policy),
            None => request,
        }
    }
}

/// Reusable fixed-phase P,T facade session for sequential points.
///
/// The session owns the resolved system and prepared formulation. It is mutable
/// only at the continuation boundary: each accepted point replaces the next
/// numerical seed while the RST symbolic graph remains parameterized and alive.
pub struct PreparedEquilibriumPtSession {
    resolved: ResolvedPhaseSystem,
    template: PreparedPhaseEquilibriumTemplate,
    solve_options: EquilibriumSolveOptions,
    pressure_pa: f64,
    reference_pressure_pa: f64,
    seed: LogMolesInitialGuess,
}

/// Reusable fixed-phase monolithic P,H facade session for sequential targets.
///
/// The session owns the prepared P,H formulation and its optional parameterized
/// RST graph. Every accepted result advances the local composition and
/// temperature seed; a failed result leaves that continuation seed unchanged.
pub struct PreparedEquilibriumPhSession {
    resolved: ResolvedPhaseSystem,
    request: ResolvedPhaseEnthalpyRequest<'static>,
    prepared: PreparedPhContinuationState,
    initial_composition: MultiphaseInitialComposition,
    next_temperature: f64,
}

impl PreparedEquilibriumPhSession {
    /// Timing captured while building the fixed P,H formulation and graph.
    pub fn preparation_timing(&self) -> EquilibriumTimingReport {
        self.prepared.preparation_timing()
    }

    /// Whether the prepared state contains a parameterized RST P,H graph.
    pub fn rst_graph_prepared(&self) -> bool {
        self.prepared.rst_graph_prepared()
    }

    /// Solves the next target from the previous accepted composition and
    /// temperature. Preparation is reused; only target-local numeric state is
    /// retargeted before the nonlinear runner starts.
    pub fn solve_at_total_enthalpy(
        &mut self,
        target_enthalpy: TotalEnthalpyJoules,
    ) -> Result<EquilibriumCalculatorPhPoint, EquilibriumCalculatorError> {
        let timing_mode = self.request.solve_options().timing_mode();
        let instrumentation_mode = self.request.solve_options().instrumentation_mode();
        let started = std::time::Instant::now();
        let (captured, instrumentation) = capture_if_enabled(instrumentation_mode, || {
            let mut timing = EquilibriumTimingCollector::new(timing_mode);
            let solution = timing
                .measure(EquilibriumTimingStage::RequestPreparation, || {
                    self.request.retarget_for_prepared_session(
                        target_enthalpy,
                        self.next_temperature,
                        self.initial_composition.clone(),
                    )
                })
                .map_err(EquilibriumCalculatorError::from)
                .and_then(|_| {
                    self.prepared
                        .solve(&self.request, true)
                        .map_err(EquilibriumCalculatorError::from)
                });
            timing.set_total(started.elapsed());
            (solution, timing.finish())
        });
        let (solution, facade_timing) = captured;
        let solution = solution?;
        let layout = MultiphaseEquilibriumLayout::new(self.resolved.phase_specs().to_vec())?;
        let next_composition = MultiphaseInitialComposition::from_dense(
            &layout,
            solution.equilibrium().component_moles().to_vec(),
        )?;
        self.initial_composition = next_composition;
        self.next_temperature = solution.temperature();
        Ok(EquilibriumCalculatorPhPoint {
            resolved: self.resolved.clone(),
            solution,
            instrumentation,
            facade_timing,
        })
    }
}

impl PreparedEquilibriumPtSession {
    /// Timing accumulated while resolving, building, and preparing this session.
    pub fn preparation_timing(&self) -> EquilibriumTimingReport {
        self.template.build_timing()
    }

    /// Whether a parameterized RST graph was prepared for this session.
    pub fn rst_graph_prepared(&self) -> bool {
        self.template.symbolic_problem_reused()
    }

    /// Solves the next fixed-phase P,T point from the previous accepted seed.
    ///
    /// The returned value is the ordinary [`EquilibriumCalculatorPoint`] facade
    /// result, including the same immutable solution and instrumentation
    /// reports as a one-shot calculation.
    pub fn solve_at_temperature(
        &mut self,
        temperature_kelvin: f64,
    ) -> Result<EquilibriumCalculatorPoint, EquilibriumCalculatorError> {
        let conditions = EquilibriumConditions::new(
            temperature_kelvin,
            self.pressure_pa,
            self.reference_pressure_pa,
        )?;
        let timing_mode = self.solve_options.timing_mode();
        let instrumentation_mode = self.solve_options.instrumentation_mode();
        let settings = self.solve_options.clone().into_settings();
        let seed = self.seed.clone();
        let started = std::time::Instant::now();
        let (captured, instrumentation) = capture_if_enabled(instrumentation_mode, || {
            let mut timing = EquilibriumTimingCollector::new(timing_mode);
            let solution = self
                .template
                .solve_at(conditions, seed, settings, timing_mode);
            timing.set_total(started.elapsed());
            (solution, timing.finish())
        });
        let (solution, facade_timing) = captured;
        let solution = solution?;
        self.seed = LogMolesInitialGuess::new(solution.accepted_solution().log_moles().to_vec())?;
        Ok(EquilibriumCalculatorPoint {
            resolved: self.resolved.clone(),
            solution,
            instrumentation,
            facade_timing,
        })
    }
}

/// One accepted P,T point paired with the immutable resolved lookup report.
#[derive(Debug, Clone)]
pub struct EquilibriumCalculatorPoint {
    resolved: ResolvedPhaseSystem,
    solution: MultiphaseEquilibriumSolution,
    instrumentation: EquilibriumInstrumentationReport,
    facade_timing: EquilibriumTimingReport,
}

impl EquilibriumCalculatorPoint {
    pub fn resolved(&self) -> &ResolvedPhaseSystem {
        &self.resolved
    }

    pub fn solution(&self) -> &MultiphaseEquilibriumSolution {
        &self.solution
    }

    /// Fine-grained evaluation counts captured for this facade operation.
    pub fn instrumentation_report(&self) -> &EquilibriumInstrumentationReport {
        &self.instrumentation
    }

    /// Optional stage timing for facade resolution and request preparation.
    pub fn facade_timing(&self) -> &EquilibriumTimingReport {
        &self.facade_timing
    }

    /// Moves the resolved system and accepted solution to an integration
    /// adapter without cloning either payload.
    pub fn into_parts(self) -> (ResolvedPhaseSystem, MultiphaseEquilibriumSolution) {
        (self.resolved, self.solution)
    }
}

/// One accepted P,H point paired with the immutable resolved lookup report.
#[derive(Debug, Clone)]
pub struct EquilibriumCalculatorPhPoint {
    resolved: ResolvedPhaseSystem,
    solution: FixedPressureEnthalpySolution,
    instrumentation: EquilibriumInstrumentationReport,
    facade_timing: EquilibriumTimingReport,
}

impl EquilibriumCalculatorPhPoint {
    pub fn resolved(&self) -> &ResolvedPhaseSystem {
        &self.resolved
    }

    pub fn solution(&self) -> &FixedPressureEnthalpySolution {
        &self.solution
    }

    /// Fine-grained evaluation counts captured for this facade operation.
    pub fn instrumentation_report(&self) -> &EquilibriumInstrumentationReport {
        &self.instrumentation
    }

    /// Optional stage timing for facade resolution and request preparation.
    pub fn facade_timing(&self) -> &EquilibriumTimingReport {
        &self.facade_timing
    }

    /// Moves the resolved system and accepted P,H solution to an adapter.
    pub fn into_parts(self) -> (ResolvedPhaseSystem, FixedPressureEnthalpySolution) {
        (self.resolved, self.solution)
    }
}

/// One accepted P,T range plus optional display-only postprocessing.
#[derive(Debug, Clone)]
pub struct EquilibriumCalculatorTemperatureRange {
    resolved: ResolvedPhaseSystem,
    solution: TemperatureRangeSolution,
    postprocessing: Option<TemperaturePostprocessingResult>,
    instrumentation: EquilibriumInstrumentationReport,
    facade_timing: EquilibriumTimingReport,
}

impl EquilibriumCalculatorTemperatureRange {
    pub fn resolved(&self) -> &ResolvedPhaseSystem {
        &self.resolved
    }

    pub fn solution(&self) -> &TemperatureRangeSolution {
        &self.solution
    }

    pub fn postprocessing(&self) -> Option<&TemperaturePostprocessingResult> {
        self.postprocessing.as_ref()
    }

    /// Fine-grained evaluation counts captured for this facade operation.
    pub fn instrumentation_report(&self) -> &EquilibriumInstrumentationReport {
        &self.instrumentation
    }

    /// Optional stage timing for facade resolution and request preparation.
    pub fn facade_timing(&self) -> &EquilibriumTimingReport {
        &self.facade_timing
    }

    /// Moves a range result to a presentation adapter without rebuilding raw
    /// points or the optional postprocessed series.
    pub fn into_parts(
        self,
    ) -> (
        ResolvedPhaseSystem,
        TemperatureRangeSolution,
        Option<TemperaturePostprocessingResult>,
    ) {
        (self.resolved, self.solution, self.postprocessing)
    }
}

/// One accepted P,H target range paired with its resolved lookup report.
#[derive(Debug, Clone)]
pub struct EquilibriumCalculatorPhRange {
    resolved: ResolvedPhaseSystem,
    solution: PhRangeSolution,
    instrumentation: EquilibriumInstrumentationReport,
    facade_timing: EquilibriumTimingReport,
}

impl EquilibriumCalculatorPhRange {
    pub fn resolved(&self) -> &ResolvedPhaseSystem {
        &self.resolved
    }

    pub fn solution(&self) -> &PhRangeSolution {
        &self.solution
    }

    /// Fine-grained evaluation counts captured for this facade operation.
    pub fn instrumentation_report(&self) -> &EquilibriumInstrumentationReport {
        &self.instrumentation
    }

    /// Optional stage timing for facade resolution and request preparation.
    pub fn facade_timing(&self) -> &EquilibriumTimingReport {
        &self.facade_timing
    }

    /// Moves a P,H range result to a presentation adapter without copying it.
    pub fn into_parts(self) -> (ResolvedPhaseSystem, PhRangeSolution) {
        (self.resolved, self.solution)
    }
}

/// Terminal typed outcome from [`EquilibriumCalculatorBuilder::solve`].
#[derive(Debug, Clone)]
pub enum EquilibriumCalculatorOutcome {
    PtPoint(EquilibriumCalculatorPoint),
    PtRange(EquilibriumCalculatorTemperatureRange),
    PhPoint(EquilibriumCalculatorPhPoint),
    PhRange(EquilibriumCalculatorPhRange),
}

impl EquilibriumCalculatorOutcome {
    fn with_instrumentation(self, instrumentation: EquilibriumInstrumentationReport) -> Self {
        match self {
            Self::PtPoint(mut point) => {
                point.instrumentation = instrumentation;
                Self::PtPoint(point)
            }
            Self::PtRange(mut range) => {
                range.instrumentation = instrumentation;
                Self::PtRange(range)
            }
            Self::PhPoint(mut point) => {
                point.instrumentation = instrumentation;
                Self::PhPoint(point)
            }
            Self::PhRange(mut range) => {
                range.instrumentation = instrumentation;
                Self::PhRange(range)
            }
        }
    }

    fn with_facade_timing(self, facade_timing: EquilibriumTimingReport) -> Self {
        match self {
            Self::PtPoint(mut point) => {
                point.facade_timing = facade_timing;
                Self::PtPoint(point)
            }
            Self::PtRange(mut range) => {
                range.facade_timing = facade_timing;
                Self::PtRange(range)
            }
            Self::PhPoint(mut point) => {
                point.facade_timing = facade_timing;
                Self::PhPoint(point)
            }
            Self::PhRange(mut range) => {
                range.facade_timing = facade_timing;
                Self::PhRange(range)
            }
        }
    }
}

/// Typed facade assembly and execution error.
#[derive(Debug, Error)]
pub enum EquilibriumCalculatorError {
    #[error("equilibrium calculator requires at least one phase")]
    MissingPhases,
    #[error("FromElements species-universe policy requires an elemental inventory")]
    MissingElementInventoryForUniverseSelection,
    #[error("an elemental numerical seed requires an elemental inventory")]
    MissingElementInventoryForNumericalSeed,
    #[error("FromElements species-universe policy cannot be combined with explicit phases")]
    ConflictingSpeciesUniverseDeclarations,
    #[error(
        "general lookup preferences, component pins, and NIST fallback do not apply to FromElements; configure candidate allowed_libraries and phase-plan source pins instead"
    )]
    LookupPolicyNotApplicableToElementDiscovery,
    #[error("equilibrium calculator requires initial moles")]
    MissingInitialMoles,
    #[error(
        "equilibrium calculator accepts either dense or phase-qualified initial composition, not both"
    )]
    ConflictingInitialComposition,
    #[error(
        "equilibrium calculator accepts either an elemental inventory or molecular initial amounts, not both"
    )]
    ConflictingPhysicalInputs,
    #[error("equilibrium calculator requires a P,T or P,H mode")]
    MissingMode,
    #[error("equilibrium calculator requires system pressure in Pa")]
    MissingPressure,
    #[error("equilibrium calculator requires standard-state reference pressure in Pa")]
    MissingReferencePressure,
    #[error("prepared equilibrium session requires a fixed P,T point mode")]
    PreparedSessionRequiresPtPoint,
    #[error("prepared equilibrium session currently supports fixed declared phases only")]
    PreparedSessionRequiresFixedPhases,
    #[error("prepared P,H session requires a fixed P,H point mode")]
    PreparedPhSessionRequiresPhPoint,
    #[error("prepared P,H session requires the explicit monolithic route")]
    PreparedPhSessionRequiresMonolithic,
    #[error("temperature postprocessing is available only for a P,T temperature range")]
    PostprocessingRequiresPtRange,
    #[error(transparent)]
    Resolve(#[from] SubstanceSystemFactoryError),
    #[error(transparent)]
    CandidateSelection(#[from] CandidateSelectionError),
    #[error(transparent)]
    Preparation(ReactionExtentError),
    #[error(transparent)]
    Solve(ReactionExtentError),
    #[error(transparent)]
    PhRange(PhRangeError),
}

impl From<ReactionExtentError> for EquilibriumCalculatorError {
    fn from(value: ReactionExtentError) -> Self {
        if matches!(&value, ReactionExtentError::Preparation(_)) {
            Self::Preparation(value)
        } else {
            Self::Solve(value)
        }
    }
}

impl From<PhRangeError> for EquilibriumCalculatorError {
    fn from(value: PhRangeError) -> Self {
        match value {
            PhRangeError::InvalidProblem(error) => Self::from(error),
            PhRangeError::Point(error) => Self::PhRange(PhRangeError::Point(error)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_candidate_selection::{
        CandidateRejectionReason, CandidateSelectionError, CandidateTemperatureRange,
        CandidateTemperatureSupport, EquilibriumCandidatePhaseAssignment,
        EquilibriumCandidatePhasePlan, EquilibriumCandidatePolicy, EquilibriumCandidateSelector,
    };
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_log_moles::Solvers;
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_rst_backend::RustedSciTheSolver;
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_solver_policy::{
        SolverBackend, SolverPolicy,
    };
    use crate::Thermodynamics::ChemEquilibrium::equilibrium_temperature_postprocessing::TemperatureResamplingGrid;
    use crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_problem::PhaseEquilibriumInputKind;
    use crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_solution::ExtensiveNormalizationTrigger;
    use crate::Thermodynamics::User_substances::{LibraryPriority, WhatIsFound};
    use std::time::Duration;

    const PRESSURE_PA: f64 = 101_325.0;
    const REFERENCE_PRESSURE_PA: f64 = 100_000.0;

    fn gas_point_builder() -> EquilibriumCalculatorBuilder {
        EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .expect("small gas phase declaration must validate")
            .initial_moles(vec![0.1, 0.05, 1.9])
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .production_cascade()
    }

    #[test]
    fn facade_solves_pt_then_ph_without_manual_resolved_request_assembly() {
        let point = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("facade P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(point.resolved())
            .expect("resolved gas phase must provide P,H thermochemistry");
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(point.solution().component_moles(), 2_500.0)
            .expect("accepted P,T state must evaluate total enthalpy");

        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let elemental_point = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(inventory.clone())
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_300.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .preset(EquilibriumCalculatorPreset::Timed)
            .solve()
            .expect("element-defined P,H point must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected element-defined P,H point, got {other:?}"),
        };
        assert!((elemental_point.solution().temperature() - 2_500.0).abs() < 1.0e-4);
        assert!(
            elemental_point
                .solution()
                .equilibrium()
                .accepted_solution()
                .validation()
                .max_abs_element_balance_error
                < 1.0e-7
        );
        assert!(elemental_point.solution().report().timing().enabled());
        assert!(elemental_point.solution().report().inner_timing().enabled());

        let elemental_range = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .over_enthalpy_range(
                vec![target_enthalpy, target_enthalpy + 1_000.0],
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .unwrap()
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .preset(EquilibriumCalculatorPreset::Timed)
            .instrumentation(EquilibriumInstrumentationMode::Enabled)
            .solve()
            .expect("element-defined P,H range must solve")
        {
            EquilibriumCalculatorOutcome::PhRange(range) => range,
            other => panic!("expected element-defined P,H range, got {other:?}"),
        };
        assert_eq!(elemental_range.solution().points().len(), 2);
        assert_eq!(elemental_range.solution().report().continuation_points(), 1);
        assert_eq!(elemental_range.solution().report().formulation_builds(), 1);
        assert!(elemental_range.solution().report().formulation_reuses() > 0);
        assert!(elemental_range.instrumentation_report().enabled());
        assert_eq!(
            elemental_range
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            1,
            "elemental P,H range must build the canonical bridge once"
        );
        println!(
            "ElementInventory range optimization P,H bridge_builds={} points={} continuation_points={} formulation_builds={}",
            elemental_range
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            elemental_range.solution().points().len(),
            elemental_range.solution().report().continuation_points(),
            elemental_range.solution().report().formulation_builds(),
        );
        assert!(
            elemental_range.solution().report().point_timing().total() > std::time::Duration::ZERO
        );
        for (point, expected_target) in elemental_range
            .solution()
            .points()
            .iter()
            .zip([target_enthalpy, target_enthalpy + 1_000.0])
        {
            let solution = point.solution();
            assert_eq!(
                solution.equilibrium().build_report().input_kind(),
                PhaseEquilibriumInputKind::ElementInventory
            );
            assert_eq!(
                solution.equilibrium().build_report().element_totals(),
                [4.0, 2.0]
            );
            assert_eq!(solution.target_enthalpy(), expected_target);
            assert!(solution.enthalpy_error().abs() <= solution.enthalpy_error_limit_joules());
        }

        let recovered = match gas_point_builder()
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_300.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .solve()
            .expect("facade P,H point must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected P,H point, got {other:?}"),
        };

        assert!(
            (recovered.solution().temperature() - 2_500.0).abs() < 1.0e-4,
            "P,H facade must recover the P,T reference temperature"
        );
        assert!(
            recovered
                .solution()
                .equilibrium()
                .accepted_solution()
                .validation()
                .max_abs_element_balance_error
                < 1.0e-7
        );
        assert!(!recovered.resolved().report().nist_fallback_enabled());
    }

    #[test]
    fn elemental_ph_range_preserves_transactional_rollback_after_continuation_failure() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();
        let unreachable_target = target_enthalpy + 1.0e9;
        let error = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)]).unwrap())
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .over_enthalpy_range(
                vec![target_enthalpy, unreachable_target],
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .unwrap()
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .solve()
            .expect_err("an unreachable second target must abort the complete range");

        match error {
            EquilibriumCalculatorError::PhRange(PhRangeError::Point(point)) => {
                assert_eq!(point.index(), 1);
                assert_eq!(point.target_enthalpy_joules(), unreachable_target);
            }
            other => panic!("expected point-indexed P,H range rollback error, got {other:?}"),
        }
    }

    #[test]
    fn facade_accepts_element_inventory_without_a_molecular_seed() {
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let result = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .solve()
            .expect("element-defined P,T point must solve");

        let point = match result {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected element-defined P,T point, got {other:?}"),
        };
        assert_eq!(point.solution().component_moles().len(), 3);
        assert!(
            point
                .solution()
                .component_moles()
                .iter()
                .all(|moles| moles.is_finite() && *moles >= 0.0)
        );
    }

    #[test]
    fn from_elements_policy_resolves_and_publishes_selection_provenance() {
        let repository = ThermoData::try_default_repository()
            .expect("bundled repository must load for automatic universe selection");
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let candidate_policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into()])
            .with_temperature_range(300.0, 1_200.0)
            .unwrap()
            .with_max_candidates(3)
            .unwrap();
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
            .select_inventory(&inventory, candidate_policy.clone())
            .expect("automatic candidate selection must succeed");
        let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::ideal_gas(
                PhaseId::new(Some("gas".into())),
                selection
                    .selected()
                    .iter()
                    .map(|candidate| candidate.record_key().to_string())
                    .collect(),
            ),
        ]);

        let result = EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy,
                phase_plan,
            })
            .element_inventory(inventory)
            .with_repository(repository)
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("automatic element-defined P,T point must solve");
        let EquilibriumCalculatorOutcome::PtPoint(point) = result else {
            panic!("expected an automatic element-defined P,T point");
        };
        let report = point
            .solution()
            .build_report()
            .candidate_selection()
            .expect("selection provenance must reach the accepted build report");
        assert_eq!(report.selected().len(), 3);
        assert_eq!(point.resolved().phase_specs().len(), 1);
    }

    #[test]
    fn from_elements_pt_and_ph_ranges_retain_matching_source_provenance() {
        let repository = ThermoData::try_default_repository()
            .expect("bundled repository must load for offline automatic selection");
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");

        let make_policy_and_plan =
            |lower, upper| {
                let policy = EquilibriumCandidatePolicy::default()
                    .with_allowed_libraries(vec!["NASA_gas".into()])
                    .with_temperature_range(lower, upper)
                    .unwrap()
                    .with_max_candidates(3)
                    .unwrap();
                let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
                    .select_inventory(&inventory, policy.clone())
                    .expect("offline catalog selection must succeed");
                assert!(selection.render_table().contains("CandidateLimit"));
                if lower == 2_400.0 {
                    println!("P,T candidate audit:\n{}", selection.render_table());
                }
                assert_eq!(selection.selected().len(), 3);
                assert!(selection.is_truncated());
                assert!(selection.rejected().iter().any(
                    |candidate| candidate.reason() == &CandidateRejectionReason::CandidateLimit
                ));
                assert!(
                    selection
                        .selected()
                        .iter()
                        .all(|candidate| candidate.temperature_support()
                            == CandidateTemperatureSupport::Supported)
                );
                let source_keys = selection
                    .selected()
                    .iter()
                    .map(|candidate| {
                        (
                            candidate.library().to_string(),
                            candidate.record_key().to_string(),
                        )
                    })
                    .collect::<Vec<_>>();
                let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
                    EquilibriumCandidatePhaseAssignment::ideal_gas(
                        PhaseId::new(Some("gas".into())),
                        selection
                            .selected()
                            .iter()
                            .map(|candidate| candidate.record_key().to_string())
                            .collect(),
                    ),
                ]);
                (policy, phase_plan, source_keys)
            };

        let (pt_policy, pt_plan, pt_sources) = make_policy_and_plan(2_400.0, 2_600.0);
        let pt_range = match EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy: pt_policy,
                phase_plan: pt_plan,
            })
            .element_inventory(inventory.clone())
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .over_temperature_range(vec![2_400.0, 2_500.0, 2_600.0])
            .unwrap()
            .solve()
            .expect("element-discovered offline P,T range must solve")
        {
            EquilibriumCalculatorOutcome::PtRange(range) => range,
            other => panic!("expected element-discovered P,T range, got {other:?}"),
        };
        assert_eq!(pt_range.solution().points().len(), 3);
        for point in pt_range.solution().points() {
            let solution = point.solution();
            let validation = solution.accepted_solution().validation();
            let relative_balance = validation.max_abs_element_balance_error / 4.0;
            assert!(validation.residual_l2_norm.is_finite());
            assert!(validation.residual_l2_norm < 1.0e-6);
            assert!(relative_balance < 1.0e-7);
            assert!(
                solution
                    .component_moles()
                    .iter()
                    .all(|moles| moles.is_finite() && *moles >= 0.0)
            );
            println!(
                "P,T accepted: T={:.3} K residual={:.3e} relative_balance={:.3e}",
                solution.conditions().temperature(),
                validation.residual_l2_norm,
                relative_balance,
            );
            let selection = solution
                .build_report()
                .candidate_selection()
                .expect("accepted automatic P,T point must retain candidate evidence");
            let sources = selection
                .selected()
                .iter()
                .map(|candidate| {
                    (
                        candidate.library().to_string(),
                        candidate.record_key().to_string(),
                    )
                })
                .collect::<Vec<_>>();
            assert_eq!(sources, pt_sources);
        }

        let pt_point = &pt_range.solution().points()[1];
        let resolved_table = pt_range.resolved().report().render_table();
        println!("Resolved P,T source report:\n{resolved_table}");
        assert!(resolved_table.contains("NIST fallback=disabled"));
        assert!(resolved_table.contains("Pending means the property was not queried"));
        assert!(resolved_table.contains("Thermo"));
        for (_, record_key) in &pt_sources {
            assert!(resolved_table.contains(record_key));
        }
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(pt_range.resolved()).unwrap();
        let enthalpy_model = thermochemistry.enthalpy_model();
        let targets = [2_500.0, 2_550.0]
            .into_iter()
            .map(|temperature| {
                enthalpy_model
                    .evaluate_total(pt_point.solution().component_moles(), temperature)
                    .expect("resolved NASA coefficients must evaluate enthalpy")
            })
            .collect::<Vec<_>>();

        let (ph_policy, ph_plan, ph_sources) = make_policy_and_plan(2_300.0, 2_700.0);
        assert_eq!(
            pt_sources, ph_sources,
            "both routes must use the same exact records"
        );
        let ph_range = match EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy: ph_policy,
                phase_plan: ph_plan,
            })
            .element_inventory(inventory)
            .with_repository(repository)
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .over_enthalpy_range(
                targets.clone(),
                2_500.0,
                TemperatureBounds::new(2_300.0, 2_700.0).unwrap(),
            )
            .unwrap()
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .solve()
            .expect("element-discovered offline P,H range must solve")
        {
            EquilibriumCalculatorOutcome::PhRange(range) => range,
            other => panic!("expected element-discovered P,H range, got {other:?}"),
        };
        assert_eq!(ph_range.solution().points().len(), targets.len());

        let mut published_sources = Vec::new();
        for point in ph_range.solution().points() {
            let solution = point.solution();
            let equilibrium = solution.equilibrium();
            let build_report = equilibrium.build_report();
            assert_eq!(
                build_report.input_kind(),
                PhaseEquilibriumInputKind::ElementInventory
            );
            assert_eq!(build_report.element_totals(), [4.0, 2.0]);
            assert!(solution.enthalpy_error().abs() <= solution.enthalpy_error_limit_joules());
            let validation = equilibrium.accepted_solution().validation();
            let relative_balance = validation.max_abs_element_balance_error / 4.0;
            assert!(validation.residual_l2_norm.is_finite());
            assert!(validation.residual_l2_norm < 1.0e-6);
            assert!(relative_balance < 1.0e-7);
            assert!(
                equilibrium
                    .component_moles()
                    .iter()
                    .all(|moles| moles.is_finite() && *moles >= 0.0)
            );
            println!(
                "P,H accepted: T={:.3} K enthalpy_error={:.3e} J residual={:.3e} relative_balance={:.3e}",
                solution.temperature(),
                solution.enthalpy_error(),
                validation.residual_l2_norm,
                relative_balance,
            );
            let selection = build_report
                .candidate_selection()
                .expect("accepted automatic range point must retain candidate evidence");
            let sources = selection
                .selected()
                .iter()
                .map(|candidate| {
                    (
                        candidate.library().to_string(),
                        candidate.record_key().to_string(),
                    )
                })
                .collect::<Vec<_>>();
            assert_eq!(sources, pt_sources);
            published_sources = sources;
            assert_eq!(ph_range.resolved().phase_specs()[0].components().len(), 3);
        }
        let resolution_table = ph_range.resolved().report().render_table();
        println!("Resolved P,H source report:\n{resolution_table}");
        assert!(resolution_table.contains("NIST fallback=disabled"));
        assert!(resolution_table.contains("Pending means the property was not queried"));
        for (_, record_key) in &pt_sources {
            assert!(resolution_table.contains(record_key));
        }
        assert_eq!(published_sources, pt_sources);
    }

    #[test]
    fn from_elements_facade_derives_point_temperature_screening_when_policy_omits_range() {
        let repository = ThermoData::try_default_repository()
            .expect("bundled repository must load for automatic universe selection");
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let candidate_policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into()])
            .with_max_candidates(3)
            .unwrap();
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
            .select_inventory(&inventory, candidate_policy.clone())
            .expect("automatic candidate selection must succeed");
        let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::ideal_gas(
                PhaseId::new(Some("gas".into())),
                selection
                    .selected()
                    .iter()
                    .map(|candidate| candidate.record_key().to_string())
                    .collect(),
            ),
        ]);

        let result = EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy,
                phase_plan,
            })
            .element_inventory(inventory)
            .with_repository(repository)
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("facade must derive the point screening range");
        assert!(matches!(result, EquilibriumCalculatorOutcome::PtPoint(_)));
    }

    #[test]
    fn automatic_candidate_temperature_policy_covers_ranges_and_rejects_narrow_ph_bounds() {
        let policy = EquilibriumCandidatePolicy::default();
        let pt_range = EquilibriumCalculationMode::PtRange {
            temperatures: TemperatureGrid::new(vec![900.0, 1_000.0, 1_200.0]).unwrap(),
        };
        let derived = EquilibriumCalculatorBuilder::candidate_policy_for_mode(&policy, &pt_range)
            .expect("missing policy range must be derived from the PT grid");
        assert_eq!(
            derived.temperature_range().unwrap(),
            CandidateTemperatureRange::new(900.0, 1_200.0).unwrap()
        );

        let configured = policy.with_temperature_range(300.0, 1_000.0).unwrap();
        let ph_point = EquilibriumCalculationMode::PhPoint {
            target_enthalpy: TotalEnthalpyJoules::new(0.0).unwrap(),
            initial_temperature_kelvin: 950.0,
            temperature_bounds: TemperatureBounds::new(900.0, 1_200.0).unwrap(),
        };
        let error = EquilibriumCalculatorBuilder::candidate_policy_for_mode(&configured, &ph_point)
            .expect_err("a policy narrower than PH bounds must be rejected");
        assert!(matches!(
            error,
            CandidateSelectionError::InvalidPolicy(message)
                if message.contains("does not cover calculation range")
        ));
    }

    #[test]
    fn molecular_and_elemental_facade_inputs_match_at_pressure_distinct_from_reference_pressure() {
        assert_ne!(PRESSURE_PA, REFERENCE_PRESSURE_PA);
        let molecular_pt = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .initial_moles(vec![2.0, 1.0, 0.0])
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .production_cascade()
            .solve()
            .expect("molecular P,T facade input must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected molecular P,T point, got {other:?}"),
        };
        let elemental_pt = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)]).unwrap())
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .production_cascade()
            .solve()
            .expect("elemental P,T facade input must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected elemental P,T point, got {other:?}"),
        };

        assert_eq!(
            molecular_pt.resolved().phase_specs(),
            elemental_pt.resolved().phase_specs()
        );
        assert_eq!(
            molecular_pt.solution().build_report().element_totals(),
            elemental_pt.solution().build_report().element_totals()
        );
        for (index, (molecular_moles, elemental_moles)) in molecular_pt
            .solution()
            .component_moles()
            .iter()
            .zip(elemental_pt.solution().component_moles())
            .enumerate()
        {
            assert!(
                (molecular_moles - elemental_moles).abs() < 1.0e-6,
                "PT component {index}: molecular={molecular_moles:?}, elemental={elemental_moles:?}"
            );
        }

        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(molecular_pt.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(molecular_pt.solution().component_moles(), 2_500.0)
            .unwrap();
        let bounds = TemperatureBounds::new(2_100.0, 2_900.0).unwrap();
        let mut ph_temperature_options = PhTemperatureSolveOptions::default();
        ph_temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let molecular_ph = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .initial_moles(vec![2.0, 1.0, 0.0])
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_300.0,
                bounds,
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .ph_temperature_options(ph_temperature_options.clone())
            .production_cascade()
            .solve()
            .expect("molecular P,H facade input must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected molecular P,H point, got {other:?}"),
        };
        let elemental_ph = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)]).unwrap())
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_300.0,
                bounds,
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .ph_temperature_options(ph_temperature_options)
            .production_cascade()
            .solve()
            .expect("elemental P,H facade input must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected elemental P,H point, got {other:?}"),
        };

        assert_eq!(
            molecular_ph.resolved().phase_specs(),
            elemental_ph.resolved().phase_specs()
        );
        assert_eq!(
            molecular_ph
                .solution()
                .equilibrium()
                .build_report()
                .element_totals(),
            elemental_ph
                .solution()
                .equilibrium()
                .build_report()
                .element_totals()
        );
        assert!(
            (molecular_ph.solution().temperature() - elemental_ph.solution().temperature()).abs()
                < 1.0e-4,
            "PH temperature: molecular={}, elemental={}",
            molecular_ph.solution().temperature(),
            elemental_ph.solution().temperature()
        );
        for (index, (molecular_moles, elemental_moles)) in molecular_ph
            .solution()
            .equilibrium()
            .component_moles()
            .iter()
            .zip(elemental_ph.solution().equilibrium().component_moles())
            .enumerate()
        {
            assert!(
                (molecular_moles - elemental_moles).abs() < 1.0e-6,
                "PH component {index}: molecular={molecular_moles:?}, elemental={elemental_moles:?}"
            );
        }
    }

    #[test]
    fn calculator_three_way_pt_metamorphic_inputs_with_same_b_match() {
        let solve_molecular = |initial_moles| match gas_point_builder()
            .initial_moles(initial_moles)
            .at_temperature(2_500.0)
            .solve()
            .expect("molecular P,T feed must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected molecular P,T point, got {other:?}"),
        };
        let molecular_reactants = solve_molecular(vec![2.0, 1.0, 0.0]);
        let molecular_mixed = solve_molecular(vec![1.0, 0.5, 1.0]);
        let elemental = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)]).unwrap())
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .production_cascade()
            .solve()
            .expect("elemental P,T feed must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected elemental P,T point, got {other:?}"),
        };

        let reference = molecular_reactants.solution();
        for (name, point) in [
            ("molecular-mixed", &molecular_mixed),
            ("elemental", &elemental),
        ] {
            let solution = point.solution();
            assert_eq!(
                point.resolved().phase_specs(),
                molecular_reactants.resolved().phase_specs()
            );
            assert_eq!(
                solution.metadata().components(),
                reference.metadata().components()
            );
            assert_eq!(solution.conditions(), reference.conditions());
            assert_eq!(solution.build_report().element_labels(), ["H", "O"]);
            assert_eq!(solution.build_report().element_totals(), [4.0, 2.0]);

            for component in reference.metadata().components() {
                let expected_fraction = reference
                    .mole_fraction_for(component.id())
                    .expect("reference component fraction must exist");
                let actual_fraction = solution
                    .mole_fraction_for(component.id())
                    .expect("candidate component fraction must exist");
                assert!(
                    (actual_fraction - expected_fraction).abs() < 1.0e-8,
                    "{name} fraction for {} differs: actual={actual_fraction:?}, expected={expected_fraction:?}",
                    component.label()
                );
            }
            for (index, (actual, expected)) in solution
                .component_moles()
                .iter()
                .zip(reference.component_moles())
                .enumerate()
            {
                assert!(
                    (actual - expected).abs() < 1.0e-6,
                    "{name} component {index}: actual={actual:?}, expected={expected:?}"
                );
            }

            let actual_validation = solution.accepted_solution().validation();
            let reference_validation = reference.accepted_solution().validation();
            assert!(
                actual_validation.residual_l2_norm < 1.0e-5
                    && reference_validation.residual_l2_norm < 1.0e-5
                    && (actual_validation.residual_l2_norm - reference_validation.residual_l2_norm)
                        .abs()
                        < 1.0e-5,
                "{name} residual quality differs too much: actual={}, expected={}",
                actual_validation.residual_l2_norm,
                reference_validation.residual_l2_norm
            );
            assert!(actual_validation.max_abs_element_balance_error / 4.0 < 1.0e-7);
        }
    }

    #[test]
    fn elemental_calculator_ph_distinct_targets_recover_distinct_temperatures() {
        let solve_pt = |temperature| match gas_point_builder()
            .at_temperature(temperature)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let low_reference = solve_pt(2_200.0);
        let high_reference = solve_pt(2_600.0);
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(low_reference.resolved()).unwrap();
        let low_target = thermochemistry
            .enthalpy_model()
            .evaluate_total(low_reference.solution().component_moles(), 2_200.0)
            .unwrap();
        let high_target = thermochemistry
            .enthalpy_model()
            .evaluate_total(high_reference.solution().component_moles(), 2_600.0)
            .unwrap();
        assert!(high_target > low_target);

        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let solve_elemental_ph =
            |target, initial_temperature| match EquilibriumCalculator::builder()
                .single_ideal_gas(["H2", "O2", "H2O"])
                .unwrap()
                .element_inventory(
                    ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)]).unwrap(),
                )
                .prefer_libraries(["NASA_gas"])
                .offline_only()
                .pressure_pa(PRESSURE_PA)
                .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                .at_total_enthalpy(
                    TotalEnthalpyJoules::new(target).unwrap(),
                    initial_temperature,
                    TemperatureBounds::new(1_900.0, 2_900.0).unwrap(),
                )
                .ph_solve_mode(PhSolveMode::NestedTemperature)
                .ph_temperature_options(temperature_options.clone())
                .production_cascade()
                .solve()
                .expect("elemental P,H target must solve")
            {
                EquilibriumCalculatorOutcome::PhPoint(point) => point,
                other => panic!("expected elemental P,H point, got {other:?}"),
            };
        let low = solve_elemental_ph(low_target, 2_100.0);
        let high = solve_elemental_ph(high_target, 2_500.0);

        assert!(high.solution().temperature() > low.solution().temperature());
        assert!((high.solution().temperature() - low.solution().temperature()).abs() > 100.0);
        for point in [&low, &high] {
            assert_eq!(
                point.solution().equilibrium().build_report().input_kind(),
                PhaseEquilibriumInputKind::ElementInventory
            );
            assert_eq!(
                point
                    .solution()
                    .equilibrium()
                    .build_report()
                    .element_totals(),
                [4.0, 2.0]
            );
            assert!(
                point.solution().enthalpy_error().abs()
                    <= point.solution().enthalpy_error_limit_joules()
            );
            assert!(point.solution().scaled_enthalpy_error().abs() <= 1.0e-7);
        }
    }

    #[test]
    fn elemental_calculator_pt_is_extensive_under_inventory_scaling() {
        let solve = |scale| match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(
                ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)]).unwrap(),
            )
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .production_cascade()
            .solve()
            .expect("scaled elemental P,T feed must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected elemental P,T point, got {other:?}"),
        };
        let baseline = solve(1.0);
        let scaled = solve(10.0);

        assert_eq!(
            baseline.resolved().phase_specs(),
            scaled.resolved().phase_specs()
        );
        assert_eq!(baseline.solution().phases(), scaled.solution().phases());
        assert_eq!(
            baseline.solution().metadata().components(),
            scaled.solution().metadata().components()
        );
        assert_eq!(
            baseline.solution().build_report().element_totals(),
            [4.0, 2.0]
        );
        assert_eq!(
            scaled.solution().build_report().element_totals(),
            [40.0, 20.0]
        );
        for component in baseline.solution().metadata().components() {
            let baseline_fraction = baseline
                .solution()
                .mole_fraction_for(component.id())
                .unwrap();
            let scaled_fraction = scaled.solution().mole_fraction_for(component.id()).unwrap();
            assert!((scaled_fraction - baseline_fraction).abs() < 1.0e-8);
        }
        for (index, (baseline_moles, scaled_moles)) in baseline
            .solution()
            .component_moles()
            .iter()
            .zip(scaled.solution().component_moles())
            .enumerate()
        {
            assert!(
                (scaled_moles / 10.0 - baseline_moles).abs() < 1.0e-6,
                "component {index}: baseline={baseline_moles:?}, scaled={scaled_moles:?}"
            );
        }
        let baseline_balance = baseline
            .solution()
            .accepted_solution()
            .validation()
            .max_abs_element_balance_error
            / 4.0;
        let scaled_balance = scaled
            .solution()
            .accepted_solution()
            .validation()
            .max_abs_element_balance_error
            / 40.0;
        assert!(baseline_balance < 1.0e-7);
        assert!(scaled_balance < 1.0e-7);
        assert!((scaled_balance - baseline_balance).abs() < 1.0e-7);
    }

    #[test]
    fn elemental_calculator_ph_is_extensive_under_inventory_and_enthalpy_scaling() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let solve = |scale| match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(
                ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)]).unwrap(),
            )
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy * scale).unwrap(),
                2_300.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .ph_temperature_options(temperature_options.clone())
            .production_cascade()
            .solve()
            .expect("scaled elemental P,H feed must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected elemental P,H point, got {other:?}"),
        };
        let baseline = solve(1.0);
        let scaled = solve(10.0);

        assert!(
            (scaled.solution().temperature() - baseline.solution().temperature()).abs() < 1.0e-4
        );
        assert_eq!(
            baseline.solution().equilibrium().phases(),
            scaled.solution().equilibrium().phases()
        );
        assert_eq!(
            baseline
                .solution()
                .equilibrium()
                .build_report()
                .element_totals(),
            [4.0, 2.0]
        );
        assert_eq!(
            scaled
                .solution()
                .equilibrium()
                .build_report()
                .element_totals(),
            [40.0, 20.0]
        );
        for component in baseline.solution().equilibrium().metadata().components() {
            let baseline_fraction = baseline
                .solution()
                .equilibrium()
                .mole_fraction_for(component.id())
                .unwrap();
            let scaled_fraction = scaled
                .solution()
                .equilibrium()
                .mole_fraction_for(component.id())
                .unwrap();
            assert!((scaled_fraction - baseline_fraction).abs() < 1.0e-8);
        }
        for (index, (baseline_moles, scaled_moles)) in baseline
            .solution()
            .equilibrium()
            .component_moles()
            .iter()
            .zip(scaled.solution().equilibrium().component_moles())
            .enumerate()
        {
            assert!(
                (scaled_moles / 10.0 - baseline_moles).abs() < 1.0e-6,
                "component {index}: baseline={baseline_moles:?}, scaled={scaled_moles:?}"
            );
        }
        for point in [&baseline, &scaled] {
            assert!(
                point.solution().enthalpy_error().abs()
                    <= point.solution().enthalpy_error_limit_joules()
            );
            assert!(point.solution().scaled_enthalpy_error().abs() <= 1.0e-7);
        }
    }

    #[test]
    fn elemental_calculator_ph_recovers_a_large_inventory_point_transactionally() {
        const SCALE: f64 = 1.0e4;

        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let solve = |scale| match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(
                ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)]).unwrap(),
            )
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy * scale).unwrap(),
                2_300.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::NestedTemperature)
            .ph_temperature_options(temperature_options.clone())
            .production_cascade()
            .solve()
            .expect("elemental P,H point must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected elemental P,H point, got {other:?}"),
        };

        let baseline = solve(1.0);
        let recovered = solve(SCALE);
        let evidence = recovered
            .solution()
            .equilibrium()
            .extensive_normalization_recovery()
            .expect("the large point must retain normalized-recovery provenance");

        assert!((evidence.physical_inventory_scale - 6.0 * SCALE).abs() < 1.0e-6);
        assert!(
            (recovered.solution().temperature() - baseline.solution().temperature()).abs() < 1.0e-4
        );
        for (index, (baseline_moles, recovered_moles)) in baseline
            .solution()
            .equilibrium()
            .component_moles()
            .iter()
            .zip(recovered.solution().equilibrium().component_moles())
            .enumerate()
        {
            assert!(
                (recovered_moles / SCALE - baseline_moles).abs() < 1.0e-6,
                "component {index}: baseline={baseline_moles:?}, recovered={recovered_moles:?}"
            );
        }
    }

    #[test]
    fn elemental_calculator_ph_scale_envelope_characterization() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let solve = |scale| {
            EquilibriumCalculator::builder()
                .single_ideal_gas(["H2", "O2", "H2O"])
                .unwrap()
                .element_inventory(
                    ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)])
                        .unwrap(),
                )
                .prefer_libraries(["NASA_gas"])
                .offline_only()
                .pressure_pa(PRESSURE_PA)
                .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                .at_total_enthalpy(
                    TotalEnthalpyJoules::new(target_enthalpy * scale).unwrap(),
                    2_300.0,
                    TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
                )
                .ph_solve_mode(PhSolveMode::NestedTemperature)
                .ph_temperature_options(temperature_options.clone())
                .production_cascade()
                .solve()
        };

        let baseline = match solve(1.0).expect("baseline elemental P,H point must solve") {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected baseline elemental P,H point, got {other:?}"),
        };
        let normalized_first =
            match solve(1.0 / 6.0).expect("unit-inventory normalized-first P,H point must solve") {
                EquilibriumCalculatorOutcome::PhPoint(point) => point,
                other => panic!("expected normalized-first P,H point, got {other:?}"),
            };
        println!(
            "elemental P,H lower-scale characterization baseline T={:.9} K normalized_first_T={:.9} K normalized_first_residual={:.6e} normalized_first_balance={:.6e}",
            baseline.solution().temperature(),
            normalized_first.solution().temperature(),
            normalized_first
                .solution()
                .equilibrium()
                .accepted_solution()
                .validation()
                .residual_l2_norm,
            normalized_first
                .solution()
                .equilibrium()
                .accepted_solution()
                .validation()
                .max_abs_element_balance_error,
        );

        for scale in [
            1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2, 1.0e-1, 1.0, 10.0, 1.0e2, 1.0e3, 1.0e4, 1.0e6,
            1.0e8,
        ] {
            match solve(scale) {
                Ok(EquilibriumCalculatorOutcome::PhPoint(point)) => {
                    let temperature_delta =
                        (point.solution().temperature() - baseline.solution().temperature()).abs();
                    let max_relative_mole_error = baseline
                        .solution()
                        .equilibrium()
                        .component_moles()
                        .iter()
                        .zip(point.solution().equilibrium().component_moles())
                        .map(|(baseline_moles, scaled_moles)| {
                            ((scaled_moles / scale) - baseline_moles).abs()
                                / baseline_moles.abs().max(1.0e-30)
                        })
                        .fold(0.0_f64, f64::max);
                    let validation = point
                        .solution()
                        .equilibrium()
                        .accepted_solution()
                        .validation();
                    let relative_balance =
                        validation.max_abs_element_balance_error / (6.0 * scale).max(1.0e-30);
                    let normalized_moles: Vec<_> = normalized_first
                        .solution()
                        .equilibrium()
                        .component_moles()
                        .iter()
                        .map(|moles| moles * 6.0 * scale)
                        .collect();
                    let normalized_enthalpy = thermochemistry
                        .enthalpy_model()
                        .evaluate_total(
                            &normalized_moles,
                            normalized_first.solution().temperature(),
                        )
                        .expect("normalized-first physical enthalpy evaluates");
                    let normalized_h_error = normalized_enthalpy - target_enthalpy * scale;
                    let normalized_balance = [
                        (2.0 * normalized_moles[0] + 2.0 * normalized_moles[2] - 4.0 * scale).abs(),
                        (2.0 * normalized_moles[1] + normalized_moles[2] - 2.0 * scale).abs(),
                    ]
                    .into_iter()
                    .fold(0.0_f64, f64::max);
                    assert!(temperature_delta < 1.0e-4, "scale={scale:e}");
                    assert!(max_relative_mole_error < 1.0e-5, "scale={scale:e}");
                    assert!(relative_balance < 1.0e-6, "scale={scale:e}");
                    assert!(validation.residual_l2_norm < 1.0e-6, "scale={scale:e}");
                    if 6.0 * scale < 1.0 {
                        let evidence = point
                            .solution()
                            .equilibrium()
                            .extensive_normalization_recovery()
                            .expect("small physical inventory must retain normalization evidence");
                        assert!(matches!(
                            evidence.trigger,
                            ExtensiveNormalizationTrigger::SmallScalePreconditioning { .. }
                        ));
                        assert!(evidence.reconstructed_physical_boundary);
                        assert!(evidence.physical_retry_backend.is_none());
                        assert!(evidence.normalized_discovery_duration > Duration::ZERO);
                        assert!(normalized_balance / (6.0 * scale) < 1.0e-6);
                        assert!(
                            normalized_h_error.abs()
                                < point.solution().enthalpy_error_limit_joules()
                        );
                    }
                    println!(
                        "elemental P,H scale={scale:.1e} status=ok delta_T={temperature_delta:.6e} K max_relative_mole_error={max_relative_mole_error:.6e} residual={:.6e} relative_balance={relative_balance:.6e} enthalpy_error={:.6e} enthalpy_error_limit={:.6e} scaled_enthalpy_error={:.6e} normalized_first_delta_T={:.6e} K normalized_first_balance={normalized_balance:.6e} normalized_first_enthalpy_error={normalized_h_error:.6e}",
                        validation.residual_l2_norm,
                        point.solution().enthalpy_error(),
                        point.solution().enthalpy_error_limit_joules(),
                        point.solution().scaled_enthalpy_error(),
                        (normalized_first.solution().temperature()
                            - baseline.solution().temperature())
                        .abs(),
                    );
                }
                Ok(other) => panic!("scale {scale:e} returned unexpected outcome {other:?}"),
                Err(error) => panic!("elemental P,H scale={scale:e} failed: {error:?}"),
            }
        }
    }

    #[test]
    #[ignore = "compare proactive and failure-triggered policies on historical low-scale regressions"]
    fn elemental_ph_proactive_vs_failure_only_regression_matrix() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();
        let baseline_moles = reference.solution().component_moles();
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;
        let policies = [
            (
                "proactive",
                crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_workflow::
                    ExtensiveNormalizationPolicy::OnNumericalFailureAndSmallScalePhPreconditioning,
            ),
            (
                "failure-only",
                crate::Thermodynamics::ChemEquilibrium::phase_equilibrium_workflow::
                    ExtensiveNormalizationPolicy::OnNumericalFailure,
            ),
        ];

        println!("historical elemental P,H proactive-policy comparison");
        println!(
            "scale | policy | outcome | dT_K | max_relative_moles | residual | relative_balance | normalization"
        );
        for scale in [1.0e-6, 1.0e-2, 1.0e-1] {
            for (policy_name, normalization_policy) in policies {
                let options = EquilibriumSolveOptions::default()
                    .with_extensive_normalization_policy(normalization_policy);
                let result = EquilibriumCalculator::builder()
                    .single_ideal_gas(["H2", "O2", "H2O"])
                    .unwrap()
                    .element_inventory(
                        ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)])
                            .unwrap(),
                    )
                    .prefer_libraries(["NASA_gas"])
                    .offline_only()
                    .pressure_pa(PRESSURE_PA)
                    .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                    .at_total_enthalpy(
                        TotalEnthalpyJoules::new(target_enthalpy * scale).unwrap(),
                        2_300.0,
                        TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
                    )
                    .ph_solve_mode(PhSolveMode::NestedTemperature)
                    .ph_temperature_options(temperature_options.clone())
                    .production_cascade()
                    .solve_options(options)
                    .solve();

                match result {
                    Ok(EquilibriumCalculatorOutcome::PhPoint(point)) => {
                        let equilibrium = point.solution().equilibrium();
                        let validation = equilibrium.accepted_solution().validation();
                        let d_temperature = (point.solution().temperature() - 2_500.0).abs();
                        let max_relative_moles = baseline_moles
                            .iter()
                            .zip(equilibrium.component_moles())
                            .map(|(&base, &actual)| {
                                (base - actual / scale).abs() / base.abs().max(1.0e-30)
                            })
                            .fold(0.0_f64, f64::max);
                        let relative_balance =
                            validation.max_abs_element_balance_error / (6.0 * scale).max(1.0e-30);
                        let gate_pass = d_temperature < 1.0e-4
                            && max_relative_moles < 1.0e-5
                            && validation.residual_l2_norm < 1.0e-6
                            && relative_balance < 1.0e-6
                            && point.solution().enthalpy_error().abs()
                                <= point.solution().enthalpy_error_limit_joules();
                        let normalization = equilibrium
                            .extensive_normalization_recovery()
                            .map(|evidence| format!("{:?}", evidence.trigger))
                            .unwrap_or_else(|| "none".to_string());
                        println!(
                            "{scale:.0e} | {policy_name} | {} | {d_temperature:.3e} | {max_relative_moles:.3e} | {:.3e} | {relative_balance:.3e} | {normalization}",
                            if gate_pass {
                                "PHYSICAL_GATE_PASS"
                            } else {
                                "SOLVED_OUTSIDE_GATE"
                            },
                            validation.residual_l2_norm,
                        );

                        if policy_name == "proactive" {
                            assert!(
                                gate_pass,
                                "proactive elemental regression failed at {scale:e}"
                            );
                            let evidence = equilibrium.extensive_normalization_recovery().expect(
                                "proactive low-scale solve must retain normalization evidence",
                            );
                            assert!(matches!(
                                evidence.trigger,
                                ExtensiveNormalizationTrigger::SmallScalePreconditioning { .. }
                            ));
                            assert!(evidence.reconstructed_physical_boundary);
                        }
                    }
                    Ok(other) => {
                        panic!("{policy_name} scale={scale:e}: unexpected outcome {other:?}")
                    }
                    Err(error) if policy_name == "failure-only" => {
                        println!(
                            "{scale:.0e} | {policy_name} | NUMERICAL_FAILURE | - | - | - | - | {error}"
                        );
                    }
                    Err(error) => {
                        panic!("proactive elemental regression failed at {scale:e}: {error}")
                    }
                }
            }
        }
    }

    #[test]
    fn elemental_ph_small_scale_backend_matrix() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();

        let mut backends = RustedSciTheSolver::recommended_cascade()
            .into_iter()
            .map(|backend| (backend.name(), SolverBackend::RustedSciThe(backend)))
            .collect::<Vec<_>>();
        backends.extend([
            ("native_lm", SolverBackend::Native(Solvers::LM)),
            ("native_nr", SolverBackend::Native(Solvers::NR)),
            ("native_tr", SolverBackend::Native(Solvers::TR)),
        ]);
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;

        let solve = |scale, backend| {
            EquilibriumCalculator::builder()
                .single_ideal_gas(["H2", "O2", "H2O"])
                .unwrap()
                .element_inventory(
                    ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)])
                        .unwrap(),
                )
                .prefer_libraries(["NASA_gas"])
                .offline_only()
                .pressure_pa(PRESSURE_PA)
                .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                .at_total_enthalpy(
                    TotalEnthalpyJoules::new(target_enthalpy * scale).unwrap(),
                    2_300.0,
                    TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
                )
                .ph_solve_mode(PhSolveMode::NestedTemperature)
                .ph_temperature_options(temperature_options.clone())
                .solver_policy(SolverPolicy::Single(backend))
                .expect("single backend policy must validate")
                .solve()
        };

        println!("Elemental H2/O2/H2O P,H per-backend small-scale matrix");
        println!(
            "backend | scale | status | delta_T_K | max_relative_moles | residual | relative_balance"
        );
        let mut passed = Vec::new();
        for (name, backend) in backends {
            let baseline = match solve(1.0, backend) {
                Ok(EquilibriumCalculatorOutcome::PhPoint(point)) => point,
                Ok(other) => panic!("{name} returned unexpected baseline outcome {other:?}"),
                Err(error) => {
                    println!("{name} | 1e0 | FAILED_BASELINE | {error}");
                    continue;
                }
            };

            for scale in [1.0e-2, 1.0e-6] {
                let point = match solve(scale, backend) {
                    Ok(EquilibriumCalculatorOutcome::PhPoint(point)) => point,
                    Ok(other) => panic!("{name} returned unexpected scaled outcome {other:?}"),
                    Err(error) => {
                        println!("{name} | {scale:.0e} | FAILED | - | - | - | - | {error}");
                        continue;
                    }
                };
                let temperature_delta =
                    (point.solution().temperature() - baseline.solution().temperature()).abs();
                let max_relative_moles = baseline
                    .solution()
                    .equilibrium()
                    .component_moles()
                    .iter()
                    .zip(point.solution().equilibrium().component_moles())
                    .map(|(&expected, &actual)| {
                        (expected - actual / scale).abs() / expected.abs().max(1.0e-30)
                    })
                    .fold(0.0_f64, f64::max);
                let validation = point
                    .solution()
                    .equilibrium()
                    .accepted_solution()
                    .validation();
                let relative_balance = validation.max_abs_element_balance_error / (6.0 * scale);

                assert!(temperature_delta < 1.0e-4, "{name} scale={scale:e}");
                assert!(max_relative_moles < 1.0e-5, "{name} scale={scale:e}");
                assert!(
                    validation.residual_l2_norm < 1.0e-6,
                    "{name} scale={scale:e}"
                );
                assert!(relative_balance < 1.0e-6, "{name} scale={scale:e}");
                let evidence = point
                    .solution()
                    .equilibrium()
                    .extensive_normalization_recovery()
                    .expect("sub-mole physical inventory must report normalization evidence");
                assert!(matches!(
                    evidence.trigger,
                    ExtensiveNormalizationTrigger::SmallScalePreconditioning { .. }
                ));
                assert!(evidence.reconstructed_physical_boundary);
                assert!(evidence.physical_retry_backend.is_none());
                println!(
                    "{name} | {scale:.0e} | PASS | {temperature_delta:.3e} | {max_relative_moles:.3e} | {:.3e} | {relative_balance:.3e}",
                    validation.residual_l2_norm,
                );
                passed.push((name, scale));
            }
        }
        for required in [
            ("rst_levenberg_marquardt", 1.0e-2),
            ("rst_levenberg_marquardt", 1.0e-6),
            ("rst_minpack_levenberg_marquardt", 1.0e-2),
            ("rst_minpack_levenberg_marquardt", 1.0e-6),
            ("native_lm", 1.0e-2),
            ("native_lm", 1.0e-6),
        ] {
            assert!(
                passed.contains(&required),
                "required small-scale backend witness did not pass: {required:?}; passed={passed:?}"
            );
        }
    }

    #[test]
    fn elemental_monolithic_ph_normalization_matches_all_three_facade_paths() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T state must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(reference.resolved())
            .expect("reference state must provide thermochemistry");
        let base_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .expect("reference total enthalpy must evaluate");
        let bounds = TemperatureBounds::new(2_100.0, 2_900.0).unwrap();
        let mut temperature_options = PhTemperatureSolveOptions::default();
        temperature_options.scaled_enthalpy_tolerance = 1.0e-7;

        let builder = |scale: f64| {
            EquilibriumCalculator::builder()
                .single_ideal_gas(["H2", "O2", "H2O"])
                .unwrap()
                .element_inventory(
                    ElementInventory::from_amounts([("H", 4.0 * scale), ("O", 2.0 * scale)])
                        .unwrap(),
                )
                .prefer_libraries(["NASA_gas"])
                .offline_only()
                .pressure_pa(PRESSURE_PA)
                .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                .ph_solve_mode(PhSolveMode::Monolithic)
                .ph_temperature_options(temperature_options.clone())
                .solver_policy(SolverPolicy::Single(SolverBackend::Native(Solvers::LM)))
                .unwrap()
        };

        for scale in [1.0e-2, 1.0e-6] {
            let target = base_enthalpy * scale;
            let one_shot = match builder(scale)
                .at_total_enthalpy(TotalEnthalpyJoules::new(target).unwrap(), 2_500.0, bounds)
                .solve()
                .expect("one-shot normalized-first P,H point must solve")
            {
                EquilibriumCalculatorOutcome::PhPoint(point) => point,
                other => panic!("expected one-shot P,H point, got {other:?}"),
            };
            let range = match builder(scale)
                .over_enthalpy_range(vec![target], 2_500.0, bounds)
                .unwrap()
                .solve()
                .expect("one-target normalized-first P,H range must solve")
            {
                EquilibriumCalculatorOutcome::PhRange(range) => range,
                other => panic!("expected P,H range, got {other:?}"),
            };
            assert_eq!(range.solution().points().len(), 1);
            assert_eq!(
                range
                    .solution()
                    .report()
                    .small_scale_preconditioned_points(),
                1
            );
            assert_eq!(
                range
                    .solution()
                    .report()
                    .numerical_normalization_recoveries(),
                0
            );
            let range_point = range.solution().points()[0].solution();
            assert!(
                range.solution().points()[0]
                    .report()
                    .used_small_scale_preconditioning()
            );

            let mut prepared = builder(scale)
                .at_total_enthalpy(TotalEnthalpyJoules::new(target).unwrap(), 2_500.0, bounds)
                .prepare_ph_session()
                .expect("prepared P,H session must build");
            let prepared_point = prepared
                .solve_at_total_enthalpy(TotalEnthalpyJoules::new(target).unwrap())
                .expect("prepared P,H point must solve");

            let routes = [
                ("one-shot", one_shot.solution()),
                ("one-target range", range_point),
                ("prepared", prepared_point.solution()),
            ];
            for (name, solution) in routes {
                let equilibrium = solution.equilibrium();
                let validation = equilibrium.accepted_solution().validation();
                let relative_balance = validation.max_abs_element_balance_error / (6.0 * scale);
                assert!(
                    solution.enthalpy_error().abs() <= solution.enthalpy_error_limit_joules(),
                    "{name} scale={scale:e}: enthalpy error={} limit={}",
                    solution.enthalpy_error(),
                    solution.enthalpy_error_limit_joules()
                );
                assert!(
                    validation.residual_l2_norm < 1.0e-6,
                    "{name} scale={scale:e}: residual={}",
                    validation.residual_l2_norm
                );
                assert!(
                    relative_balance < 1.0e-6,
                    "{name} scale={scale:e}: relative balance={relative_balance:e}"
                );
                assert!(
                    (solution.temperature() - 2_500.0).abs() < 1.0e-4,
                    "{name} scale={scale:e}: T={}",
                    solution.temperature()
                );
                assert_eq!(
                    equilibrium.build_report().element_totals(),
                    [4.0 * scale, 2.0 * scale]
                );
                assert!(
                    equilibrium
                        .component_moles()
                        .iter()
                        .all(|moles| moles.is_finite() && *moles >= 0.0)
                );
                println!(
                    "scale={scale:.0e} route={name} T={:.9} K enthalpy_error={:.3e} J residual={:.3e} relative_balance={relative_balance:.3e} normalization={:?}",
                    solution.temperature(),
                    solution.enthalpy_error(),
                    validation.residual_l2_norm,
                    equilibrium
                        .extensive_normalization_recovery()
                        .map(|evidence| &evidence.trigger),
                );
            }
            for component_index in 0..3 {
                let expected = reference.solution().component_moles()[component_index] * scale;
                for (name, solution) in routes {
                    let actual = solution.equilibrium().component_moles()[component_index];
                    let tolerance = 1.0e-10_f64.max(expected.abs() * 1.0e-5);
                    assert!(
                        (actual - expected).abs() <= tolerance,
                        "{name} scale={scale:e}, component={component_index}: {actual:e} vs {expected:e}"
                    );
                }
            }
            for (route_index, (_, solution)) in routes.iter().enumerate().skip(1) {
                assert!(
                    (solution.temperature() - routes[0].1.temperature()).abs() <= 1.0e-5,
                    "route {} temperature differs at scale={scale:e}",
                    route_index
                );
                for (component_index, (actual, expected)) in solution
                    .equilibrium()
                    .component_moles()
                    .iter()
                    .zip(routes[0].1.equilibrium().component_moles())
                    .enumerate()
                {
                    let tolerance = 1.0e-10_f64.max(expected.abs() * 1.0e-7);
                    assert!(
                        (actual - expected).abs() <= tolerance,
                        "route {} component {} differs at scale={scale:e}: {actual:e} vs {expected:e}",
                        route_index,
                        component_index
                    );
                }
            }
        }
    }

    #[test]
    fn explicit_and_from_elements_policies_have_different_universes_when_explicit_is_restricted() {
        let repository = ThermoData::try_default_repository()
            .expect("bundled repository must load for automatic universe selection");
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let candidate_policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into()])
            .with_temperature_range(300.0, 1_200.0)
            .unwrap()
            .with_max_candidates(3)
            .unwrap();
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
            .select_inventory(&inventory, candidate_policy.clone())
            .expect("automatic candidate selection must succeed");
        assert!(
            selection
                .selected()
                .iter()
                .any(|candidate| candidate.record_key() == "H2O")
        );
        let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::ideal_gas(
                PhaseId::new(Some("gas".into())),
                selection
                    .selected()
                    .iter()
                    .map(|candidate| candidate.record_key().to_string())
                    .collect(),
            ),
        ]);

        let automatic = match EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy,
                phase_plan,
            })
            .element_inventory(inventory.clone())
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("automatic universe must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected an automatic P,T point, got {other:?}"),
        };
        let automatic_phase_data = automatic
            .resolved()
            .phase_data()
            .values()
            .next()
            .expect("automatic phase data should be present");
        for component in automatic.resolved().phase_specs()[0].components() {
            assert_eq!(
                automatic_phase_data
                    .get_search_result(component, WhatIsFound::Thermo)
                    .expect("candidate-selected component must retain thermo provenance")
                    .library(),
                "NASA_gas",
                "FromElements must resolve the exact library selected and pinned by candidate policy"
            );
        }
        let explicit = match EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2"])
            .expect("restricted explicit phase must validate")
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("restricted explicit universe must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected an explicit P,T point, got {other:?}"),
        };

        let automatic_components = automatic.resolved().phase_specs()[0].components();
        let explicit_components = explicit.resolved().phase_specs()[0].components();
        assert!(
            automatic_components
                .iter()
                .any(|component| component == "H2O")
        );
        assert_eq!(explicit_components, ["H2", "O2"]);
        assert_ne!(automatic_components, explicit_components);
        let water_index = automatic_components
            .iter()
            .position(|component| component == "H2O")
            .expect("automatic universe must retain H2O");
        assert!(automatic.solution().component_moles()[water_index] > 0.0);
        assert_eq!(explicit.solution().component_moles().len(), 2);
    }

    #[test]
    fn explicit_and_from_elements_policies_match_when_the_resolved_universe_matches() {
        let repository = ThermoData::try_default_repository()
            .expect("bundled repository must load for automatic universe selection");
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let candidate_policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into()])
            .with_temperature_range(300.0, 1_200.0)
            .unwrap()
            .with_max_candidates(3)
            .unwrap();
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&repository))
            .select_inventory(&inventory, candidate_policy.clone())
            .expect("automatic candidate selection must succeed");
        let selected_components = selection
            .selected()
            .iter()
            .map(|candidate| candidate.record_key().to_string())
            .collect::<Vec<_>>();
        let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::ideal_gas(
                PhaseId::new(Some("gas".into())),
                selected_components.clone(),
            ),
        ]);

        let automatic = match EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy,
                phase_plan,
            })
            .element_inventory(inventory.clone())
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("automatic universe must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected an automatic P,T point, got {other:?}"),
        };
        let explicit = match EquilibriumCalculator::builder()
            .ideal_gas_phase("gas", selected_components)
            .expect("matching explicit phase must validate")
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect("matching explicit universe must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected an explicit P,T point, got {other:?}"),
        };

        assert_eq!(
            automatic.resolved().phase_specs(),
            explicit.resolved().phase_specs()
        );
        assert_eq!(
            automatic.solution().build_report().element_totals(),
            explicit.solution().build_report().element_totals()
        );
        assert_eq!(
            automatic.solution().component_moles().len(),
            explicit.solution().component_moles().len()
        );
        for (automatic_moles, explicit_moles) in automatic
            .solution()
            .component_moles()
            .iter()
            .zip(explicit.solution().component_moles())
        {
            assert!((automatic_moles - explicit_moles).abs() < 1.0e-8);
        }
        assert!(
            (automatic.solution().conditions().temperature()
                - explicit.solution().conditions().temperature())
            .abs()
                < 1.0e-10
        );
    }

    #[test]
    fn injected_repository_explicit_and_from_elements_routes_match_end_to_end() {
        let bundled = ThermoData::try_default_repository()
            .expect("bundled NASA records provide the small deterministic fixture");
        let substances = ["H2", "H2O", "O2"];
        let bundled_gas = bundled
            .LibThermoData
            .get("NASA_gas")
            .expect("bundled NASA gas library must exist");
        let fixture_records = substances
            .iter()
            .map(|name| {
                (
                    (*name).to_string(),
                    bundled_gas
                        .get(*name)
                        .unwrap_or_else(|| panic!("bundled NASA gas record missing: {name}"))
                        .clone(),
                )
            })
            .collect::<HashMap<_, _>>();
        let fixture_repository = Arc::new(ThermoRepository::from_parts(
            substances
                .iter()
                .map(|name| ("NASA_gas".into(), (*name).into()))
                .collect(),
            HashMap::from([("NASA_gas".into(), fixture_records)]),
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
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("fixture inventory must validate");
        let candidate_policy = EquilibriumCandidatePolicy::default()
            .with_allowed_libraries(vec!["NASA_gas".into()])
            .with_temperature_range(300.0, 1_200.0)
            .unwrap()
            .with_max_candidates(3)
            .unwrap();
        let selection = EquilibriumCandidateSelector::new(Arc::clone(&fixture_repository))
            .select_inventory(&inventory, candidate_policy.clone())
            .expect("fixture discovery must succeed");
        let selected_components = selection
            .selected()
            .iter()
            .map(|candidate| candidate.record_key().to_string())
            .collect::<Vec<_>>();
        assert_eq!(selected_components, ["H2", "H2O", "O2"]);
        assert!(!selection.is_truncated());

        let phase_id = PhaseId::new(Some("gas".into()));
        let phase_spec = PhaseSpec::ideal_gas(phase_id.clone(), selected_components.clone())
            .expect("fixture phase must validate");
        let layout = MultiphaseEquilibriumLayout::new(vec![phase_spec])
            .expect("fixture layout must validate");
        let seed = MultiphaseInitialComposition::from_dense(&layout, vec![1.0, 1.0, 0.5])
            .expect("same explicit feasible seed must validate");
        let phase_plan = EquilibriumCandidatePhasePlan::new(vec![
            EquilibriumCandidatePhaseAssignment::ideal_gas(phase_id, selected_components.clone()),
        ]);

        let automatic = match EquilibriumCalculator::builder()
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy,
                phase_plan,
            })
            .element_inventory(inventory.clone())
            .element_numerical_seed(seed.clone())
            .with_repository(Arc::clone(&fixture_repository))
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .production_cascade()
            .solve()
            .expect("injected FromElements route must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected injected automatic P,T point, got {other:?}"),
        };
        let explicit = match EquilibriumCalculator::builder()
            .ideal_gas_phase("gas", selected_components)
            .expect("matching explicit phase must validate")
            .element_inventory(inventory)
            .element_numerical_seed(seed)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .with_repository(fixture_repository)
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .production_cascade()
            .solve()
            .expect("injected explicit route must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected injected explicit P,T point, got {other:?}"),
        };

        assert_eq!(
            automatic.resolved().phase_specs(),
            explicit.resolved().phase_specs()
        );
        for resolved in [automatic.resolved(), explicit.resolved()] {
            let phase_data = resolved
                .phase_data()
                .values()
                .next()
                .expect("single injected phase data must be present");
            for component in ["H2", "H2O", "O2"] {
                let source = phase_data
                    .get_search_result(component, WhatIsFound::Thermo)
                    .expect("each component must resolve from the fixture");
                assert_eq!(source.library(), "NASA_gas");
                assert_eq!(source.record_key(), component);
            }
        }
        assert!(
            automatic
                .solution()
                .build_report()
                .candidate_selection()
                .is_some()
        );
        assert!(
            explicit
                .solution()
                .build_report()
                .candidate_selection()
                .is_none()
        );
        for solution in [automatic.solution(), explicit.solution()] {
            let validation = solution.accepted_solution().validation();
            assert!(validation.residual_l2_norm.is_finite());
            assert!(validation.residual_l2_norm < 1.0e-6);
            assert!(validation.max_abs_element_balance_error / 4.0 < 1.0e-7);
            assert!(
                solution
                    .component_moles()
                    .iter()
                    .all(|moles| moles.is_finite() && *moles >= 0.0)
            );
        }
        assert_eq!(
            automatic.solution().build_report().element_totals(),
            explicit.solution().build_report().element_totals()
        );
        assert_eq!(
            automatic.solution().component_moles().len(),
            explicit.solution().component_moles().len()
        );
        for (automatic_moles, explicit_moles) in automatic
            .solution()
            .component_moles()
            .iter()
            .zip(explicit.solution().component_moles())
        {
            assert!((automatic_moles - explicit_moles).abs() < 1.0e-10);
        }
        assert!(
            (automatic.solution().conditions().temperature()
                - explicit.solution().conditions().temperature())
            .abs()
                < 1.0e-12
        );
    }

    #[test]
    fn facade_lookup_policy_uses_repository_order_and_component_pins_win() {
        let repository =
            ThermoData::try_default_repository().expect("bundled offline repository must load");
        let source_library = |builder: EquilibriumCalculatorBuilder, substance: &str| {
            let resolved = builder
                .with_repository(Arc::clone(&repository))
                .offline_only()
                .resolve_system()
                .expect("lookup policy should resolve H2O");
            let data = resolved
                .phase_data()
                .values()
                .next()
                .expect("single declared phase lookup data should be present");
            data.get_search_result(substance, WhatIsFound::Thermo)
                .expect("thermochemistry result should be present")
                .library()
                .to_string()
        };
        let h2o_phase = || {
            EquilibriumCalculator::builder()
                .single_ideal_gas(["H2O"])
                .expect("H2O gas phase should validate")
        };

        let default_source = source_library(h2o_phase(), "H2O");
        assert_eq!(default_source, "NASA_gas");

        let configured_priority = source_library(
            h2o_phase().prefer_libraries(["NASA_gas", "nuig_thermo"]),
            "H2O",
        );
        assert_eq!(configured_priority, "NASA_gas");
        let alias_priority = source_library(
            h2o_phase().prefer_libraries(["Cantera_nasa_base_gas"]),
            "H2O",
        );
        assert_eq!(
            alias_priority, "NASA_gas",
            "explicit lookup aliases must resolve to the canonical catalog source"
        );

        let overlap = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2O"])
            .unwrap()
            .prefer_libraries(["NASA_gas"])
            .permit_libraries(["Cantera_nasa_base_gas", "nuig_thermo"])
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .resolve_system()
            .expect("overlapping lookup lists should still resolve");
        let overlap_data = overlap.phase_data().values().next().unwrap();
        let overlap_result = overlap_data
            .get_search_result("H2O", WhatIsFound::Thermo)
            .unwrap();
        assert_eq!(overlap_result.library(), "NASA_gas");
        assert_eq!(
            overlap_result.priority_type(),
            LibraryPriority::Priority,
            "overlapping sources remain in the primary list"
        );

        let fallback = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2O"])
            .unwrap()
            .prefer_libraries(["NASA_cond"])
            .permit_libraries(["NASA_gas"])
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .resolve_system()
            .expect("permitted sources should fill missing phase-compatible properties");
        let fallback_result = fallback
            .phase_data()
            .values()
            .next()
            .unwrap()
            .get_search_result("H2O", WhatIsFound::Thermo)
            .unwrap();
        assert_eq!(fallback_result.library(), "NASA_gas");
        assert_eq!(fallback_result.priority_type(), LibraryPriority::Permitted);

        let pinned = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2O"])
            .unwrap()
            .prefer_libraries(["nuig_thermo"])
            .component_library_instructions([("H2O".to_string(), "NASA_gas".to_string())])
            .with_repository(Arc::clone(&repository))
            .offline_only()
            .resolve_system()
            .expect("explicit component pin should resolve");
        let pinned_data = pinned.phase_data().values().next().unwrap();
        assert_eq!(
            pinned_data
                .get_search_result("H2O", WhatIsFound::Thermo)
                .unwrap()
                .library(),
            "NASA_gas",
            "component-specific source pin should override library priorities"
        );

        let missing_pin = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2O"])
            .unwrap()
            .permit_libraries(["NASA_gas"])
            .component_library_instructions([("H2O".to_string(), "NASA_cond".to_string())])
            .with_repository(repository)
            .offline_only()
            .resolve_system();
        assert!(
            missing_pin.is_err(),
            "a missing or phase-incompatible hard pin must not fall through to NASA_gas"
        );
    }

    #[test]
    fn from_elements_rejects_general_lookup_settings_instead_of_ignoring_them() {
        let from_elements = || {
            EquilibriumCalculator::builder()
                .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                    candidate_policy: EquilibriumCandidatePolicy::default(),
                    phase_plan: EquilibriumCandidatePhasePlan::new(Vec::new()),
                })
                .element_inventory(
                    ElementInventory::from_amounts([("H", 2.0)])
                        .expect("element inventory must validate"),
                )
                .offline_only()
                .pressure_pa(PRESSURE_PA)
                .reference_pressure_pa(REFERENCE_PRESSURE_PA)
                .at_temperature(1_200.0)
        };
        let cases = [
            (
                "preferred libraries",
                from_elements().prefer_libraries(["NASA_gas"]),
            ),
            (
                "permitted libraries",
                from_elements().permit_libraries(["NASA_gas"]),
            ),
            (
                "component pin",
                from_elements().component_library_instructions([("H2".into(), "NASA_gas".into())]),
            ),
            (
                "NIST fallback",
                from_elements().with_exact_state_nist_fallback(),
            ),
        ];
        for (setting, builder) in cases {
            let error = builder
                .resolve_system()
                .expect_err("FromElements must not silently ignore general lookup policy");
            assert!(
                matches!(
                    error,
                    EquilibriumCalculatorError::LookupPolicyNotApplicableToElementDiscovery
                ),
                "unexpected error for {setting}: {error}"
            );
        }
    }

    #[test]
    fn from_elements_policy_rejects_a_second_explicit_species_declaration() {
        let policy = EquilibriumCandidatePolicy::default();
        let phase_plan = EquilibriumCandidatePhasePlan::new(Vec::new());
        let error = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2"])
            .expect("phase declaration must validate")
            .species_universe_policy(EquilibriumSpeciesUniversePolicy::FromElements {
                candidate_policy: policy,
                phase_plan,
            })
            .element_inventory(
                ElementInventory::from_amounts([("H", 2.0)])
                    .expect("element inventory must validate"),
            )
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve()
            .expect_err("mixed universe declarations must be rejected");
        assert!(matches!(
            error,
            EquilibriumCalculatorError::ConflictingSpeciesUniverseDeclarations
        ));
    }

    #[test]
    fn facade_keeps_element_inventory_preparation_failures_out_of_solve_errors() {
        let inventory = ElementInventory::from_amounts([("C", 1.0), ("H", 2.0)])
            .expect("element inventory must validate");
        let result = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2"])
            .expect("phase declaration must validate")
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(1_200.0)
            .solve();

        assert!(matches!(
            result,
            Err(EquilibriumCalculatorError::Preparation(
                ReactionExtentError::Preparation(_)
            ))
        ));
    }

    #[test]
    fn calculator_error_types_keep_selection_preparation_and_solve_boundaries() {
        let selection = EquilibriumCalculatorError::from(CandidateSelectionError::UnknownLibrary(
            "missing".into(),
        ));
        assert!(matches!(
            selection,
            EquilibriumCalculatorError::CandidateSelection(_)
        ));

        let preparation = EquilibriumCalculatorError::from(PhRangeError::InvalidProblem(
            ReactionExtentError::Preparation(
                crate::Thermodynamics::ChemEquilibrium::equilibrium_nonlinear::
                    EquilibriumPreparationError::EmptySpeciesUniverse,
            ),
        ));
        assert!(matches!(
            preparation,
            EquilibriumCalculatorError::Preparation(ReactionExtentError::Preparation(_))
        ));

        let solve = EquilibriumCalculatorError::from(ReactionExtentError::InvalidCandidate {
            field: "candidate",
            message: "nonlinear candidate rejected".into(),
        });
        assert!(matches!(solve, EquilibriumCalculatorError::Solve(_)));
    }

    #[test]
    fn facade_element_inventory_pt_point_builds_canonical_bridge_once() {
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let result = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .expect("phase declaration must validate")
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_temperature(2_500.0)
            .instrumentation(EquilibriumInstrumentationMode::Enabled)
            .solve()
            .expect("element-defined P,T point must solve");

        let EquilibriumCalculatorOutcome::PtPoint(point) = result else {
            panic!("expected element-defined P,T point");
        };
        assert_eq!(
            point
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            1,
            "elemental P,T point must reuse the seed-producing canonical bridge"
        );
        assert!(
            point
                .solution()
                .accepted_solution()
                .validation()
                .max_abs_element_balance_error
                < 1.0e-7
        );
    }

    #[test]
    fn prepared_pt_session_reuses_rst_graph_across_sequential_points() {
        let mut session = gas_point_builder()
            .at_temperature(2_400.0)
            .preset(EquilibriumCalculatorPreset::Timed)
            .prepare_pt_session()
            .expect("prepared P,T session must build");
        assert!(session.rst_graph_prepared());
        assert!(session.preparation_timing().enabled());

        let first = session
            .solve_at_temperature(2_400.0)
            .expect("first prepared P,T point must solve");
        let second = session
            .solve_at_temperature(2_500.0)
            .expect("second prepared P,T point must solve");

        assert!((first.solution().conditions().temperature() - 2_400.0).abs() < 1.0e-9);
        assert!((second.solution().conditions().temperature() - 2_500.0).abs() < 1.0e-9);
        assert!(second.solution().timing_report().enabled());
    }

    #[test]
    fn prepared_ph_session_reuses_monolithic_formulation_across_targets() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(reference.resolved())
            .expect("resolved gas phase must provide P,H thermochemistry");
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .expect("reference enthalpy must evaluate");

        let mut session = gas_point_builder()
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::Monolithic)
            .preset(EquilibriumCalculatorPreset::Timed)
            .prepare_ph_session()
            .expect("prepared monolithic P,H session must build");
        assert!(session.rst_graph_prepared());
        assert!(session.preparation_timing().enabled());
        assert!(session.preparation_timing().rst_preparation() > std::time::Duration::ZERO);

        assert!(
            session
                .solve_at_total_enthalpy(
                    TotalEnthalpyJoules::new(target_enthalpy + 1.0e12).unwrap(),
                )
                .is_err(),
            "an unreachable prepared target must not publish a point"
        );
        let first = session
            .solve_at_total_enthalpy(TotalEnthalpyJoules::new(target_enthalpy).unwrap())
            .expect("first prepared P,H point must solve");
        let second = session
            .solve_at_total_enthalpy(TotalEnthalpyJoules::new(target_enthalpy + 1_000.0).unwrap())
            .expect("second prepared P,H point must solve");

        for (point, expected_target) in [
            (&first, target_enthalpy),
            (&second, target_enthalpy + 1_000.0),
        ] {
            assert_eq!(point.solution().target_enthalpy(), expected_target);
            assert!(
                point.solution().enthalpy_error().abs()
                    <= point.solution().enthalpy_error_limit_joules()
            );
            assert!(point.solution().temperature().is_finite());
            assert!(point.facade_timing().enabled());
        }
        assert_eq!(first.solution().report().fixed_formulation_builds(), 0);
        assert_eq!(second.solution().report().fixed_formulation_builds(), 0);
        assert_eq!(first.solution().report().fixed_formulation_reuses(), 1);
        assert_eq!(second.solution().report().fixed_formulation_reuses(), 1);
        assert!(
            first
                .solution()
                .report()
                .timing()
                .prepared_problem_retarget()
                > std::time::Duration::ZERO
        );
        assert!(
            second
                .solution()
                .report()
                .timing()
                .prepared_problem_retarget()
                > std::time::Duration::ZERO
        );
        assert!(
            first.solution().report().timing().request_validation() > std::time::Duration::ZERO
        );
        assert!(
            second.solution().report().timing().request_validation() > std::time::Duration::ZERO
        );
        assert!(first.solution().report().timing().initial_enthalpy_reused());
        assert!(
            !second
                .solution()
                .report()
                .timing()
                .initial_enthalpy_reused()
        );
        assert!(!first.solution().report().timing().gibbs_snapshot_reused());
        assert!(second.solution().report().timing().gibbs_snapshot_reused());
    }

    #[test]
    fn ph_point_range_and_prepared_entry_paths_preserve_the_same_physical_result() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T state must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(reference.resolved())
            .expect("reference state must provide thermochemistry");
        let target = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .expect("reference total enthalpy must evaluate");
        let bounds = TemperatureBounds::new(2_100.0, 2_900.0).unwrap();
        let target_value = TotalEnthalpyJoules::new(target).unwrap();

        let one_shot = match gas_point_builder()
            .at_total_enthalpy(target_value, 2_500.0, bounds)
            .ph_solve_mode(PhSolveMode::Monolithic)
            .solve()
            .expect("one-shot P,H point must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected one-shot P,H point, got {other:?}"),
        };
        let range = match gas_point_builder()
            .over_enthalpy_range(vec![target], 2_500.0, bounds)
            .expect("single-target enthalpy range must validate")
            .ph_solve_mode(PhSolveMode::Monolithic)
            .solve()
            .expect("single-point P,H range must solve")
        {
            EquilibriumCalculatorOutcome::PhRange(range) => range,
            other => panic!("expected P,H range, got {other:?}"),
        };
        assert_eq!(range.solution().points().len(), 1);
        let range_point = range.solution().points()[0].solution();

        let mut prepared = gas_point_builder()
            .at_total_enthalpy(target_value, 2_500.0, bounds)
            .ph_solve_mode(PhSolveMode::Monolithic)
            .prepare_ph_session()
            .expect("prepared P,H session must build");
        let prepared_point = prepared
            .solve_at_total_enthalpy(target_value)
            .expect("prepared P,H target must solve");

        let solutions = [one_shot.solution(), range_point, prepared_point.solution()];
        let route_names = ["one-shot", "single-point range", "prepared session"];
        let baseline = solutions[0];
        let baseline_moles = baseline.equilibrium().component_moles();
        let baseline_validation = baseline.equilibrium().accepted_solution().validation();
        for (route_index, solution) in solutions.iter().enumerate() {
            let equilibrium = solution.equilibrium();
            let validation = equilibrium.accepted_solution().validation();
            let max_mole_delta = equilibrium
                .component_moles()
                .iter()
                .zip(baseline_moles.iter())
                .map(|(actual, expected)| (actual - expected).abs())
                .fold(0.0_f64, f64::max);
            assert!(solution.temperature().is_finite());
            assert!(solution.enthalpy_error().abs() <= solution.enthalpy_error_limit_joules());
            assert!(validation.residual_l2_norm.is_finite());
            assert!(validation.residual_l2_norm < 1.0e-6);
            assert!(validation.max_abs_element_balance_error < 1.0e-7);
            assert_eq!(equilibrium.component_moles().len(), baseline_moles.len());
            assert!(
                (solution.temperature() - baseline.temperature()).abs() <= 1.0e-5,
                "route {route_index} temperature differs: {} vs {}",
                solution.temperature(),
                baseline.temperature()
            );
            for (component, (actual, expected)) in equilibrium
                .component_moles()
                .iter()
                .zip(baseline_moles.iter())
                .enumerate()
            {
                let tolerance = 1.0e-10_f64.max(expected.abs() * 1.0e-7);
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "route {route_index}, component {component}: {actual} vs {expected}"
                );
            }
            assert!(
                (validation.max_abs_element_balance_error
                    - baseline_validation.max_abs_element_balance_error)
                    .abs()
                    <= 1.0e-7
            );
            assert_eq!(solution.target_enthalpy(), target);
            println!(
                "P,H route={} T={:.9} K enthalpy_error={:.3e} J residual={:.3e} max_balance={:.3e} max_mole_delta={:.3e}",
                route_names[route_index],
                solution.temperature(),
                solution.enthalpy_error(),
                validation.residual_l2_norm,
                validation.max_abs_element_balance_error,
                max_mole_delta,
            );
        }
    }

    #[test]
    fn prepared_ph_element_inventory_session_preserves_acceptance() {
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(reference.resolved())
            .expect("resolved gas phase must provide P,H thermochemistry");
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .expect("reference enthalpy must evaluate");

        let mut session = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::Monolithic)
            .preset(EquilibriumCalculatorPreset::Timed)
            .prepare_ph_session()
            .expect("prepared elemental P,H session must build");
        assert!(session.rst_graph_prepared());

        let first = session
            .solve_at_total_enthalpy(TotalEnthalpyJoules::new(target_enthalpy).unwrap())
            .expect("first prepared elemental P,H point must solve");
        let second = session
            .solve_at_total_enthalpy(TotalEnthalpyJoules::new(target_enthalpy + 1_000.0).unwrap())
            .expect("second prepared elemental P,H point must solve");

        for point in [&first, &second] {
            assert!(
                point.solution().enthalpy_error().abs()
                    <= point.solution().enthalpy_error_limit_joules()
            );
            assert!(
                point
                    .solution()
                    .equilibrium()
                    .accepted_solution()
                    .validation()
                    .max_abs_element_balance_error
                    < 1.0e-7
            );
        }
        assert_eq!(first.solution().report().fixed_formulation_builds(), 0);
        assert_eq!(second.solution().report().fixed_formulation_builds(), 0);
        assert_eq!(second.solution().report().fixed_formulation_reuses(), 1);
    }

    #[test]
    fn facade_accepts_element_inventory_for_pt_temperature_range() {
        let inventory = ElementInventory::from_amounts([("H", 4.0), ("O", 2.0)])
            .expect("element inventory must validate");
        let result = EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .unwrap()
            .element_inventory(inventory)
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .over_temperature_range(vec![2_400.0, 2_500.0, 2_600.0])
            .unwrap()
            .instrumentation(EquilibriumInstrumentationMode::Enabled)
            .solve()
            .expect("element-defined P,T range must solve");

        let EquilibriumCalculatorOutcome::PtRange(range) = result else {
            panic!("expected element-defined P,T range");
        };
        assert_eq!(range.solution().points().len(), 3);
        assert!(range.instrumentation_report().enabled());
        assert_eq!(
            range
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            1,
            "elemental P,T range must build the canonical bridge once"
        );
        println!(
            "ElementInventory range optimization P,T bridge_builds={} points={} formulation_builds={} formulation_reuses={}",
            range
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            range.solution().points().len(),
            range.solution().report().formulation_builds(),
            range.solution().report().formulation_reuses(),
        );
        let balance_errors = range
            .solution()
            .points()
            .iter()
            .map(|point| {
                point
                    .solution()
                    .accepted_solution()
                    .validation()
                    .max_abs_element_balance_error
            })
            .collect::<Vec<_>>();
        let inventory_scale = 4.0_f64;
        assert!(
            balance_errors
                .iter()
                .all(|error| *error / inventory_scale < 1.0e-7),
            "unexpected range conservation residuals: {balance_errors:?}"
        );
        for point in range.solution().points() {
            assert_eq!(
                point.solution().build_report().input_kind(),
                PhaseEquilibriumInputKind::ElementInventory
            );
            assert_eq!(point.solution().build_report().element_labels(), ["H", "O"]);
            assert_eq!(point.solution().build_report().element_totals(), [4.0, 2.0]);
        }
        assert!(
            range.solution().points()[1]
                .report()
                .used_continuation_seed()
        );
    }

    #[test]
    fn facade_rejects_temperature_postprocessing_for_a_non_range_mode() {
        let policy = TemperaturePostprocessingPolicy::default();
        let error = gas_point_builder()
            .at_temperature(2_500.0)
            .temperature_postprocessing(policy)
            .solve()
            .expect_err("point solve must not silently ignore a range postprocessor");
        assert!(matches!(
            error,
            EquilibriumCalculatorError::PostprocessingRequiresPtRange
        ));
    }

    #[test]
    fn facade_returns_postprocessed_pt_range_without_mutating_raw_points() {
        let policy = TemperaturePostprocessingPolicy {
            grid: TemperatureResamplingGrid::Uniform { points: 5 },
            ..TemperaturePostprocessingPolicy::default()
        };
        let range = match gas_point_builder()
            .over_temperature_range(vec![2_300.0, 2_500.0, 2_700.0])
            .expect("temperature grid must validate")
            .temperature_postprocessing(policy)
            .solve()
            .expect("facade P,T range must solve")
        {
            EquilibriumCalculatorOutcome::PtRange(range) => range,
            other => panic!("expected P,T range, got {other:?}"),
        };
        assert_eq!(range.solution().points().len(), 3);
        let postprocessed = range
            .postprocessing()
            .expect("requested postprocessing must be retained with the outcome");
        assert_eq!(postprocessed.raw.point_count(), 3);
        assert_eq!(
            postprocessed
                .resampled
                .as_ref()
                .expect("uniform policy must produce a separate resampled series")
                .point_count(),
            5
        );
    }

    #[test]
    fn facade_presets_change_observation_only() {
        let silent = match gas_point_builder()
            .preset(EquilibriumCalculatorPreset::Silent)
            .at_temperature(2_500.0)
            .solve()
            .expect("silent preset must preserve the solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected P,T point, got {other:?}"),
        };
        assert!(!silent.solution().timing_report().enabled());
        assert!(!silent.facade_timing().enabled());
        assert!(!silent.instrumentation_report().enabled());

        let timed = match gas_point_builder()
            .preset(EquilibriumCalculatorPreset::Timed)
            .at_temperature(2_500.0)
            .solve()
            .expect("timed preset must preserve the solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected P,T point, got {other:?}"),
        };
        assert!(timed.solution().timing_report().enabled());
        assert!(timed.facade_timing().enabled());
        assert_eq!(
            silent.solution().component_moles().len(),
            timed.solution().component_moles().len()
        );
    }

    #[test]
    fn facade_attaches_opt_in_instrumentation_to_a_ph_outcome() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry =
            ResolvedThermochemistry::from_resolved_system(reference.resolved()).unwrap();
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .unwrap();

        let point = match gas_point_builder()
            .at_total_enthalpy(
                TotalEnthalpyJoules::new(target_enthalpy).unwrap(),
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .ph_solve_mode(PhSolveMode::Monolithic)
            .timing(EquilibriumTimingMode::Enabled)
            .instrumentation(EquilibriumInstrumentationMode::Enabled)
            .solve()
            .expect("instrumented P,H facade point must solve")
        {
            EquilibriumCalculatorOutcome::PhPoint(point) => point,
            other => panic!("expected P,H point, got {other:?}"),
        };

        assert!(point.instrumentation_report().enabled());
        assert!(
            point
                .instrumentation_report()
                .counters()
                .candidate_snapshot_evaluations()
                > 0
        );
        assert!(point.facade_timing().enabled());
        assert!(point.facade_timing().facade_resolution() > std::time::Duration::ZERO);
        assert!(point.facade_timing().thermochemistry_preparation() > std::time::Duration::ZERO);
        assert!(point.facade_timing().result_assembly() > std::time::Duration::ZERO);
        assert!(point.solution().report().inner_timing().enabled());
        assert!(
            point
                .solution()
                .report()
                .inner_timing()
                .ph_formulation_preparation()
                > std::time::Duration::ZERO
        );
    }

    #[test]
    fn facade_ph_monolithic_range_reuses_prepared_formulation_without_changing_acceptance() {
        let reference = match gas_point_builder()
            .at_temperature(2_500.0)
            .solve()
            .expect("reference P,T point must solve")
        {
            EquilibriumCalculatorOutcome::PtPoint(point) => point,
            other => panic!("expected reference P,T point, got {other:?}"),
        };
        let thermochemistry = ResolvedThermochemistry::from_resolved_system(reference.resolved())
            .expect("resolved gas phase must provide P,H thermochemistry");
        let target_enthalpy = thermochemistry
            .enthalpy_model()
            .evaluate_total(reference.solution().component_moles(), 2_500.0)
            .expect("reference enthalpy must evaluate");

        let range = match gas_point_builder()
            .over_enthalpy_range(
                vec![
                    target_enthalpy,
                    target_enthalpy + 1_000.0,
                    target_enthalpy + 2_000.0,
                ],
                2_500.0,
                TemperatureBounds::new(2_100.0, 2_900.0).unwrap(),
            )
            .unwrap()
            .ph_solve_mode(PhSolveMode::Monolithic)
            .timing(EquilibriumTimingMode::Enabled)
            .instrumentation(EquilibriumInstrumentationMode::Enabled)
            .solve()
            .expect("monolithic P,H range must solve")
        {
            EquilibriumCalculatorOutcome::PhRange(range) => range,
            other => panic!("expected P,H range, got {other:?}"),
        };

        assert_eq!(range.solution().points().len(), 3);
        assert_eq!(range.solution().report().formulation_builds(), 1);
        assert_eq!(range.solution().report().continuation_points(), 2);
        assert!(range.solution().report().formulation_reuses() >= 2);
        assert!(range.instrumentation_report().enabled());
        assert_eq!(
            range
                .instrumentation_report()
                .counters()
                .phase_equilibrium_builds(),
            1,
            "monolithic P,H range must build the canonical bridge once"
        );
        for (point, expected_target) in range.solution().points().iter().zip([
            target_enthalpy,
            target_enthalpy + 1_000.0,
            target_enthalpy + 2_000.0,
        ]) {
            assert_eq!(point.solution().target_enthalpy(), expected_target);
            assert!(
                point.solution().enthalpy_error().abs()
                    <= point.solution().enthalpy_error_limit_joules()
            );
            assert!(point.solution().temperature().is_finite());
        }
    }

    #[test]
    fn facade_accepts_phase_qualified_inventory_without_dense_order() {
        let phase = PhaseId::new(None);
        let outcome = gas_point_builder_without_inventory()
            .initial_phase_moles([
                (PhaseComponentId::new(phase.clone(), "O2"), 0.05),
                (PhaseComponentId::new(phase, "H2"), 0.1),
            ])
            .at_temperature(2_500.0)
            .solve()
            .expect("phase-qualified inventory must solve");
        let EquilibriumCalculatorOutcome::PtPoint(point) = outcome else {
            panic!("expected P,T point");
        };
        assert_eq!(point.solution().component_moles().len(), 3);
        assert!(
            point
                .solution()
                .component_moles()
                .iter()
                .all(|mole| mole.is_finite())
        );
    }

    fn gas_point_builder_without_inventory() -> EquilibriumCalculatorBuilder {
        EquilibriumCalculator::builder()
            .single_ideal_gas(["H2", "O2", "H2O"])
            .expect("small gas phase declaration must validate")
            .prefer_libraries(["NASA_gas"])
            .offline_only()
            .pressure_pa(PRESSURE_PA)
            .reference_pressure_pa(REFERENCE_PRESSURE_PA)
            .production_cascade()
    }
}
