use super::super::solid_state_kinetics_IVP::SolidStateIvpSolverOptions;
use super::super::solid_state_kinetics_IVP::{IVPSolution, KineticModelIVP, KineticModelNames};

use super::kinetic_methods::{ConversionGridBuilder, ExperimentData, KineticDataView};
use super::one_experiment_dataset::TGADomainError;
use crate::Kinetics::experimental_kinetics::experiment_series_main::{
    ExperimentMeta, ExperimentThermalMode,
};
use RustedSciThe::numerical::StiffAPI::StiffSolverKind;

pub fn solution_to_experiment(sol: IVPSolution, heating_rate: f64, id: &str) -> ExperimentData {
    ExperimentData {
        meta: ExperimentMeta {
            identity: uuid::Uuid::new_v4().to_string(),
            id: id.to_string(),
            heating_rate: Some(heating_rate),
            isothermal_temperature: None,
            thermal_mode: ExperimentThermalMode::NonIsothermal,
            comment: None,
            acquisition: Default::default(),
        },

        time: sol.time,
        temperature: sol.temperature,
        conversion: sol.conversion,
        conversion_rate: sol.conversion_rate,

        mass: None,
        mass_rate: None,
    }
}

pub fn simulate_tga_dataset(
    model: KineticModelNames,
    e: f64,
    a: f64,
    t0: f64,
    betas: &[f64],
    t_end: f64,
    solvertype: StiffSolverKind,
    params: Vec<f64>,
    id: &str,
) -> Result<KineticDataView, TGADomainError> {
    let mut experiments = Vec::with_capacity(betas.len());

    for &beta in betas {
        let mut ivp = KineticModelIVP::new(solvertype);
        let step = (t_end / 2000.0).max(1e-4).min(1.0);
        let max_steps = 10_000;
        let max_newton_iterations = 500;
        let mut options = SolidStateIvpSolverOptions {
            max_step: step,
            rtol: 1e-3,
            atol: 1e-3,
            max_steps: (solvertype != StiffSolverKind::Lsode2).then_some(max_steps),
            max_newton_iterations,
            newton_tolerance: 1e-3,
            ..SolidStateIvpSolverOptions::default()
        };
        options.telemetry = RustedSciThe::numerical::SolverTelemetryMode::Off;
        ivp.set_solver_options(options);

        let map_ivp_error = |stage: &str, error: String| {
            TGADomainError::InvalidOperation(format!("solid-state IVP {stage} failed: {error}"))
        };
        ivp.set_model(model, params.clone())
            .map_err(|error| map_ivp_error("model configuration", error))?;
        ivp.set_arrhenius(e, a)
            .map_err(|error| map_ivp_error("Arrhenius configuration", error))?;
        ivp.set_heating_program(t0, beta)
            .map_err(|error| map_ivp_error("heating-program configuration", error))?;
        ivp.set_time(t_end)
            .map_err(|error| map_ivp_error("time configuration", error))?;
        ivp.solve().map_err(|error| map_ivp_error("solve", error))?;

        let sol: IVPSolution = ivp
            .get_solution()
            .map_err(|error| map_ivp_error("postprocessing", error))?;

        let exp = solution_to_experiment(sol, beta, id);
        println!("problem for beta = {} solved", beta);
        experiments.push(exp);
    }

    Ok(KineticDataView { experiments })
}

#[test]
fn test_conversion_grid_build() {
    fn synthetic_experiment(id: &str, beta: f64) -> ExperimentData {
        let mut time = Vec::with_capacity(101);
        let mut temperature = Vec::with_capacity(101);
        let mut conversion = Vec::with_capacity(101);
        let mut conversion_rate = Vec::with_capacity(101);

        for i in 0..=100 {
            let t = i as f64;
            time.push(t);
            temperature.push(420.0 + beta * t);
            conversion.push(i as f64 / 100.0);
            conversion_rate.push(0.01);
        }

        ExperimentData {
            meta: ExperimentMeta {
                identity: uuid::Uuid::new_v4().to_string(),
                id: id.to_string(),
                heating_rate: Some(beta),
                isothermal_temperature: None,
                thermal_mode: ExperimentThermalMode::NonIsothermal,
                comment: None,
                acquisition: Default::default(),
            },
            time,
            temperature,
            conversion,
            conversion_rate,
            mass: None,
            mass_rate: None,
        }
    }

    let data = KineticDataView {
        experiments: vec![
            synthetic_experiment("exp_a", 0.5),
            synthetic_experiment("exp_b", 1.0),
            synthetic_experiment("exp_c", 2.0),
        ],
    };

    let grid = ConversionGridBuilder::new()
        .eta_range(0.05, 0.95)
        .segments(80)
        .build_nonisothermal(&data)
        .unwrap();

    assert_eq!(grid.temperature.nrows(), 3);
    assert_eq!(grid.eta.len(), 80);

    assert!(grid.temperature[[0, 10]] > 300.0);
}

#[test]
fn test_kas_activation_energy() {
    use super::kinetic_methods::integral_isoconversion::IntegralIsoconversionalSolver;
    use std::time::Instant;
    let true_e = 50_000.0;
    let now = Instant::now();
    let data = simulate_tga_dataset(
        KineticModelNames::F1,
        true_e,
        1e6,
        300.0,
        &[2.0, 5.0, 10.0, 20.0],
        50.0,
        StiffSolverKind::Bdf,
        vec![],
        "",
    )
    .unwrap();
    println!("tga simulated {:?}", now.elapsed());
    let grid = ConversionGridBuilder::new()
        .segments(80)
        .build_nonisothermal(&data)
        .unwrap();

    let solver = IntegralIsoconversionalSolver::kas();
    grid.report();
    let result = solver.solve(&grid).unwrap();
    result.pretty_print_and_assert(0.05, 0.95, 1000, Some(0.99));
}

/*
#[test]
fn test_kissinger_method() {

    let true_e = 100_000.0;

    let data = simulate_tga_dataset(
        KineticModel::F1,
        true_e,
        1e13,
        300.0,
        &[2.0, 5.0, 10.0, 20.0],
        2000.0,
    ).unwrap();

    let grid = ConversionGridBuilder::new()
        .segments(200)
        .build(&data)
        .unwrap();

    let res = kissinger_from_grid(&grid).unwrap();

    assert!((res.ea - true_e).abs() < 5000.0);
}

#[test]
fn test_cka_model_detection() {

    let data = simulate_tga_dataset(
        KineticModel::F1,
        120_000.0,
        1e13,
        300.0,
        &[10.0],
        2000.0,
    ).unwrap();

    let solver = CombinedKineticAnalysis::default();

    let res = solver.solve_all(&data).unwrap();

    assert!(res[0].regression.r.abs() > 0.99);
}

#[test]
fn test_conversion_monotonicity() {

    let data = simulate_tga_dataset(
        KineticModel::F1,
        100_000.0,
        1e13,
        300.0,
        &[10.0],
        2000.0,
    ).unwrap();

    let exp = &data.experiments[0];

    assert!(exp.conversion
        .windows(2)
        .all(|w| w[0] <= w[1]));
}

 */
