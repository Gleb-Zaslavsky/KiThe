use super::support::{click_menu_entry, empty_app, with_app};
use crate::Kinetics::experimental_kinetics::analysis_results::{
    AnalysisRange, AnalysisResultCatalog, AnalysisResultKind, AnalysisResultRecord,
    AnalysisSourceRef, ArrheniusFitRecord, ArrheniusPoint, CoefficientValue, ParameterSetRecord,
};
use crate::Kinetics::experimental_kinetics::experiment_series_main::TGASeries;
use crate::Kinetics::experimental_kinetics::testing_mod::{
    AdvancedTGAConfig, ExperimentMode, KineticModel,
};
use crate::gui::experimental_kinetics_gui::model::PlotModel;
use egui_kittest::kittest::Queryable;

fn prepare_nonisothermal_app(seed: u64) -> (super::support::StoryState, Vec<String>) {
    let mut app = empty_app();
    let config = AdvancedTGAConfig {
        n_points: 3000,
        dt: 2.0,
        experiment_mode: ExperimentMode::NonIsothermal {
            t0: 300.0,
            heating_rates: vec![2.0, 5.0, 10.0],
        },
        kinetic_model: KineticModel::ArrheniusSingle {
            m0: 100.0,
            k0: 1.0e5,
            e: 65_000.0,
            r: 8.314,
        },
        mass_noise: None,
        temp_noise: None,
        spikes: None,
        seed,
    };
    app.model
        .generate_synthetic_data_from_config(&config)
        .expect("generate non-isothermal coefficient fixtures");
    let ids = app.model.list_of_experiments();
    for id in &ids {
        let frame = app
            .model
            .series
            .get_experiment_by_id(id)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let time_end = frame
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .fold(f64::NEG_INFINITY, f64::max);
        app.model
            .conversion_for_experiment(id.clone(), time_end, "eta")
            .unwrap();
        app.model.derive_deta_dt(id, Some("deta_dt")).unwrap();
    }
    (super::support::StoryState { app, open: true }, ids)
}

fn assert_typed_save_open(
    model: &PlotModel,
    expected_method: &str,
    expected_sources: usize,
) -> AnalysisResultRecord {
    let file = tempfile::NamedTempFile::new().unwrap();
    model.series.to_csv_series(file.path()).unwrap();
    let restored = TGASeries::from_csv_series(file.path()).unwrap();
    assert_eq!(restored.len(), model.series.len());
    let record = restored.analysis_results().records().last().unwrap();
    assert_eq!(record.source_experiments.len(), expected_sources);
    assert!(
        record
            .source_experiments
            .iter()
            .all(|source| !source.experiment_identity.is_empty())
    );
    assert!(
        record
            .source_experiments
            .iter()
            .all(|source| !source.experiment_id_snapshot.is_empty())
    );
    for source in &record.source_experiments {
        let original = model
            .series
            .get_experiment_by_id(&source.experiment_id_snapshot)
            .unwrap();
        let reopened = restored
            .get_experiment_by_id(&source.experiment_id_snapshot)
            .unwrap();
        assert_eq!(original.meta.identity, source.experiment_identity);
        assert_eq!(reopened.meta.identity, source.experiment_identity);
    }
    match &record.kind {
        AnalysisResultKind::ParameterSet(set) => assert_eq!(set.method, expected_method),
        AnalysisResultKind::ArrheniusFit(_) => panic!("unexpected Arrhenius result"),
    }
    record.clone()
}

#[test]
fn coefficients_window_explains_empty_catalog_and_shows_arrhenius_plot_when_available() {
    with_app(empty_app(), |harness| {
        click_menu_entry(harness, "Kinetic Methods", "Coefficients Handling");
        assert!(harness.state().app.kinetic_methods_state.coefficients_open);
        let _empty_state_rect = harness.get_by_label("No explicitly typed rate coefficients with known temperature and supported time units.").rect();

        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_pending_result = Some(AnalysisResultRecord {
            id: "arr-1".into(),
            source_experiment_id: None,
            source_experiment_ids: vec![],
            source_experiments: vec![],
            parent_result_ids: vec!["fit-1".into(), "fit-2".into()],
            kind: AnalysisResultKind::ArrheniusFit(ArrheniusFitRecord {
                parent_fit_ids: vec!["fit-1".into(), "fit-2".into()],
                coefficient_name: "k".into(),
                coefficient_stage: None,
                physical_stage_label: String::new(),
                selected_components: vec![],
                activation_energy_j_per_mol: 80_000.0,
                ln_pre_exponential: Some(1.0e6_f64.ln()),
                pre_exponential_per_second: Some(1.0e6),
                pre_exponential_status: Some(crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusPreExponentialStatus::Representable),
                residual_degrees_of_freedom: Some(0),
                r_squared_log_space: Some(0.999),
                r_squared_status: Some(crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusRSquaredStatus::Defined),
                points: vec![
                    ArrheniusPoint {
                        fit_result_id: "fit-1".into(),
                        experiment_identity: "uuid-e1".into(),
                        experiment_id: "e1".into(),
                        temperature_kelvin: 500.0,
                        rate_per_second: 0.01,
                    },
                    ArrheniusPoint {
                        fit_result_id: "fit-2".into(),
                        experiment_identity: "uuid-e2".into(),
                        experiment_id: "e2".into(),
                        temperature_kelvin: 600.0,
                        rate_per_second: 0.1,
                    },
                ],
            }),
        });
        harness.run();
        let _plot_label_rect = harness
            .get_by_label("Physical stage k: selected rate components versus absolute temperature")
            .rect();
        let _save_button_rect = harness.get_by_label("Save Arrhenius result").rect();

        let pending = harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_pending_result
            .as_mut()
            .unwrap();
        let AnalysisResultKind::ArrheniusFit(fit) = &mut pending.kind else {
            panic!("expected pending Arrhenius record")
        };
        fit.ln_pre_exponential = Some(-800.0);
        fit.pre_exponential_per_second = None;
        fit.pre_exponential_status = Some(
            crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusPreExponentialStatus::Underflow,
        );
        fit.r_squared_log_space = None;
        fit.r_squared_status = Some(
            crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusRSquaredStatus::UndefinedConstantLogRate,
        );
        harness.run();
        assert!(harness
            .query_by_label("Regression curve omitted: A is not representable (Some(Underflow)); ln(A) remains stored.")
            .is_some());
    });
}

#[test]
fn archived_arrhenius_plot_survives_typed_open_and_uses_historical_sources() {
    use crate::Kinetics::experimental_kinetics::analysis_results::fit_arrhenius;

    let mut app = empty_app();
    let gas_constant =
        crate::Kinetics::experimental_kinetics::analysis_results::GAS_CONSTANT_J_PER_MOL_K;
    let mut parent_ids = Vec::new();
    let mut points = Vec::new();
    for (id, temperature) in [("iso-500", 500.0), ("iso-600", 600.0)] {
        let rate = 2.0e7 * (-72_000.0 / (gas_constant * temperature)).exp();
        let fit_id = format!("fit-{id}");
        let source = AnalysisSourceRef {
            experiment_identity: format!("identity-{id}"),
            experiment_id_snapshot: id.to_string(),
        };
        app.model
            .series
            .add_analysis_result(AnalysisResultRecord {
                id: fit_id.clone(),
                source_experiment_id: Some(id.to_string()),
                source_experiment_ids: vec![id.to_string()],
                source_experiments: vec![source],
                parent_result_ids: vec![],
                kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                    method: "Fit Model".into(),
                    model: "FirstOrder".into(),
                    formula: Some("A*exp(-k*t)".into()),
                    solver: Some("LM".into()),
                    x_column: Some("time".into()),
                    y_column: Some("mass".into()),
                    x_unit: Some("s".into()),
                    y_unit: Some("mg".into()),
                    range: Some(AnalysisRange {
                        axis: "time".into(),
                        start: 0.0,
                        end: 100.0,
                    }),
                    excluded_range: None,
                    conditions: vec![CoefficientValue {
                        name: "temperature".into(),
                        role: Some("isothermal temperature".into()),
                        stage: None,
                        value: temperature,
                        unit: "K".into(),
                    }],
                    settings: vec![],
                    diagnostics: vec![("R2".into(), 0.998, "1".into())],
                    coefficients: vec![CoefficientValue {
                        name: "k".into(),
                        role: Some("rate constant".into()),
                        stage: Some("first-order stage".into()),
                        value: rate,
                        unit: "s^-1".into(),
                    }],
                }),
            })
            .unwrap();
        parent_ids.push(fit_id.clone());
        points.push(ArrheniusPoint {
            fit_result_id: fit_id,
            experiment_identity: format!("identity-{id}"),
            experiment_id: id.to_string(),
            temperature_kelvin: temperature,
            rate_per_second: rate,
        });
    }
    let mut fit = fit_arrhenius(parent_ids.clone(), points).unwrap();
    fit.physical_stage_label = "first-order stage".into();
    app.model
        .series
        .add_analysis_result(AnalysisResultRecord {
            id: String::new(),
            source_experiment_id: None,
            source_experiment_ids: vec![],
            source_experiments: vec![],
            parent_result_ids: parent_ids,
            kind: AnalysisResultKind::ArrheniusFit(fit),
        })
        .unwrap();

    let file = tempfile::NamedTempFile::new().unwrap();
    app.model.series.to_csv_series(file.path()).unwrap();
    app.model.series = TGASeries::from_csv_series(file.path()).unwrap();
    let archived_fit = app
        .model
        .series
        .analysis_results()
        .records()
        .iter()
        .find_map(|record| match &record.kind {
            AnalysisResultKind::ArrheniusFit(fit) => Some(fit),
            AnalysisResultKind::ParameterSet(_) => None,
        })
        .unwrap();
    let r_squared = archived_fit.r_squared_log_space.map_or_else(
        || format!("undefined ({:?})", archived_fit.r_squared_status),
        |value| format!("{value:.6} ({:?})", archived_fit.r_squared_status),
    );
    let summary = format!(
        "Sources: iso-500, iso-600 | Physical stage: first-order stage | N=2 | T=[500.000, 600.000] K | R²(log k)={r_squared}"
    );

    with_app(app, |harness| {
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_archive_filter_experiment = "iso-500".into();
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_archive_filter_model = "Arrhenius regression".into();
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_archive_filter_parameter = "Ea".into();
        click_menu_entry(harness, "Kinetic Methods", "Coefficients Handling");
        let arrhenius_row = harness.get_by_label(
            "result-1 | iso-500, iso-600 | Arrhenius regression | ln(k) vs 1/T [first-order stage]",
        );
        arrhenius_row.scroll_to_me();
        harness.run();
        harness
            .get_by_label(
                "result-1 | iso-500, iso-600 | Arrhenius regression | ln(k) vs 1/T [first-order stage]",
            )
            .click();
        harness.run();
        harness
            .get_by_label("Show archived Arrhenius plot")
            .scroll_to_me();
        harness.run();
        harness.get_by_label("Show archived Arrhenius plot").click();
        harness.run();

        assert!(
            harness
                .state()
                .app
                .kinetic_methods_state
                .coefficients_archive_plot_result_id
                .is_some()
        );
        harness
            .get_by_label("Archived Arrhenius plot")
            .scroll_to_me();
        harness.run();
        assert!(harness.query_by_label(&summary).is_some());
        harness.get_by_label("ln(k) vs 1/T").click();
        harness.run();
        assert_eq!(
            harness
                .state()
                .app
                .kinetic_methods_state
                .coefficients_archive_plot_mode,
            crate::gui::experimental_kinetics_gui::controller_methods::ArrheniusPlotMode::LogRateVsInverseTemperature
        );
    });
}

#[test]
fn coefficient_csv_export_uses_file_manager_and_writes_a_spreadsheet_file() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("coefficients.csv");
    let mut app = empty_app();
    app.new_experiment_dialog.test_next_save_file = Some(path.clone());

    with_app(app, |harness| {
        click_menu_entry(harness, "Kinetic Methods", "Coefficients Handling");
        harness
            .get_by_label("Export coefficient table as CSV")
            .click();
        harness.run();
    });

    let exported = std::fs::read_to_string(path).unwrap();
    assert!(exported.starts_with("result_id,source_experiments,source_identities,method,model,"));
}

#[test]
fn coefficients_table_renders_multiple_parameters_and_series_sources() {
    let mut app = empty_app();
    app.model
        .series
        .add_analysis_result(AnalysisResultRecord {
            id: String::new(),
            source_experiment_id: None,
            source_experiment_ids: vec!["beta-1".into(), "beta-2".into()],
            parent_result_ids: vec![],
            source_experiments: vec![],
            kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                method: "Combined kinetic analysis".into(),
                model: "m,n model".into(),
                formula: None,
                solver: Some("grid".into()),
                x_column: None,
                y_column: None,
                x_unit: None,
                y_unit: None,
                range: Some(AnalysisRange {
                    axis: "conversion".into(),
                    start: 0.1,
                    end: 0.8,
                }),
                excluded_range: None,
                conditions: vec![CoefficientValue {
                    name: "temperature".into(),
                    role: Some("isothermal temperature".into()),
                    stage: None,
                    value: 523.15,
                    unit: "K".into(),
                }],
                settings: vec![
                    ("grid".into(), "coarse-to-fine".into()),
                    (
                        "input_columns".into(),
                        "conversion=eta; conversion_rate=deta_dt; temperature=temperature".into(),
                    ),
                ],
                diagnostics: vec![("R2".into(), 0.98, "1".into())],
                coefficients: vec![
                    CoefficientValue {
                        name: "m".into(),
                        role: Some("order".into()),
                        stage: None,
                        value: 0.7,
                        unit: "1".into(),
                    },
                    CoefficientValue {
                        name: "n".into(),
                        role: Some("order".into()),
                        stage: None,
                        value: 1.2,
                        unit: "1".into(),
                    },
                ],
            }),
        })
        .unwrap();
    app.model
        .series
        .add_analysis_result(AnalysisResultRecord {
            id: String::new(),
            source_experiment_id: Some("beta-1".into()),
            source_experiment_ids: vec!["beta-1".into()],
            parent_result_ids: vec![],
            source_experiments: vec![],
            kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                method: "Curve fit".into(),
                model: "TwoExp".into(),
                formula: Some("a*exp(-p*t)+b*exp(-k*t)".into()),
                solver: Some("VarPro".into()),
                x_column: Some("time".into()),
                y_column: Some("mass".into()),
                x_unit: Some("s".into()),
                y_unit: Some("mg".into()),
                range: Some(AnalysisRange {
                    axis: "time".into(),
                    start: 0.0,
                    end: 4.0,
                }),
                excluded_range: None,
                conditions: vec![],
                settings: vec![],
                diagnostics: vec![],
                coefficients: vec![
                    CoefficientValue {
                        name: "p".into(),
                        role: Some("rate constant".into()),
                        stage: Some("component 1".into()),
                        value: 0.1,
                        unit: "s^-1".into(),
                    },
                    CoefficientValue {
                        name: "k".into(),
                        role: Some("rate constant".into()),
                        stage: Some("component 2".into()),
                        value: 0.02,
                        unit: "s^-1".into(),
                    },
                ],
            }),
        })
        .unwrap();
    app.model
        .series
        .add_analysis_result(AnalysisResultRecord {
            id: String::new(),
            source_experiment_id: None,
            source_experiment_ids: vec!["beta-1".into(), "beta-2".into()],
            source_experiments: vec![],
            parent_result_ids: vec![],
            kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                method: "Kissinger".into(),
                model: "Peak-temperature regression".into(),
                formula: Some("ln(beta/T_peak^2) vs 1/T_peak".into()),
                solver: Some("OLS".into()),
                x_column: None,
                y_column: None,
                x_unit: None,
                y_unit: None,
                range: None,
                excluded_range: None,
                conditions: vec![
                    CoefficientValue {
                        name: "heating_rate (beta-1)".into(),
                        role: Some("heating rate".into()),
                        stage: None,
                        value: 2.0,
                        unit: "K/min".into(),
                    },
                    CoefficientValue {
                        name: "T_peak (beta-1)".into(),
                        role: Some("reaction-rate peak temperature".into()),
                        stage: None,
                        value: 510.0,
                        unit: "K".into(),
                    },
                    CoefficientValue {
                        name: "heating_rate (beta-2)".into(),
                        role: Some("heating rate".into()),
                        stage: None,
                        value: 5.0,
                        unit: "K/min".into(),
                    },
                    CoefficientValue {
                        name: "T_peak (beta-2)".into(),
                        role: Some("reaction-rate peak temperature".into()),
                        stage: None,
                        value: 540.0,
                        unit: "K".into(),
                    },
                ],
                settings: vec![],
                diagnostics: vec![],
                coefficients: vec![CoefficientValue {
                    name: "Ea".into(),
                    role: Some("activation energy".into()),
                    stage: None,
                    value: 75_000.0,
                    unit: "J/mol".into(),
                }],
            }),
        })
        .unwrap();
    with_app(app, |harness| {
        click_menu_entry(harness, "Kinetic Methods", "Coefficients Handling");
        harness
            .get_by_label("result-1 | beta-1, beta-2 | Combined kinetic analysis | m,n model")
            .click();
        harness.run();
        let _header = harness
            .get_by_label("Range: conversion: [0.1000, 0.8000]")
            .rect();
        harness
            .get_by_label("result-2 | beta-1 | Curve fit | TwoExp")
            .scroll_to_me();
        harness.run();
        harness
            .get_by_label("result-2 | beta-1 | Curve fit | TwoExp")
            .click();
        harness.run();
        let _formula = harness.get_by_label("a*exp(-p*t)+b*exp(-k*t)").rect();
        let _units_and_axes = harness.get_by_label("X: time (s) · Y: mass (mg)").rect();
        let _conditions = harness
            .get_by_label("Conditions: temperature=5.23150e2 K")
            .rect();
        let _rate_component = harness.get_by_label("component 1").rect();
        let _rate_value = harness.get_by_label("1.0000000e-1").rect();
        let _settings = harness
            .get_by_label("Settings: grid=coarse-to-fine, input_columns=conversion=eta; conversion_rate=deta_dt; temperature=temperature")
            .rect();
        let _inputs = harness
            .get_by_label(
                "Inputs: conversion=eta; conversion_rate=deta_dt; temperature=temperature",
            )
            .rect();
        let _arrhenius_blocker = harness
            .get_by_label(
                "Not available as Arrhenius input: no coefficient is typed as a rate constant.",
            )
            .rect();
        let _diagnostics = harness.get_by_label("Diagnostics: R2=9.800000e-1 1").rect();
        let _m = harness.get_by_label("m").rect();
        let _n = harness.get_by_label("n").rect();
        let kissinger = harness
            .get_by_label("result-3 | beta-1, beta-2 | Kissinger | Peak-temperature regression");
        kissinger.scroll_to_me();
        harness.run();
        harness
            .get_by_label("result-3 | beta-1, beta-2 | Kissinger | Peak-temperature regression")
            .click();
        harness.run();
        let _peak_table = harness.get_by_label("Peak observations").rect();
        let _heating_rate = harness.get_by_label("2.0000 K/min").rect();
        let _peak_temperature = harness.get_by_label("510.0000 K").rect();
    });
}

#[test]
fn arrhenius_selection_uses_an_explicit_rate_component_not_a_dec_exp_model_name() {
    use crate::Kinetics::experimental_kinetics::analysis_results::{
        AnalysisResultRecord, CoefficientValue,
    };

    let ea = 78_000.0;
    let a = 3.0e6;
    let gas_constant =
        crate::Kinetics::experimental_kinetics::analysis_results::GAS_CONSTANT_J_PER_MOL_K;
    let mut app = empty_app();
    for (index, temperature) in [480.0, 560.0, 640.0].into_iter().enumerate() {
        let physical_rate = a * (-ea / (gas_constant * temperature)).exp();
        let (p_rate, k_rate) = if index == 1 {
            (physical_rate * 20.0, physical_rate)
        } else {
            (physical_rate, physical_rate * 20.0)
        };
        app.model
            .series
            .add_analysis_result(AnalysisResultRecord {
                id: String::new(),
                source_experiment_id: Some(format!("two-exp-{index}")),
                source_experiment_ids: vec![format!("two-exp-{index}")],
                source_experiments: vec![],
                parent_result_ids: vec![],
                kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                    method: "Curve fit".into(),
                    model: "TwoExp".into(),
                    formula: Some("a*exp(-p*t)+b*exp(-k*t)".into()),
                    solver: Some("VarPro".into()),
                    x_column: Some("time".into()),
                    y_column: Some("mass".into()),
                    x_unit: Some("Second".into()),
                    y_unit: Some("Milligram".into()),
                    range: Some(AnalysisRange {
                        axis: "time".into(),
                        start: 0.0,
                        end: 10.0,
                    }),
                    excluded_range: None,
                    conditions: vec![CoefficientValue {
                        name: "temperature".into(),
                        role: Some("isothermal temperature".into()),
                        stage: None,
                        value: temperature,
                        unit: "K".into(),
                    }],
                    settings: vec![],
                    diagnostics: vec![("R2".into(), 0.99, "1".into())],
                    coefficients: vec![
                        CoefficientValue {
                            name: "a".into(),
                            role: Some("amplitude".into()),
                            stage: Some("component 1".into()),
                            value: 1.0,
                            unit: "1".into(),
                        },
                        CoefficientValue {
                            name: "p".into(),
                            role: Some("rate constant".into()),
                            stage: Some("component 1".into()),
                            value: p_rate,
                            unit: "s^-1".into(),
                        },
                        CoefficientValue {
                            name: "k".into(),
                            role: Some("rate constant".into()),
                            stage: Some("component 2".into()),
                            value: k_rate,
                            unit: "s^-1".into(),
                        },
                        CoefficientValue {
                            name: "b".into(),
                            role: Some("amplitude".into()),
                            stage: Some("component 2".into()),
                            value: 2.0,
                            unit: "1".into(),
                        },
                        CoefficientValue {
                            name: "custom".into(),
                            role: None,
                            stage: None,
                            value: 12.0,
                            unit: "model-dependent".into(),
                        },
                    ],
                }),
            })
            .unwrap();
    }

    with_app(app, |harness| {
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .coefficients_physical_stage = "slow reaction step".into();
        click_menu_entry(harness, "Kinetic Methods", "Coefficients Handling");
        let _amplitude_header = harness.get_by_label("Amplitude").rect();
        harness
            .get_by_label("Select result-1 · p · component 1")
            .click();
        harness.run();
        harness
            .get_by_label("Select result-2 · p · component 1")
            .click();
        harness.run();
        harness
            .get_by_label("Select result-3 · p · component 1")
            .click();
        harness.run();
        assert!(
            harness
                .query_by_label("Select result-1 · custom · un-staged")
                .is_none()
        );
        harness
            .get_by_label("Select result-2 · k · component 2")
            .click();
        harness.run();
        assert_eq!(
            harness
                .state()
                .app
                .kinetic_methods_state
                .coefficients_selected
                .len(),
            3
        );
        harness
            .get_by_label("Calculate Arrhenius fit")
            .scroll_to_me();
        harness.run();
        harness.get_by_label("Calculate Arrhenius fit").click();
        harness.run();
        let pending = harness
            .state()
            .app
            .kinetic_methods_state
            .coefficients_pending_result
            .as_ref()
            .unwrap();
        let AnalysisResultKind::ArrheniusFit(fit) = &pending.kind else {
            panic!("expected Arrhenius fit")
        };
        assert!((fit.activation_energy_j_per_mol - ea).abs() < 1e-5);
        assert_eq!(fit.parent_fit_ids, ["result-1", "result-2", "result-3"]);
        assert_eq!(fit.physical_stage_label, "slow reaction step");
        assert_eq!(fit.selected_components.len(), 3);
        assert_eq!(fit.selected_components[1].coefficient_name, "k");
        assert_eq!(
            fit.selected_components[1].coefficient_stage.as_deref(),
            Some("component 2")
        );
        let selected_components = fit.selected_components.clone();
        harness.get_by_label("Save Arrhenius result").scroll_to_me();
        harness.run();
        harness.get_by_label("Save Arrhenius result").click();
        harness.run();
        let saved = harness
            .state()
            .app
            .model
            .series
            .analysis_results()
            .records()
            .last()
            .unwrap();
        let AnalysisResultKind::ArrheniusFit(saved_fit) = &saved.kind else {
            panic!("expected saved Arrhenius fit")
        };
        assert_eq!(saved_fit.physical_stage_label, "slow reaction step");
        assert_eq!(saved_fit.selected_components, selected_components);
    });
}

#[test]
fn kissinger_and_sublimation_results_are_explicitly_saved_to_the_series_catalog() {
    let mut app = empty_app();
    let make_result = |method: &str, source: &str, coefficient: &str, value: f64, unit: &str| {
        AnalysisResultRecord {
            id: String::new(),
            source_experiment_id: Some(source.into()),
            source_experiment_ids: vec![source.into()],
            parent_result_ids: vec![],
            source_experiments: vec![],
            kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                method: method.into(),
                model: "kinetic example".into(),
                formula: None,
                solver: Some("OLS".into()),
                x_column: None,
                y_column: None,
                x_unit: None,
                y_unit: None,
                range: Some(AnalysisRange {
                    axis: "conversion".into(),
                    start: 0.1,
                    end: 0.8,
                }),
                excluded_range: None,
                conditions: vec![],
                settings: vec![],
                diagnostics: vec![("R2".into(), 0.99, "1".into())],
                coefficients: vec![CoefficientValue {
                    name: coefficient.into(),
                    role: Some("test coefficient".into()),
                    stage: None,
                    value,
                    unit: unit.into(),
                }],
            }),
        }
    };
    app.kinetic_methods_state.kissinger_open = true;
    app.kinetic_methods_state.kissinger_pending_result = Some(make_result(
        "Kissinger",
        "ramp-series",
        "Ea",
        82_000.0,
        "J/mol",
    ));
    with_app(app, |harness| {
        harness.run();
        harness.get_by_label("Save Kissinger result").click();
        harness.run();
        assert_eq!(
            harness
                .state()
                .app
                .model
                .series
                .analysis_results()
                .records()
                .len(),
            1
        );

        harness.state_mut().app.kinetic_methods_state.kissinger_open = false;
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .sublimation_check_open = true;
        harness
            .state_mut()
            .app
            .kinetic_methods_state
            .sublimation_pending_result = Some(make_result(
            "Sublimation diagnosis",
            "exp-500",
            "k0",
            1.2e5,
            "s^-1",
        ));
        harness.run();
        harness.get_by_label("Save sublimation result").click();
        harness.run();

        let records = harness
            .state()
            .app
            .model
            .series
            .analysis_results()
            .records();
        assert_eq!(records.len(), 2);
        assert!(
            records
                .iter()
                .any(|record| record.source_experiment_id.as_deref() == Some("ramp-series"))
        );
        assert!(
            records
                .iter()
                .any(|record| record.source_experiment_id.as_deref() == Some("exp-500"))
        );
        assert!(harness.state().app.model.series.document_revision() > 0);
    });
}

#[test]
fn combined_calculate_save_open_keeps_generated_coefficients_and_source_identity() {
    let (state, ids) = prepare_nonisothermal_app(811);
    let mut harness = egui_kittest::Harness::builder()
        .with_accessibility_check(false)
        .build_ui_state(
            |ui, state: &mut super::support::StoryState| state.app.show(ui.ctx(), &mut state.open),
            state,
        );
    click_menu_entry(
        &mut harness,
        "Kinetic Methods",
        "Combined Kinetics Analysis",
    );
    harness.get_by_label("Calculate").click();
    harness.run();
    assert!(
        harness
            .state()
            .app
            .kinetic_methods_state
            .combined_status
            .starts_with("Done."),
        "{}",
        harness.state().app.kinetic_methods_state.combined_status
    );
    let pending = harness
        .state()
        .app
        .kinetic_methods_state
        .combined_pending_result
        .as_ref()
        .expect("Calculate should produce a Combined record");
    let AnalysisResultKind::ParameterSet(set) = &pending.kind else {
        panic!("expected parameter set")
    };
    assert_eq!(set.method, "Combined kinetic analysis");
    assert_eq!(
        set.coefficients
            .iter()
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>(),
        ["m", "n", "Ea"]
    );
    assert_eq!(pending.source_experiments.len(), ids.len());
    let setting = |name: &str| {
        set.settings
            .iter()
            .find(|(key, _)| key == name)
            .map(|(_, value)| value.as_str())
            .unwrap_or_else(|| panic!("missing Combined setting {name}"))
    };
    assert_eq!(setting("n_min"), "-2");
    assert_eq!(setting("n_max"), "5");
    assert_eq!(setting("n_steps"), "40");
    assert_eq!(setting("m_min"), "-2");
    assert_eq!(setting("m_max"), "5");
    assert_eq!(setting("m_steps"), "40");
    assert_eq!(setting("refinement_steps"), "10");
    assert!(setting("input_columns").contains("conversion=eta"));
    assert!(setting("input_columns").contains("conversion_rate=deta_dt"));
    assert!(setting("input_columns").contains("temperature=temperature"));
    assert_eq!(set.range.as_ref().unwrap().start, 0.02);
    assert_eq!(set.range.as_ref().unwrap().end, 0.98);
    let expected_settings = set.settings.clone();
    let expected_range = set.range.clone();

    let mut incoming_catalog = AnalysisResultCatalog::default();
    let mut existing_record = pending.clone();
    if let AnalysisResultKind::ParameterSet(existing_set) = &mut existing_record.kind {
        existing_set.method = "Previously merged result".into();
    }
    incoming_catalog.insert(existing_record).unwrap();
    harness
        .state_mut()
        .app
        .model
        .series
        .merge_analysis_results_from(&incoming_catalog)
        .unwrap();

    harness.get_by_label("Save result to series").click();
    harness.run();
    assert!(harness.query_by_label("Save result to series").is_none());
    assert_eq!(
        harness
            .state()
            .app
            .model
            .series
            .analysis_results()
            .records()
            .len(),
        2
    );
    let restored = assert_typed_save_open(
        &harness.state().app.model,
        "Combined kinetic analysis",
        ids.len(),
    );
    let AnalysisResultKind::ParameterSet(restored_set) = restored.kind else {
        panic!("expected restored Combined parameters");
    };
    assert_eq!(restored_set.settings, expected_settings);
    assert_eq!(restored_set.range, expected_range);
}

#[test]
fn kissinger_calculate_save_open_keeps_actual_ea_and_source_identity() {
    let (state, ids) = prepare_nonisothermal_app(812);
    let mut harness = egui_kittest::Harness::builder()
        .with_accessibility_check(false)
        .build_ui_state(
            |ui, state: &mut super::support::StoryState| state.app.show(ui.ctx(), &mut state.open),
            state,
        );
    click_menu_entry(&mut harness, "Kinetic Methods", "Kissinger");
    harness.get_by_label("Calculate").click();
    harness.run();
    let state = &harness.state().app.kinetic_methods_state;
    assert!(
        state.kissinger_status.starts_with("Done."),
        "{}",
        state.kissinger_status
    );
    let pending = state
        .kissinger_pending_result
        .as_ref()
        .expect("Calculate should produce a Kissinger record");
    let AnalysisResultKind::ParameterSet(set) = &pending.kind else {
        panic!("expected parameter set")
    };
    assert_eq!(set.method, "Kissinger");
    assert_eq!(
        set.coefficients
            .iter()
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>(),
        ["Ea"]
    );
    assert_eq!(pending.source_experiments.len(), ids.len());
    let beta_and_peak_conditions = &set.conditions;
    assert_eq!(beta_and_peak_conditions.len(), ids.len() * 2);
    for id in &ids {
        assert!(beta_and_peak_conditions.iter().any(|condition| {
            condition.name == format!("heating_rate ({id})")
                && condition.role.as_deref() == Some("heating rate")
                && condition.unit == "K/min"
        }));
        assert!(beta_and_peak_conditions.iter().any(|condition| {
            condition.name == format!("T_peak ({id})")
                && condition.role.as_deref() == Some("reaction-rate peak temperature")
                && condition.unit == "K"
                && condition.value.is_finite()
        }));
    }
    let expected_conditions = beta_and_peak_conditions.clone();
    harness.get_by_label("Save Kissinger result").click();
    harness.run();
    assert!(harness.query_by_label("Save Kissinger result").is_none());
    assert!(
        harness
            .state()
            .app
            .kinetic_methods_state
            .kissinger_pending_result
            .is_none()
    );
    let restored = assert_typed_save_open(&harness.state().app.model, "Kissinger", ids.len());
    let AnalysisResultKind::ParameterSet(restored_set) = restored.kind else {
        panic!("expected restored Kissinger parameters");
    };
    assert_eq!(restored_set.conditions, expected_conditions);
}

#[test]
fn sublimation_calculate_save_open_keeps_actual_fit_range_and_source_identity() {
    let (mut state, ids) = prepare_nonisothermal_app(813);
    let id = ids[0].clone();
    state.app.model.set_x(&id, "eta").unwrap();
    state.app.model.set_y(&id, "deta_dt").unwrap();
    state.app.model.create_points_for_curve(&id).unwrap();
    state.app.model.select_curve(0);
    let mut harness = egui_kittest::Harness::builder()
        .with_accessibility_check(false)
        .build_ui_state(
            |ui, state: &mut super::support::StoryState| state.app.show(ui.ctx(), &mut state.open),
            state,
        );
    click_menu_entry(&mut harness, "Kinetic Methods", "Is this a sublimation?");
    harness.get_by_label("Calculate").click();
    harness.run();
    let state = &harness.state().app.kinetic_methods_state;
    assert!(
        state.sublimation_status.starts_with("Fit complete."),
        "{}",
        state.sublimation_status
    );
    assert!(state.sublimation_pending_rates.is_some());
    let pending = state
        .sublimation_pending_result
        .as_ref()
        .expect("Calculate should produce a Sublimation record");
    let AnalysisResultKind::ParameterSet(set) = &pending.kind else {
        panic!("expected parameter set")
    };
    assert_eq!(set.method, "Sublimation diagnosis");
    assert_eq!(
        set.coefficients
            .iter()
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>(),
        ["Ea", "k0"]
    );
    assert_eq!(pending.source_experiments.len(), 1);
    assert_eq!(pending.source_experiments[0].experiment_id_snapshot, id);
    assert!(set.range.is_some());

    let before_publish = harness
        .state()
        .app
        .model
        .series
        .get_experiment_by_id(&id)
        .unwrap()
        .dataset
        .frame
        .clone()
        .collect()
        .unwrap();
    assert!(before_publish.column("fitted_sublim_rate").is_err());
    harness
        .state_mut()
        .app
        .kinetic_methods_state
        .sublimation_output_column = "mass".into();
    harness.run();
    harness.get_by_label("Publish fitted rate column").click();
    harness.run();
    assert!(
        harness
            .state()
            .app
            .kinetic_methods_state
            .sublimation_status
            .starts_with("Error:")
    );
    assert!(
        harness
            .state()
            .app
            .kinetic_methods_state
            .sublimation_pending_result
            .is_some()
    );
    assert!(
        harness
            .state()
            .app
            .model
            .series
            .get_experiment_by_id(&id)
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap()
            .column("fitted_sublim_rate")
            .is_err()
    );

    harness
        .state_mut()
        .app
        .kinetic_methods_state
        .sublimation_output_column = "fitted_rate_interval_a".into();
    harness.run();
    harness.get_by_label("Publish fitted rate column").click();
    harness.run();
    let experiment = harness
        .state()
        .app
        .model
        .series
        .get_experiment_by_id(&id)
        .unwrap();
    assert!(
        experiment
            .dataset
            .schema
            .columns
            .contains_key("fitted_rate_interval_a")
    );
    assert_eq!(
        harness
            .state()
            .app
            .model
            .plots
            .iter()
            .filter(|plot| { plot.experiment_id == id && plot.y_name == "fitted_rate_interval_a" })
            .count(),
        1
    );

    harness.get_by_label("Save sublimation result").click();
    harness.run();
    assert!(harness.query_by_label("Save sublimation result").is_none());
    assert!(
        harness
            .state()
            .app
            .kinetic_methods_state
            .sublimation_pending_result
            .is_none()
    );
    assert_typed_save_open(&harness.state().app.model, "Sublimation diagnosis", 1);
}
