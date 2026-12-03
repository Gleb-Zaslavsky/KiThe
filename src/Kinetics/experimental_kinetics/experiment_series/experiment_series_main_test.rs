#[cfg(test)]
mod tests {
    use crate::Kinetics::experimental_kinetics::exp_engine_api::{
        GoldenPipelineConfig, SavGolConfig, SplineConfig,
    };
    use crate::Kinetics::experimental_kinetics::experiment_series_main::*;
    use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::*;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADataset;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::*;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset_test::tests::{
        ds_from_csv, make_csv,
    };
    use crate::Kinetics::experimental_kinetics::testing_mod::*;
    use polars::prelude::*;

    #[test]
    fn single_experiment_typed_csv_roundtrips_stable_identity() {
        let csv = make_csv(20, 91);
        let dataset = ds_from_csv(&csv).bind_time("time", Unit::Second).unwrap();
        let experiment = TGAExperiment::new(dataset).with_id("identity-roundtrip");
        let expected_identity = experiment.meta.identity().to_string();

        let full = tempfile::NamedTempFile::new().unwrap();
        experiment.to_csv_with_units(full.path()).unwrap();
        let restored = TGAExperiment::from_csv_with_units(full.path()).unwrap();
        assert_eq!(restored.meta.identity(), expected_identity);

        let selected = tempfile::NamedTempFile::new().unwrap();
        experiment
            .to_csv_with_units_selected(selected.path(), &["time", "mass"])
            .unwrap();
        let restored_selected = TGAExperiment::from_csv_universal(selected.path()).unwrap();
        assert_eq!(restored_selected.meta.identity(), expected_identity);
    }

    #[test]
    fn continuation_sources_and_time_shift_survive_typed_series_roundtrip() {
        let first_csv = make_csv(20, 1901);
        let continuation_csv = make_csv(20, 1902);
        let first_source = first_csv.path().display().to_string();
        let continuation_source = continuation_csv.path().display().to_string();
        let first = ds_from_csv(&first_csv);
        let continuation = ds_from_csv(&continuation_csv);
        let combined = first.append_continuation(&continuation).unwrap();

        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(combined).with_id("continued-run"))
            .unwrap();
        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        let dataset = &restored
            .get_experiment_by_id("continued-run")
            .unwrap()
            .dataset;

        let measured_sources = dataset
            .data_lineage()
            .contributions
            .iter()
            .filter_map(|contribution| match &contribution.source {
                crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Measured {
                    artifact_id: Some(path),
                } => Some((path.as_str(), &contribution.row_ranges)),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(measured_sources.len(), 2);
        assert_eq!(measured_sources[0].0, first_source);
        assert_eq!(measured_sources[1].0, continuation_source);
        assert_eq!(measured_sources[0].1[0].first, 0);
        assert_eq!(measured_sources[0].1[0].last, 19);
        assert_eq!(measured_sources[1].1[0].first, 20);
        assert_eq!(measured_sources[1].1[0].last, 39);

        let append_record = dataset
            .history_of_operations
            .vector_of_operations
            .iter()
            .find(|operation| operation.operation_name == "append_continuation")
            .expect("continuation operation is serialized");
        assert!(append_record.description.contains("time shift"));
        assert_eq!(dataset.frame.clone().collect().unwrap().height(), 40);
    }

    #[test]
    fn failed_multi_column_lsq_does_not_commit_partial_changes_to_series() {
        let csv = make_csv(80, 783);
        let mut ds = ds_from_csv(&csv);
        let mut df = ds.frame.clone().collect().unwrap();
        let mut temperature: Vec<f64> = df
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        temperature[35] = f64::NAN;
        df.with_column(Series::new("temperature".into(), temperature).into())
            .unwrap();
        ds.frame = df.lazy();

        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds).with_id("atomic"))
            .unwrap();
        let before = series.get_experiment_by_id("atomic").unwrap();
        let before_frame = before.dataset.frame.clone().collect().unwrap();
        let before_columns = before.dataset.schema.columns.clone();
        let before_schema_bindings = (
            before.dataset.schema.time.clone(),
            before.dataset.schema.temperature.clone(),
            before.dataset.schema.mass.clone(),
            before.dataset.schema.alpha.clone(),
            before.dataset.schema.eta.clone(),
        );
        let before_provenance = before_columns
            .iter()
            .map(|(name, meta)| (name.clone(), format!("{:?}", meta.provenance)))
            .collect::<std::collections::HashMap<_, _>>();
        let before_history = before.dataset.history_of_operations.feed_lines();
        let before_changed_columns = before.dataset.history_of_operations.columns_has_changed();
        let before_undo_depth = before.dataset.undo_depth();
        let before_series_len = series.len();

        let result = series.lsq_spline_resample_columns_as(
            "atomic",
            "time",
            "time_lsq",
            &["mass", "temperature"],
            &[Some("mass_lsq"), Some("temperature_lsq")],
            40,
            3,
            10,
            RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
        );

        assert!(result.is_err());
        let after = series.get_experiment_by_id("atomic").unwrap();
        let after_frame = after.dataset.frame.clone().collect().unwrap();
        assert_eq!(after_frame, before_frame);
        assert_eq!(after.dataset.schema.columns.len(), before_columns.len());
        assert_eq!(after.dataset.schema.time, before_schema_bindings.0);
        assert_eq!(after.dataset.schema.temperature, before_schema_bindings.1);
        assert_eq!(after.dataset.schema.mass, before_schema_bindings.2);
        assert_eq!(after.dataset.schema.alpha, before_schema_bindings.3);
        assert_eq!(after.dataset.schema.eta, before_schema_bindings.4);
        let after_provenance = after
            .dataset
            .schema
            .columns
            .iter()
            .map(|(name, meta)| (name.clone(), format!("{:?}", meta.provenance)))
            .collect::<std::collections::HashMap<_, _>>();
        assert_eq!(after_provenance, before_provenance);
        assert_eq!(
            after.dataset.history_of_operations.feed_lines(),
            before_history
        );
        assert_eq!(
            after.dataset.history_of_operations.columns_has_changed(),
            before_changed_columns
        );
        assert_eq!(after.dataset.undo_depth(), before_undo_depth);
        assert_eq!(series.len(), before_series_len);
        assert!(!after.dataset.schema.columns.contains_key("mass_lsq"));
        assert!(!after.dataset.schema.columns.contains_key("temperature_lsq"));
        assert!(!after.dataset.schema.columns.contains_key("time_lsq"));
    }
    #[test]
    fn golden_pipeline_experiment() {
        let cfg = VirtualTGAConfig {
            n_points: 5000,
            dt: 1.0,
            temperature: 400.0,
            temp_noise: NoiseModel { sigma: 2.0 },
            m0: 100.0,
            k: 1e-3,
            mass_noise: NoiseModel { sigma: 0.5 },
            spikes: Some(SpikeModel {
                probability: 0.002,
                amplitude: 20.0,
            }),
            seed: 42,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let txt = virtual_tga.write_txt().unwrap();

        let csv = tempfile::NamedTempFile::new().unwrap();
        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();

        let ds = ds_from_csv(&csv);

        let exp = TGAExperiment::new(ds)
            .with_heating_rate(10.0)
            .with_comment("synthetic noisy test");

        let exp = exp // <TGADataset as Clone>::clone(&exp)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::MilliVolt)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap()
            .calibrate_mass(1.0, 0.1, "mass")
            .unwrap()
            .trim_edges(50, 0)
            .unwrap()
            .celsius_to_kelvin()
            .unwrap()
            .seconds_to_hours()
            .unwrap()
            .hampel_filter("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            .sg_filter_column("mass", 11, 3, 0, 1.0)
            .unwrap()
            .rolling_mean("mass", 9)
            .unwrap()
            .trim_null_edges()
            .unwrap()
            .dimensionless_mass(0.0, 10.0, "alpha")
            .unwrap()
            .derive_mass_rate("dalpha_dt")
            .unwrap()
            .trim_null_edges()
            .unwrap();

        let df = exp.dataset.frame.collect().unwrap();

        assert!(df.height() > 1000);
        for col in df.columns() {
            assert_eq!(col.null_count(), 0);
        }
    }

    #[test]
    fn experiment_wrapper_mean_functions() {
        let csv = make_csv(1000, 456);
        let ds = ds_from_csv(&csv);
        let exp = TGAExperiment::new(ds);
        let _ = exp.mean_on_interval("mass", "time", 5.0, 10.0).unwrap();
        let _ = exp
            .mean_on_interval_on_own_range("mass", 5.0, 10.0)
            .unwrap();
        let _ = exp.mean_on_column("mass").unwrap();
    }

    #[test]
    fn series_wrapper_mean_functions() {
        let csv = make_csv(500, 789);
        let ds = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds.clone()).with_id("a"))
            .unwrap();
        let _ = series
            .mean_on_interval("a", "mass", "time", 0.0, 100.0)
            .unwrap();
        let _ = series
            .mean_on_interval_on_own_range("a", "mass", 0.0, 100.0)
            .unwrap();
        let _ = series.mean_on_column("a", "mass").unwrap();
    }

    #[test]
    fn undo_last_via_series_restores_renamed_column() {
        let csv = make_csv(400, 790);
        let ds = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series.push(TGAExperiment::new(ds).with_id("a")).unwrap();

        series
            .rename_column("a", "temperature", "temperature_renamed")
            .unwrap();
        assert!(
            series
                .get_experiment_by_id("a")
                .unwrap()
                .dataset
                .schema
                .columns
                .contains_key("temperature_renamed")
        );

        series.undo_last("a").unwrap();
        let exp = series.get_experiment_by_id("a").unwrap();
        assert!(exp.dataset.schema.columns.contains_key("temperature"));
        assert!(
            !exp.dataset
                .schema
                .columns
                .contains_key("temperature_renamed")
        );
        assert!(
            exp.dataset
                .history_of_operations
                .feed_text()
                .contains("undo_last")
        );
    }

    #[test]
    fn series_mutation_rejects_duplicate_id_without_corrupting_index() {
        let csv = make_csv(80, 793);
        let ds = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds.clone()).with_id("first"))
            .unwrap();
        series
            .push(TGAExperiment::new(ds).with_id("second"))
            .unwrap();
        let original_comment = series
            .get_experiment_by_id("first")
            .unwrap()
            .meta
            .comment
            .clone();

        let err = series.try_mutate_by_id("first", |exp| {
            exp.meta.comment = Some("partial mutation".to_string());
            exp.meta.id = "second".to_string();
            Ok(())
        });
        assert!(matches!(err, Err(TGADomainError::DuplicateExperimentId(id)) if id == "second"));
        assert_eq!(
            series.get_experiment_by_id("first").unwrap().meta.id,
            "first"
        );
        assert_eq!(
            series.get_experiment_by_id("second").unwrap().meta.id,
            "second"
        );
        assert_eq!(
            series.get_experiment_by_id("first").unwrap().meta.comment,
            original_comment
        );
    }

    #[test]
    fn series_index_stays_consistent_after_push_rename_and_removal() {
        let csv = make_csv(20, 795);
        let ds = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds.clone()).with_id("first"))
            .unwrap();
        series
            .push(TGAExperiment::new(ds).with_id("second"))
            .unwrap();

        assert_eq!(series.index_by_id("first").unwrap(), 0);
        assert_eq!(series.index_by_id("second").unwrap(), 1);

        series.set_experiment_id(1, "renamed").unwrap();
        assert!(matches!(
            series.index_by_id("second"),
            Err(TGADomainError::ExperimentNotFound(_))
        ));
        assert_eq!(series.index_by_id("renamed").unwrap(), 1);

        series.remove_experiment_by_id("first").unwrap();
        assert_eq!(series.index_by_id("renamed").unwrap(), 0);
        assert_eq!(series.get_experiment(0).unwrap().meta.id, "renamed");

        series.drop_experiment(0).unwrap();
        assert!(series.is_empty());
        assert!(matches!(
            series.index_by_id("renamed"),
            Err(TGADomainError::ExperimentNotFound(_))
        ));
    }

    #[test]
    fn failed_try_mutate_by_id_discards_all_candidate_changes() {
        let csv = make_csv(24, 794);
        let ds = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds).with_id("atomic"))
            .unwrap();
        let original_comment = series
            .get_experiment_by_id("atomic")
            .unwrap()
            .meta
            .comment
            .clone();
        let original_history = series
            .get_experiment_by_id("atomic")
            .unwrap()
            .dataset
            .history_of_operations
            .vector_of_operations
            .len();

        let result = series.try_mutate_by_id("atomic", |exp| {
            exp.meta.comment = Some("must not commit".to_string());
            exp.dataset.frame = exp
                .dataset
                .frame
                .clone()
                .with_columns([lit(1.0).alias("partial_column")]);
            Err::<(), TGADomainError>(TGADomainError::InvalidOperation("injected failure".into()))
        });

        assert!(matches!(result, Err(TGADomainError::InvalidOperation(_))));
        let unchanged = series.get_experiment_by_id("atomic").unwrap();
        assert_eq!(unchanged.meta.comment, original_comment);
        assert_eq!(
            unchanged
                .dataset
                .history_of_operations
                .vector_of_operations
                .len(),
            original_history
        );
        assert!(
            unchanged
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .column("partial_column")
                .is_err()
        );
    }

    #[test]
    fn series_bindings_update_in_place_and_keep_undo_history() {
        let csv = make_csv(24, 796);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds_from_csv(&csv)).with_id("binding"))
            .unwrap();
        let initial_history_len = series
            .get_experiment_by_id("binding")
            .unwrap()
            .dataset
            .history_of_operations
            .vector_of_operations
            .len();

        series.bind_time("binding", "time", Unit::Second).unwrap();
        series
            .bind_temperature("binding", "temperature", Unit::Celsius)
            .unwrap();
        series
            .bind_mass("binding", "mass", Unit::Milligram)
            .unwrap();
        series
            .bind_column("binding", ColumnRole::Time, "time", Unit::Second)
            .unwrap();

        let dataset = &series.get_experiment_by_id("binding").unwrap().dataset;
        assert_eq!(dataset.schema.time.as_deref(), Some("time"));
        assert_eq!(dataset.schema.temperature.as_deref(), Some("temperature"));
        assert_eq!(dataset.schema.mass.as_deref(), Some("mass"));
        assert_eq!(dataset.undo_depth(), 4);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            initial_history_len + 4
        );
        assert_eq!(
            dataset
                .history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .operation_name,
            "bind_column"
        );
    }

    #[test]
    fn failed_in_place_binding_leaves_dataset_state_unchanged() {
        let csv = make_csv(24, 797);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds_from_csv(&csv)).with_id("binding"))
            .unwrap();

        let before = series.get_experiment_by_id("binding").unwrap();
        let old_time = before.dataset.schema.time.clone();
        let old_history_len = before
            .dataset
            .history_of_operations
            .vector_of_operations
            .len();
        let old_undo_depth = before.dataset.undo_depth();

        let result = series.bind_time("binding", "time", Unit::Milligram);

        assert!(matches!(
            result,
            Err(TGADomainError::InvalidUnitForBinding { .. })
        ));
        let after = series.get_experiment_by_id("binding").unwrap();
        assert_eq!(after.dataset.schema.time, old_time);
        assert_eq!(
            after
                .dataset
                .history_of_operations
                .vector_of_operations
                .len(),
            old_history_len
        );
        assert_eq!(after.dataset.undo_depth(), old_undo_depth);
        assert_eq!(after.dataset.schema.columns["time"].unit, Unit::Second);
    }

    #[test]
    fn in_place_series_transforms_preserve_results_history_and_undo() {
        let csv = make_csv(24, 798);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(ds_from_csv(&csv)).with_id("ops"))
            .unwrap();

        let initial = series
            .get_experiment_by_id("ops")
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        let initial_height = initial.height();
        let initial_mass = initial
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .get(0)
            .unwrap();

        series.scale_column("ops", "mass", 2.0).unwrap();
        let scaled = series
            .get_experiment_by_id("ops")
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap();
        assert!(
            (scaled
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .get(0)
                .unwrap()
                - initial_mass * 2.0)
                .abs()
                < 1e-12
        );
        assert!(
            series
                .get_experiment_by_id("ops")
                .unwrap()
                .dataset
                .can_undo()
        );
        series.undo_last("ops").unwrap();

        series.filter_rows("ops", col("time").lt(lit(0.5))).unwrap();
        let filtered_height = series
            .get_experiment_by_id("ops")
            .unwrap()
            .dataset
            .frame
            .clone()
            .collect()
            .unwrap()
            .height();
        assert!(filtered_height > 0 && filtered_height < initial_height);
        series.undo_last("ops").unwrap();
        assert_eq!(
            series
                .get_experiment_by_id("ops")
                .unwrap()
                .dataset
                .frame
                .clone()
                .collect()
                .unwrap()
                .height(),
            initial_height
        );
    }

    fn golden_cfg(save_to_new_experiment: bool, del_old_experiment: bool) -> GoldenPipelineConfig {
        GoldenPipelineConfig {
            k: 1.0,
            b: 0.0,
            time_cut_before: None,
            time_cut_after: None,
            sav_gol_config: SavGolConfig {
                window_size: 11,
                poly_degree: 3,
                deriv: 0,
                delta: 1.0,
            },
            averaging_time: 1.0,
            isothermal_temperature: None,
            spline_config: SplineConfig {
                n_points: 300,
                n_internal_points: 200,
                degree: 3,
            },
            save_to_new_experiment,
            del_old_experiment,
        }
    }

    #[test]
    fn isothermal_golden_pipeline_accepts_dataset_without_temperature_column() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut csv = String::from("time,mass\n");
        for index in 0..1200 {
            let time = index as f64;
            let mass = 100.0 * (-0.0002 * time).exp();
            csv.push_str(&format!("{time:.1},{mass:.8}\n"));
        }
        std::fs::write(file.path(), csv).unwrap();

        let dataset = TGADataset::from_csv_raw(file.path())
            .unwrap()
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap();
        let experiment = TGAExperiment::new(dataset.clone())
            .with_id("isothermal_without_sensor")
            .with_isothermal_temperature(523.15);
        let mut config = golden_cfg(false, false);
        config.spline_config.n_points = 250;
        config.spline_config.n_internal_points = 1000;

        let missing_mode = TGAExperiment::new(dataset.clone())
            .with_id("missing_thermal_metadata")
            .apply_golden_pipeline(config.clone());
        assert!(matches!(
            missing_mode,
            Err(TGADomainError::TemperatureNotBound)
        ));

        let (processed, _) = experiment.apply_golden_pipeline(config).unwrap();
        let columns = processed.dataset.list_of_columns();
        assert!(columns.iter().any(|column| column == "dalpha_dt"));
        assert!(columns.iter().any(|column| column == "deta_dt"));
        assert!(!columns.iter().any(|column| column == "dT/dt"));
        assert!(processed.dataset.schema.temperature.is_none());
        assert_eq!(
            processed.meta.resolved_thermal_mode(),
            ExperimentThermalMode::Isothermal
        );
    }

    #[test]
    fn golden_pipeline_trims_only_its_resampled_columns() {
        let csv = make_csv(1200, 555010);
        let mut dataset = ds_from_csv(&csv);
        let mut frame = dataset.frame.clone().collect().unwrap();
        let unrelated = (0..frame.height())
            .map(|row| (row >= 500).then_some(row as f64))
            .collect::<Vec<_>>();
        frame
            .with_column(Series::new("unrelated".into(), unrelated).into())
            .unwrap();
        dataset.frame = frame.lazy();

        let mut config = golden_cfg(false, false);
        config.isothermal_temperature = Some(523.15);
        config.spline_config.n_points = 250;
        config.spline_config.n_internal_points = 1000;

        let (processed, _) = dataset
            .apply_golden_pipeline(config)
            .expect("an unrelated column's null prefix must not drive pipeline trimming");
        let result = processed.frame.collect().unwrap();

        assert!(result.height() > 0);
        assert!(result.column("unrelated").unwrap().null_count() > 0);
        assert!(result.column("time_splined").unwrap().null_count() == 0);
    }

    #[test]
    fn isothermal_golden_pipeline_preserves_measured_temperature_without_dT_dt() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut csv = String::from("time,temperature,mass\n");
        for index in 0..1200 {
            let time = index as f64;
            let temperature = 523.15 + 0.02 * (time / 60.0).sin();
            let mass = 100.0 * (-0.0002 * time).exp();
            csv.push_str(&format!("{time:.1},{temperature:.5},{mass:.8}\n"));
        }
        std::fs::write(file.path(), csv).unwrap();

        let dataset = TGADataset::from_csv_raw(file.path())
            .unwrap()
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_temperature("temperature", Unit::Kelvin)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap();
        let experiment = TGAExperiment::new(dataset)
            .with_id("isothermal_with_sensor")
            .with_isothermal_temperature(523.15);
        let mut config = golden_cfg(false, false);
        config.spline_config.n_points = 250;
        config.spline_config.n_internal_points = 1000;

        let (processed, _) = experiment.apply_golden_pipeline(config).unwrap();
        let columns = processed.dataset.list_of_columns();
        assert!(columns.iter().any(|column| column == "temperature"));
        assert!(processed.dataset.schema.temperature.is_some());
        assert!(!columns.iter().any(|column| column == "dT/dt"));
        assert!(columns.iter().any(|column| column == "deta_dt"));
    }

    #[test]
    fn series_apply_golden_pipeline_keeps_source_when_configured() {
        let csv = make_csv(1200, 555001);
        let ds = ds_from_csv(&csv);
        let exp = TGAExperiment::new(ds).with_id("exp1");
        let mut series = TGASeries::new();
        series.push(exp).unwrap();

        series
            .apply_golden_pipeline("exp1", golden_cfg(true, false))
            .unwrap();

        assert_eq!(series.len(), 2);
        assert!(series.index_by_id("exp1").is_ok());
        assert!(series.index_by_id("proceeded_exp1").is_ok());
        let source = series.get_experiment_by_id("exp1").unwrap();
        assert!(source.dataset.schema.eta.is_none());
        assert!(source.dataset.schema.deta_dt.is_none());
    }

    #[test]
    fn golden_pipeline_save_as_new_exports_only_the_resampled_grid() {
        let csv = make_csv(1200, 555006);
        let mut dataset = ds_from_csv(&csv);
        let mut frame = dataset.frame.clone().collect().unwrap();
        let mut temperatures = frame
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        temperatures[..12].fill(None);
        frame
            .with_column(Series::new("temperature".into(), temperatures).into())
            .unwrap();
        dataset.frame = frame.lazy();

        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id("gapped_source"))
            .unwrap();
        series
            .apply_golden_pipeline("gapped_source", golden_cfg(true, false))
            .unwrap();

        let output = series
            .get_experiment_by_id("proceeded_gapped_source")
            .unwrap();
        let output_frame = output.dataset.frame.clone().collect().unwrap();
        assert!(output_frame.height() > 0);
        assert!(
            output_frame.height() < 300,
            "rate edge nulls should be removed together"
        );
        assert!(output_frame.column("time_splined").unwrap().null_count() == 0);
        assert!(output_frame.column("lsq_spline_mass").unwrap().null_count() == 0);
        assert!(
            output_frame
                .column("lsq_spline_alpha")
                .unwrap()
                .null_count()
                == 0
        );
        assert!(output_frame.column("lsq_spline_eta").unwrap().null_count() == 0);
        assert!(output_frame.column("dalpha_dt").unwrap().null_count() == 0);
        assert!(output_frame.column("deta_dt").unwrap().null_count() == 0);
        assert!(output_frame.column("alpha").is_err());
        assert!(output_frame.column("eta").is_err());
        assert!(output_frame.column("temperature").is_err());
        assert!(output_frame.column("lsq_spline_temperature").is_ok());
        assert_eq!(output.dataset.schema.time.as_deref(), Some("time_splined"));
        assert_eq!(
            output.dataset.schema.temperature.as_deref(),
            Some("lsq_spline_temperature")
        );
    }

    #[test]
    fn series_apply_golden_pipeline_drops_source_when_configured() {
        let csv = make_csv(1200, 555002);
        let ds = ds_from_csv(&csv);
        let exp = TGAExperiment::new(ds).with_id("exp1");
        let mut series = TGASeries::new();
        series.push(exp).unwrap();

        series
            .apply_golden_pipeline("exp1", golden_cfg(true, true))
            .unwrap();

        assert_eq!(series.len(), 1);
        assert!(series.index_by_id("exp1").is_err());
        assert!(series.index_by_id("proceeded_exp1").is_ok());
    }

    #[test]
    fn golden_pipeline_output_id_collision_does_not_mutate_source() {
        let csv = make_csv(1200, 555004);
        let source = TGAExperiment::new(ds_from_csv(&csv)).with_id("exp1");
        let occupied = TGAExperiment::new(ds_from_csv(&csv)).with_id("proceeded_exp1");
        let mut series = TGASeries::new();
        series.push(source).unwrap();
        series.push(occupied).unwrap();

        let source_columns = series.list_of_columns("exp1").unwrap();
        let source_history = series
            .get_experiment_by_id("exp1")
            .unwrap()
            .dataset
            .history_of_operations
            .vector_of_operations
            .len();
        let result = series.apply_golden_pipeline("exp1", golden_cfg(true, false));

        assert!(matches!(
            result,
            Err(TGADomainError::DuplicateExperimentId(_))
        ));
        assert_eq!(series.len(), 2);
        assert_eq!(series.list_of_columns("exp1").unwrap(), source_columns);
        assert_eq!(
            series
                .get_experiment_by_id("exp1")
                .unwrap()
                .dataset
                .history_of_operations
                .vector_of_operations
                .len(),
            source_history
        );
        assert!(
            series
                .get_experiment_by_id("exp1")
                .unwrap()
                .dataset
                .schema
                .eta
                .is_none()
        );
    }

    #[test]
    fn series_csv_roundtrip_preserves_minute_unknown_and_dimensionless_units() {
        let csv = make_csv(200, 555003);
        let mut ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Minute)
            .unwrap()
            .add_numeric_column(
                "aux_unknown",
                Unit::Unknown,
                vec![1.0; 200].into(),
                ColumnNature::Unknown,
            )
            .unwrap()
            .add_numeric_column(
                "aux_dimensionless",
                Unit::Dimensionless,
                vec![2.0; 200].into(),
                ColumnNature::Unknown,
            )
            .unwrap()
            .add_numeric_column(
                "fit_curve",
                Unit::Milligram,
                vec![3.0; 200].into(),
                ColumnNature::FittedCurve,
            )
            .unwrap()
            .add_numeric_column(
                "fit_r2",
                Unit::Dimensionless,
                vec![0.99; 200].into(),
                ColumnNature::R2,
            )
            .unwrap()
            .add_numeric_column(
                "concentration_A",
                Unit::MolePerCubicMeter,
                vec![0.5; 200].into(),
                ColumnNature::Concentration,
            )
            .unwrap();
        ds.schema.R2 = Some("fit_r2".to_string());
        ds.schema.columns.get_mut("concentration_A").unwrap().origin = ColumnOrigin::Simulated;

        let mut provenance =
            crate::Kinetics::experimental_kinetics::column_provenance::ColumnProvenance::raw(
                "mass",
            );
        provenance.push_step(
            vec!["time".to_string(), "mass".to_string()],
            "fit_curve",
            crate::Kinetics::experimental_kinetics::column_provenance::ColumnTransformKind::Fitting {
                model: "Linear".to_string(),
                equation: "a*x+b".to_string(),
                x_col: "time".to_string(),
                y_col: "mass".to_string(),
                method: "LM".to_string(),
                parameters: vec![("a".to_string(), 1.25), ("b".to_string(), 0.5)],
                r2: 0.98,
                tolerance: 1e-8,
                max_iter: 120,
            },
            Some(
                crate::Kinetics::experimental_kinetics::column_provenance::TransformQuality::computed(
                    crate::Kinetics::experimental_kinetics::math::ndarray_statistics::FilterQualityReport {
                        column_raw: "mass".to_string(),
                        column_filtered: "fit_curve".to_string(),
                        roughness_ratio_1st: 0.7,
                        roughness_ratio_2nd: 0.6,
                        rmse: 0.2,
                        normalized_rmse: 0.03,
                        correlation: 0.99,
                    },
                    crate::Kinetics::experimental_kinetics::column_provenance::QualityReference::NamedColumn(
                        "mass".to_string(),
                    ),
                ),
            ),
            Some(9),
            true,
        );
        ds.schema.columns.get_mut("fit_curve").unwrap().provenance = provenance;
        let row_namespace = ds.data_lineage().row_namespace.clone();
        ds.record_data_contribution(
            crate::Kinetics::experimental_kinetics::data_lineage::DataContribution {
                source:
                    crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Measured {
                        artifact_id: Some("instrument-run-17".to_string()),
                    },
                columns: vec!["mass".to_string()],
                row_ranges: vec![
                    crate::Kinetics::experimental_kinetics::data_lineage::RowIdRange::new(
                        row_namespace.clone(),
                        0,
                        199,
                    )
                    .unwrap(),
                ],
                input_refs: Vec::new(),
                operation_id: None,
            },
        )
        .unwrap();
        ds.record_data_contribution(
            crate::Kinetics::experimental_kinetics::data_lineage::DataContribution {
                source: crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Reconstructed {
                    method: "linear fit".to_string(),
                    parameters: vec![("slope".to_string(), 1.25)],
                },
                columns: vec!["fit_curve".to_string()],
                row_ranges: vec![
                    crate::Kinetics::experimental_kinetics::data_lineage::RowIdRange::new(
                        row_namespace.clone(), 100, 199,
                    )
                    .unwrap(),
                ],
                input_refs: Vec::new(),
                operation_id: None,
            },
        )
        .unwrap();

        let mut series = TGASeries::new();
        let mut experiment = TGAExperiment::new(ds).with_id("exp1");
        experiment.meta.heating_rate = None;
        experiment.meta.isothermal_temperature = Some(523.15);
        experiment.meta.thermal_mode = ExperimentThermalMode::Isothermal;
        experiment.meta.acquisition = AcquisitionMetadata {
            measurement_date: Some(chrono::NaiveDate::from_ymd_opt(2026, 12, 1).unwrap()),
            measurement_time: Some(chrono::NaiveTime::from_hms_opt(9, 30, 12).unwrap()),
            sample_description: Some("powder; batch A".to_string()),
            initial_sample_mass: Some(SampleMass {
                value: 12.5,
                unit: SampleMassUnit::Milligram,
            }),
            instrument: Some("TGA-04 / INV-882".to_string()),
            operator: Some("A. User".to_string()),
        };
        series.push(experiment).unwrap();
        let expected_row_ids = series.experiments()[0].dataset.internal_row_ids().unwrap();
        let expected_row_namespace = series.experiments()[0]
            .dataset
            .data_lineage()
            .row_namespace
            .clone();

        let out = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(out.path()).unwrap();

        let content = std::fs::read_to_string(out.path()).unwrap();
        assert!(content.contains("# format_version=10"));
        assert!(content.contains("#META\tCALIBRATION\tNONE"));
        assert!(content.contains("Minute"));
        assert!(content.contains("Unknown"));
        assert!(content.contains("Dimensionless"));
        assert!(content.contains("isothermal"));

        let restored = TGASeries::from_csv_series(out.path()).unwrap();
        let exp = &restored.experiments()[0];
        assert_eq!(exp.meta.identity, series.experiments()[0].meta.identity);
        assert_eq!(exp.dataset.internal_row_ids().unwrap(), expected_row_ids);
        assert_eq!(
            exp.dataset.data_lineage().row_namespace,
            expected_row_namespace
        );
        assert!(
            exp.dataset
                .frame()
                .collect()
                .unwrap()
                .get_column_names()
                .iter()
                .all(|name| name.as_str()
                    != crate::Kinetics::experimental_kinetics::row_identity::ROW_ID_COLUMN)
        );
        assert_eq!(exp.meta.thermal_mode, ExperimentThermalMode::Isothermal);
        assert_eq!(
            exp.meta.acquisition,
            series.experiments()[0].meta.acquisition
        );
        assert_eq!(
            exp.dataset.data_lineage(),
            series.experiments()[0].dataset.data_lineage()
        );
        assert_eq!(
            exp.meta.resolved_thermal_mode(),
            ExperimentThermalMode::Isothermal
        );
        assert!(
            exp.dataset
                .history_of_operations
                .feed_text()
                .contains("from_csv_series")
        );
        assert_eq!(
            exp.dataset.schema.columns.get("time").unwrap().unit,
            Unit::Minute
        );
        assert_eq!(
            exp.dataset.schema.columns.get("aux_unknown").unwrap().unit,
            Unit::Unknown
        );
        assert_eq!(
            exp.dataset
                .schema
                .columns
                .get("aux_dimensionless")
                .unwrap()
                .unit,
            Unit::Dimensionless
        );
        assert_eq!(
            exp.dataset.schema.columns["time"].nature,
            ColumnNature::Time
        );
        assert_eq!(
            exp.dataset.schema.columns["temperature"].nature,
            ColumnNature::Temperature
        );
        assert_eq!(
            exp.dataset.schema.columns["mass"].nature,
            ColumnNature::Mass
        );
        assert_eq!(
            exp.dataset.schema.columns["fit_curve"].nature,
            ColumnNature::FittedCurve
        );
        assert_eq!(
            exp.dataset.schema.columns["fit_curve"].origin,
            ColumnOrigin::NumericDerived
        );
        assert_eq!(exp.dataset.schema.R2.as_deref(), Some("fit_r2"));
        assert_eq!(
            exp.dataset.schema.columns["fit_r2"].nature,
            ColumnNature::R2
        );
        assert_eq!(
            exp.dataset.schema.columns["concentration_A"].unit,
            Unit::MolePerCubicMeter
        );
        assert_eq!(
            exp.dataset.schema.columns["concentration_A"].nature,
            ColumnNature::Concentration
        );
        assert_eq!(
            exp.dataset.schema.columns["concentration_A"].origin,
            ColumnOrigin::Simulated
        );
        let fit_provenance = &exp.dataset.schema.columns["fit_curve"].provenance;
        assert_eq!(fit_provenance.steps.len(), 2);
        assert_eq!(fit_provenance.steps[0].output_column, "mass");
        assert_eq!(fit_provenance.steps[1].output_column, "fit_curve");
        assert_eq!(fit_provenance.steps[1].operation_id, Some(9));
        let quality = fit_provenance.steps[1].quality.as_ref().unwrap();
        assert_eq!(quality.report.as_ref().unwrap().normalized_rmse, 0.03);
        assert!(matches!(
            quality.compared_to,
            crate::Kinetics::experimental_kinetics::column_provenance::QualityReference::NamedColumn(_)
        ));

        let legacy = content
            .lines()
            .filter_map(|line| {
                if line.starts_with("#META\tPROV\t") {
                    return None;
                }
                if line.starts_with("#META\tHISTORY\t") {
                    return None;
                }
                if line.starts_with("#META\tACQ\t") {
                    return None;
                }
                if line.starts_with("#META\tLINEAGE\t") {
                    return None;
                }
                if line.starts_with("#META\tROWIDS\t") {
                    return None;
                }
                if line.starts_with("#META\tEXP\t") {
                    let parts = line.split('\t').collect::<Vec<_>>();
                    return Some(
                        parts
                            .iter()
                            .take(3)
                            .chain(parts.iter().skip(4))
                            .copied()
                            .collect::<Vec<_>>()
                            .join("\t"),
                    );
                }
                if line == "# format_version=10" {
                    return Some("# format_version=6".to_string());
                }
                if line.starts_with("#META\tCALIBRATION\t") {
                    return None;
                }
                if line.starts_with("#META\tCOL\t") {
                    Some(line.split('\t').take(7).collect::<Vec<_>>().join("\t"))
                } else {
                    Some(line.to_string())
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let legacy_file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(legacy_file.path(), legacy).unwrap();
        let restored_legacy = TGASeries::from_csv_series(legacy_file.path()).unwrap();
        assert_eq!(
            restored_legacy.experiments()[0]
                .meta
                .resolved_thermal_mode(),
            ExperimentThermalMode::Isothermal
        );
        let legacy_dataset = &restored_legacy.experiments()[0].dataset;
        assert_eq!(
            restored_legacy.experiments()[0].meta.acquisition,
            AcquisitionMetadata::default()
        );
        assert!(legacy_dataset.data_lineage().contributions.is_empty());
        assert_eq!(
            legacy_dataset.schema.columns["time"].nature,
            ColumnNature::Time
        );
        assert_eq!(
            legacy_dataset.schema.columns["fit_curve"].nature,
            ColumnNature::Unknown
        );
        assert_eq!(
            legacy_dataset.schema.columns["fit_curve"].origin,
            ColumnOrigin::NumericDerived
        );
        assert!(
            legacy_dataset.schema.columns["fit_curve"]
                .provenance
                .feed_text()
                .contains("legacy series csv")
        );

        let no_version = content
            .lines()
            .filter(|line| !line.starts_with("# format_version="))
            .collect::<Vec<_>>()
            .join("\n");
        std::fs::write(legacy_file.path(), no_version).unwrap();
        assert_eq!(
            TGASeries::from_csv_series(legacy_file.path())
                .unwrap()
                .len(),
            1
        );
    }

    #[test]
    fn sample_mass_requires_a_finite_positive_value_and_converts_units() {
        let mass = SampleMass {
            value: 1250.0,
            unit: SampleMassUnit::Milligram,
        };
        assert_eq!(mass.validate().unwrap().in_grams(), 1.25);
        assert!(
            SampleMass {
                value: 0.0,
                unit: SampleMassUnit::Gram,
            }
            .validate()
            .is_err()
        );
        assert!(
            SampleMass {
                value: f64::NAN,
                unit: SampleMassUnit::Milligram,
            }
            .validate()
            .is_err()
        );
    }

    #[test]
    fn recording_row_lineage_is_transactional_and_undoable() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataSource, RowIdRange,
        };

        let csv = make_csv(8, 820);
        let mut dataset = ds_from_csv(&csv);
        let initial_lineage = dataset.data_lineage().clone();
        let row_namespace = dataset.data_lineage().row_namespace.clone();
        let mut contribution = DataContribution {
            source: DataSource::Measured { artifact_id: None },
            columns: vec!["mass".to_string()],
            row_ranges: vec![RowIdRange::new(row_namespace.clone(), 0, 7).unwrap()],
            input_refs: Vec::new(),
            operation_id: None,
        };
        contribution.operation_id = Some(dataset.history_of_operations.vector_of_operations.len());
        dataset
            .record_data_contribution(contribution.clone())
            .unwrap();
        assert!(dataset.data_lineage().contributions.contains(&contribution));
        dataset.undo_last().unwrap();
        assert_eq!(dataset.data_lineage(), &initial_lineage);

        let before_history = dataset.history_of_operations.vector_of_operations.len();
        let invalid = DataContribution {
            source: DataSource::Synthetic {
                description: "test".into(),
            },
            columns: vec!["missing".to_string()],
            row_ranges: vec![RowIdRange::new(row_namespace, 0, 1).unwrap()],
            input_refs: Vec::new(),
            operation_id: None,
        };
        assert!(dataset.record_data_contribution(invalid).is_err());
        assert_eq!(dataset.data_lineage(), &initial_lineage);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            before_history
        );
    }

    #[test]
    fn series_csv_roundtrip_escapes_metadata_and_supports_empty_series() {
        let mut series = TGASeries::new();
        let dataset = TGADataset::default();
        let id = "experiment\\with\ttabs\nand\nlines";
        let mut experiment = TGAExperiment::new(dataset).with_id(id);
        experiment.meta.comment = Some("first\tline\nsecond\\tail\r".to_string());
        series.push(experiment).unwrap();

        let out = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(out.path()).unwrap();
        let restored = TGASeries::from_csv_series(out.path()).unwrap();
        let restored_experiment = restored.get_experiment_by_id(id).unwrap();
        assert_eq!(
            restored_experiment.meta.comment.as_deref(),
            Some("first\tline\nsecond\\tail\r")
        );

        let empty_path = tempfile::NamedTempFile::new().unwrap();
        TGASeries::new().to_csv_series(empty_path.path()).unwrap();
        let empty = TGASeries::from_csv_series(empty_path.path()).unwrap();
        assert!(empty.is_empty());

        std::fs::write(empty_path.path(), "# format_version=999\n").unwrap();
        assert!(matches!(
            TGASeries::from_csv_series(empty_path.path()),
            Err(TGADomainError::InvalidOperation(message)) if message.contains("Unsupported series CSV format version")
        ));

        std::fs::write(
            empty_path.path(),
            "# format_version=1\n# format_version=1\n",
        )
        .unwrap();
        assert!(matches!(
            TGASeries::from_csv_series(empty_path.path()),
            Err(TGADomainError::InvalidOperation(message)) if message.contains("more than once")
        ));

        std::fs::write(empty_path.path(), "# format_version=not-a-number\n").unwrap();
        assert!(matches!(
            TGASeries::from_csv_series(empty_path.path()),
            Err(TGADomainError::InvalidOperation(message)) if message.contains("Invalid series CSV format version")
        ));
    }

    #[test]
    fn typed_series_roundtrip_preserves_series_identity_and_legacy_files_get_new_identity() {
        let series = TGASeries::new();
        let original_identity = series.identity().to_string();
        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        assert_eq!(restored.identity(), original_identity);

        let legacy_path = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(legacy_path.path(), "# format_version=7\n").unwrap();
        let legacy_a = TGASeries::from_csv_series(legacy_path.path()).unwrap();
        let legacy_b = TGASeries::from_csv_series(legacy_path.path()).unwrap();
        assert_ne!(legacy_a.identity(), legacy_b.identity());
    }

    #[test]
    fn typed_series_roundtrip_preserves_audit_history_but_not_runtime_undo() {
        let csv = make_csv(12, 920);
        let mut dataset = ds_from_csv(&csv);
        dataset.data_lineage.next_row_id += 100;
        dataset.log_operation(
            "document_test_transform",
            AffectedColumns::Specific(vec!["mass".to_string()]),
            None,
            "Applied a documented transformation".to_string(),
            true,
        );
        let mut series = TGASeries::new();
        series.set_calibration_snapshot(Some(CalibrationSnapshot::new(-1.75, 42.5)));
        series
            .push(TGAExperiment::new(dataset).with_id("document"))
            .unwrap();

        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        assert_eq!(
            restored.calibration_snapshot(),
            Some(CalibrationSnapshot::new(-1.75, 42.5))
        );
        let restored_dataset = &restored.get_experiment_by_id("document").unwrap().dataset;
        assert_eq!(restored_dataset.data_lineage.next_row_id, 112);
        let operation = restored_dataset
            .history_of_operations
            .vector_of_operations
            .iter()
            .find(|operation| operation.operation_name == "document_test_transform")
            .unwrap();
        assert_eq!(operation.description, "Applied a documented transformation");
        assert!(matches!(
            operation.affected_columns,
            AffectedColumns::Specific(ref columns) if columns == &["mass"]
        ));
        assert!(operation.expr.is_none());
        assert!(!operation.reversible);
        assert_eq!(restored_dataset.undo_depth(), 0);
    }

    #[test]
    fn typed_series_roundtrip_preserves_analysis_result_catalog() {
        use crate::Kinetics::experimental_kinetics::analysis_results::{
            AnalysisRange, AnalysisResultKind, AnalysisResultRecord, AnalysisSourceRef,
            ArrheniusComponentSelection, ArrheniusFitRecord, ArrheniusPoint, CoefficientValue,
            ParameterSetRecord,
        };
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(TGADataset::default()).with_id("iso-500K"))
            .unwrap();
        let source_identity = series.experiments()[0].meta.identity.clone();
        let id = series
            .add_analysis_result(AnalysisResultRecord {
                id: String::new(),
                source_experiment_id: Some("iso-500K".into()),
                source_experiment_ids: vec!["iso-500K".into()],
                source_experiments: vec![AnalysisSourceRef {
                    experiment_identity: source_identity.clone(),
                    experiment_id_snapshot: "iso-500K".into(),
                }],
                parent_result_ids: vec![],
                kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                    method: "Curve fit".into(),
                    model: "DecExp".into(),
                    formula: Some("a*exp(-k*x)".into()),
                    solver: Some("VarPro".into()),
                    x_column: Some("time".into()),
                    y_column: Some("conversion".into()),
                    x_unit: Some("h".into()),
                    y_unit: Some("1".into()),
                    range: Some(AnalysisRange {
                        axis: "time".into(),
                        start: 0.0,
                        end: 2.0,
                    }),
                    excluded_range: None,
                    conditions: vec![],
                    settings: vec![("tolerance".into(), "1e-8".into())],
                    diagnostics: vec![("R2".into(), 0.99, "1".into())],
                    coefficients: vec![CoefficientValue {
                        name: "k".into(),
                        role: Some("rate constant".into()),
                        stage: None,
                        value: 0.4,
                        unit: "h^-1".into(),
                    }],
                }),
            })
            .unwrap();
        let mut incoming_catalog = crate::Kinetics::experimental_kinetics::analysis_results::AnalysisResultCatalog::default();
        incoming_catalog
            .insert(series.analysis_results().get(&id).unwrap().clone())
            .unwrap();
        let arrhenius_id = incoming_catalog
            .insert(AnalysisResultRecord {
                id: "imported-arrhenius".into(),
                source_experiment_id: None,
                source_experiment_ids: vec![],
                source_experiments: vec![AnalysisSourceRef {
                    experiment_identity: source_identity.clone(),
                    experiment_id_snapshot: "iso-500K".into(),
                }],
                parent_result_ids: vec![id.clone()],
                kind: AnalysisResultKind::ArrheniusFit(ArrheniusFitRecord {
                    parent_fit_ids: vec![id.clone()],
                    coefficient_name: "k".into(),
                    coefficient_stage: None,
                    physical_stage_label: "slow reaction step".into(),
                    selected_components: vec![ArrheniusComponentSelection {
                        fit_result_id: id.clone(),
                        coefficient_name: "k".into(),
                        coefficient_stage: None,
                        source_rate_value: 0.4,
                        source_rate_unit: "h^-1".into(),
                    }],
                    activation_energy_j_per_mol: 80_000.0,
                    ln_pre_exponential: Some(1.0e6_f64.ln()),
                    pre_exponential_per_second: Some(1.0e6),
                    pre_exponential_status: Some(crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusPreExponentialStatus::Representable),
                    residual_degrees_of_freedom: Some(0),
                    r_squared_log_space: Some(0.99),
                    r_squared_status: Some(crate::Kinetics::experimental_kinetics::analysis_results::ArrheniusRSquaredStatus::Defined),
                    points: vec![ArrheniusPoint {
                        fit_result_id: id.clone(),
                        experiment_identity: source_identity.clone(),
                        experiment_id: "iso-500K".into(),
                        temperature_kelvin: 500.0,
                        rate_per_second: 0.4 / 3600.0,
                    }],
                }),
            })
            .unwrap();
        series
            .merge_analysis_results_from(&incoming_catalog)
            .unwrap();
        let merged_arrhenius = series.analysis_results().get(&arrhenius_id).unwrap();
        let AnalysisResultKind::ArrheniusFit(merged_fit) = &merged_arrhenius.kind else {
            panic!("expected Arrhenius result");
        };
        assert_eq!(merged_fit.parent_fit_ids.len(), 1);
        assert_eq!(merged_fit.points.len(), 1);
        let remapped_fit_id = &merged_fit.parent_fit_ids[0];
        assert_ne!(remapped_fit_id, &id);
        assert_eq!(&merged_fit.points[0].fit_result_id, remapped_fit_id);
        assert_eq!(
            &merged_fit.selected_components[0].fit_result_id,
            remapped_fit_id
        );
        assert!(matches!(
            &series.analysis_results().get(remapped_fit_id).unwrap().kind,
            AnalysisResultKind::ParameterSet(_)
        ));
        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        assert_eq!(restored.experiments()[0].meta.identity, source_identity);
        assert_eq!(restored.analysis_results().records().len(), 3);
        assert_eq!(
            restored.analysis_results().get(&id),
            series.analysis_results().get(&id)
        );
        assert_eq!(
            restored.analysis_results().get(&arrhenius_id),
            series.analysis_results().get(&arrhenius_id)
        );
        let AnalysisResultKind::ArrheniusFit(restored_arrhenius) =
            &restored.analysis_results().get(&arrhenius_id).unwrap().kind
        else {
            panic!("expected Arrhenius fit after typed CSV roundtrip");
        };
        assert_eq!(restored_arrhenius.coefficient_name, "k");
        assert_eq!(restored_arrhenius.coefficient_stage, None);
        let restored_arrhenius = restored.analysis_results().get(&arrhenius_id).unwrap();
        let AnalysisResultKind::ArrheniusFit(restored_fit) = &restored_arrhenius.kind else {
            panic!("expected Arrhenius result after CSV roundtrip");
        };
        assert_eq!(
            restored_fit.parent_fit_ids[0],
            restored_fit.points[0].fit_result_id
        );
        assert_eq!(restored_fit.physical_stage_label, "slow reaction step");
        assert_eq!(
            restored_fit.selected_components[0].fit_result_id,
            restored_fit.parent_fit_ids[0]
        );
        assert_eq!(restored_fit.selected_components[0].source_rate_unit, "h^-1");
        assert!(
            restored
                .analysis_results()
                .get(&restored_fit.parent_fit_ids[0])
                .is_some()
        );
        assert!(
            std::fs::read_to_string(path.path())
                .unwrap()
                .contains("# format_version=10")
        );
    }

    #[test]
    fn analysis_source_identity_survives_rename_and_display_id_reuse() {
        use crate::Kinetics::experimental_kinetics::analysis_results::{
            AnalysisResultKind, AnalysisResultRecord, AnalysisSourceRef, ParameterSetRecord,
        };
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(TGADataset::default()).with_id("run-A"))
            .unwrap();
        let identity = series.experiments()[0].meta.identity.clone();
        series
            .add_analysis_result(AnalysisResultRecord {
                id: String::new(),
                kind: AnalysisResultKind::ParameterSet(ParameterSetRecord {
                    method: "test".into(),
                    model: "test".into(),
                    formula: None,
                    solver: None,
                    x_column: None,
                    y_column: None,
                    x_unit: None,
                    y_unit: None,
                    range: None,
                    excluded_range: None,
                    conditions: vec![],
                    settings: vec![],
                    diagnostics: vec![],
                    coefficients: vec![],
                }),
                source_experiment_id: Some("run-A".into()),
                source_experiment_ids: vec!["run-A".into()],
                source_experiments: vec![AnalysisSourceRef {
                    experiment_identity: identity.clone(),
                    experiment_id_snapshot: "run-A".into(),
                }],
                parent_result_ids: vec![],
            })
            .unwrap();

        series.set_experiment_id(0, "renamed-A").unwrap();
        series
            .push(TGAExperiment::new(TGADataset::default()).with_id("run-A"))
            .unwrap();
        let new_identity = &series.get_experiment_by_id("run-A").unwrap().meta.identity;
        assert_ne!(new_identity, &identity);
        let source = &series.analysis_results().records()[0].source_experiments[0];
        assert_eq!(source.experiment_identity, identity);
        assert_eq!(source.experiment_id_snapshot, "run-A");
    }

    #[test]
    fn series_rejects_duplicate_or_mutated_experiment_identity() {
        let mut series = TGASeries::new();
        let original = TGAExperiment::new(TGADataset::default()).with_id("first");
        let duplicate = TGAExperiment {
            dataset: TGADataset::default(),
            meta: ExperimentMeta {
                id: "second".into(),
                ..original.meta.clone()
            },
        };
        let identity = original.meta.identity.clone();
        series.push(original).unwrap();
        assert!(series.push(duplicate).is_err());
        assert_eq!(series.len(), 1);

        let error = series.try_mutate_by_id("first", |experiment| {
            experiment.meta.identity = uuid::Uuid::new_v4().to_string();
            Ok(())
        });
        assert!(error.is_err());
        assert_eq!(
            series.get_experiment_by_id("first").unwrap().meta.identity,
            identity
        );
    }

    #[test]
    fn repeated_raw_file_imports_receive_distinct_source_identities() {
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), "t,m\n0,1\n1,0.9\n2,0.8\n").unwrap();

        let template = ExperimentMeta::new();
        let mut first_meta = template.clone();
        first_meta.id = "first-import".into();
        let mut second_meta = template;
        second_meta.id = "second-import".into();

        let mut series = TGASeries::new();
        series
            .push_from_file_with_meta(file.path(), first_meta)
            .unwrap();
        series
            .push_from_file_with_meta(file.path(), second_meta)
            .unwrap();

        assert_eq!(series.len(), 2);
        assert_ne!(
            series.experiments()[0].meta.identity,
            series.experiments()[1].meta.identity
        );
    }

    #[test]
    fn series_revision_changes_only_after_successful_commits() {
        let mut series = TGASeries::new();
        let initial_revision = series.data_revision();
        series
            .push(TGAExperiment::new(TGADataset::default()).with_id("revision"))
            .unwrap();
        assert_eq!(series.data_revision(), initial_revision + 1);

        let before_failed_mutation = series.data_revision();
        let result = series.try_mutate_by_id("revision", |_experiment| {
            Err::<(), _>(TGADomainError::InvalidOperation("expected".to_string()))
        });
        assert!(result.is_err());
        assert_eq!(series.data_revision(), before_failed_mutation);

        series
            .try_mutate_by_id("revision", |experiment| {
                experiment.meta.comment = Some("changed".to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(series.data_revision(), before_failed_mutation + 1);
    }

    #[test]
    fn version_10_series_csv_rejects_missing_or_inconsistent_row_metadata() {
        let csv = make_csv(6, 8801);
        let dataset = ds_from_csv(&csv);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id("identity"))
            .unwrap();
        let valid = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(valid.path()).unwrap();
        let original = std::fs::read_to_string(valid.path()).unwrap();

        let assert_rejected = |content: String| {
            let path = tempfile::NamedTempFile::new().unwrap();
            std::fs::write(path.path(), content).unwrap();
            assert!(TGASeries::from_csv_series(path.path()).is_err());
        };

        assert_rejected(
            original
                .lines()
                .filter(|line| !line.starts_with("#META\tROWIDS\t"))
                .collect::<Vec<_>>()
                .join("\n"),
        );
        assert_rejected(
            original
                .lines()
                .filter(|line| !line.starts_with("#META\tLINEAGE\t"))
                .collect::<Vec<_>>()
                .join("\n"),
        );

        let mut low_counter = Vec::new();
        for line in original.lines() {
            if let Some(payload) = line.strip_prefix("#META\tLINEAGE\t") {
                let (experiment_id, json) = payload.split_once('\t').unwrap();
                let mut lineage: serde_json::Value = serde_json::from_str(json).unwrap();
                lineage["next_row_id"] = serde_json::json!(1);
                low_counter.push(format!(
                    "#META\tLINEAGE\t{experiment_id}\t{}",
                    serde_json::to_string(&lineage).unwrap()
                ));
            } else {
                low_counter.push(line.to_string());
            }
        }
        assert_rejected(low_counter.join("\n"));

        let mut invalid_range = Vec::new();
        for line in original.lines() {
            if let Some(payload) = line.strip_prefix("#META\tLINEAGE\t") {
                let (experiment_id, json) = payload.split_once('\t').unwrap();
                let mut lineage: serde_json::Value = serde_json::from_str(json).unwrap();
                lineage["contributions"][0]["row_ranges"][0]["last"] = serde_json::json!(u64::MAX);
                invalid_range.push(format!(
                    "#META\tLINEAGE\t{experiment_id}\t{}",
                    serde_json::to_string(&lineage).unwrap()
                ));
            } else {
                invalid_range.push(line.to_string());
            }
        }
        assert_rejected(invalid_range.join("\n"));
    }

    #[test]
    fn selected_series_csv_preserves_only_selected_experiment_columns_and_metadata() {
        let mut series = TGASeries::new();
        let selected_source = make_csv(24, 801);
        let omitted_source = make_csv(19, 802);
        let mut selected = TGAExperiment::new(ds_from_csv(&selected_source)).with_id("selected");
        selected.meta.isothermal_temperature = Some(523.15);
        selected.meta.thermal_mode = ExperimentThermalMode::Isothermal;
        selected.meta.comment = Some("kept metadata".to_string());
        series.push(selected).unwrap();
        series
            .push(TGAExperiment::new(ds_from_csv(&omitted_source)).with_id("omitted"))
            .unwrap();

        let path = tempfile::NamedTempFile::new().unwrap();
        let experiment_ids = vec!["selected".to_string()];
        let columns = std::collections::HashMap::from([(
            "selected".to_string(),
            vec!["time".to_string(), "mass".to_string()],
        )]);
        series
            .to_csv_series_selected(path.path(), &experiment_ids, &columns)
            .unwrap();

        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        assert_eq!(
            restored
                .experiments()
                .iter()
                .map(|experiment| experiment.meta.id.as_str())
                .collect::<Vec<_>>(),
            vec!["selected"]
        );
        let experiment = restored.get_experiment_by_id("selected").unwrap();
        assert_eq!(experiment.meta.isothermal_temperature, Some(523.15));
        assert_eq!(
            experiment.meta.thermal_mode,
            ExperimentThermalMode::Isothermal
        );
        assert_eq!(experiment.meta.comment.as_deref(), Some("kept metadata"));
        assert_eq!(experiment.dataset.schema.time.as_deref(), Some("time"));
        assert_eq!(experiment.dataset.schema.mass.as_deref(), Some("mass"));
        assert_eq!(experiment.dataset.schema.temperature, None);
        let frame = experiment.dataset.frame().collect().unwrap();
        assert_eq!(frame.width(), 2);
        assert_eq!(frame.height(), 24);
    }

    #[test]
    fn plain_txt_export_is_tab_delimited_and_rejects_empty_column_selection() {
        let mut series = TGASeries::new();
        let source = make_csv(12, 803);
        series
            .push(TGAExperiment::new(ds_from_csv(&source)).with_id("plain"))
            .unwrap();

        let path = tempfile::NamedTempFile::new().unwrap();
        let selected = vec!["time".to_string(), "mass".to_string()];
        series
            .to_plain_txt_experiment("plain", path.path(), &selected)
            .unwrap();
        let text = std::fs::read_to_string(path.path()).unwrap();
        assert!(text.lines().next().unwrap().contains("time\tmass"));
        assert!(!text.contains("#META"));
        assert!(!text.contains("KiThe TGA"));
        assert_eq!(text.lines().count(), 13);

        let empty_path = tempfile::tempdir().unwrap().path().join("empty.txt");
        assert!(matches!(
            series.to_plain_txt_experiment("plain", &empty_path, &[]),
            Err(TGADomainError::InvalidOperation(message)) if message.contains("at least one column")
        ));
        assert!(!empty_path.exists());
    }

    #[test]
    fn series_csv_roundtrip_preserves_all_column_metadata_variants() {
        let units = [
            Unit::Second,
            Unit::Minute,
            Unit::Hour,
            Unit::Kelvin,
            Unit::Celsius,
            Unit::MilliVolt,
            Unit::Milligram,
            Unit::MilligramPerSecond,
            Unit::MilligramPerMinute,
            Unit::MilligramPerHour,
            Unit::KelvinPerSecond,
            Unit::KelvinPerMinute,
            Unit::KelvinPerHour,
            Unit::CelsiusPerSecond,
            Unit::CelsiusPerMinute,
            Unit::CelsiusPerHour,
            Unit::PerSecond,
            Unit::PerMinute,
            Unit::PerHour,
            Unit::Gram,
            Unit::Dimensionless,
            Unit::Unknown,
        ];
        let natures = [
            ColumnNature::Time,
            ColumnNature::Temperature,
            ColumnNature::Mass,
            ColumnNature::Conversion,
            ColumnNature::DimensionlessMass,
            ColumnNature::MassRate,
            ColumnNature::ConversionRate,
            ColumnNature::TemperatureRate,
            ColumnNature::DimensionlessMassRate,
            ColumnNature::Unknown,
            ColumnNature::ActivationEnergy,
            ColumnNature::PredexFactor,
            ColumnNature::R2,
            ColumnNature::FittedCurve,
        ];
        let origins = [
            ColumnOrigin::Raw,
            ColumnOrigin::PolarsDerived,
            ColumnOrigin::NumericDerived,
            ColumnOrigin::Imported,
        ];

        let synthetic = VirtualTGA {
            time: vec![0.0, 1.0, 2.0],
            temperature: vec![300.0, 301.0, 302.0],
            mass: vec![10.0, 9.9, 9.8],
        };
        let mut dataset = TGADataset::create_from_synthetic_data(&synthetic).unwrap();
        let mut column_names = Vec::with_capacity(units.len());
        for (index, unit) in units.iter().enumerate() {
            let name = format!("metadata_{index}");
            dataset = dataset
                .add_numeric_column(
                    &name,
                    *unit,
                    vec![index as f64; 3].into(),
                    natures[index % natures.len()],
                )
                .unwrap();
            dataset.schema.columns.get_mut(&name).unwrap().origin = origins[index % origins.len()];
            column_names.push(name);
        }

        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id("metadata"))
            .unwrap();
        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        let restored_dataset = &restored.get_experiment_by_id("metadata").unwrap().dataset;

        for (index, name) in column_names.iter().enumerate() {
            let metadata = &restored_dataset.schema.columns[name];
            assert_eq!(metadata.unit, units[index], "unit for {name}");
            assert_eq!(
                metadata.nature,
                natures[index % natures.len()],
                "nature for {name}"
            );
            assert_eq!(
                metadata.origin,
                origins[index % origins.len()],
                "origin for {name}"
            );
        }
    }

    #[test]
    fn typed_series_csv_roundtrip_preserves_null_rows_and_provenance() {
        let synthetic = VirtualTGA {
            time: vec![0.0, 1.0, 2.0, 3.0, 4.0],
            temperature: vec![300.0, 301.0, 302.0, 303.0, 304.0],
            mass: vec![10.0, 9.0, 8.0, 7.0, 6.0],
        };
        let mut dataset = TGADataset::create_from_synthetic_data(&synthetic)
            .unwrap()
            .rolling_mean_as("mass", 2, Some("rolling_mass"))
            .unwrap();
        dataset = dataset
            .add_numeric_column(
                "with_gaps",
                Unit::Unknown,
                vec![1.0; 5].into(),
                ColumnNature::Unknown,
            )
            .unwrap()
            .add_numeric_column(
                "all_null",
                Unit::Unknown,
                vec![0.0; 5].into(),
                ColumnNature::Unknown,
            )
            .unwrap();

        let mut frame = dataset.frame.clone().collect().unwrap();
        frame
            .with_column(
                Series::new(
                    "with_gaps".into(),
                    vec![Some(1.0), None, Some(3.0), None, Some(5.0)],
                )
                .into(),
            )
            .unwrap();
        frame
            .with_column(Series::new("all_null".into(), vec![None::<f64>; 5]).into())
            .unwrap();
        dataset.frame = frame.lazy();
        let expected_metadata = ["rolling_mass", "with_gaps", "all_null"]
            .into_iter()
            .map(|name| {
                let meta = &dataset.schema.columns[name];
                (name, meta.unit, meta.nature, meta.origin)
            })
            .collect::<Vec<_>>();

        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(dataset).with_id("nullable"))
            .unwrap();
        let path = tempfile::NamedTempFile::new().unwrap();
        series.to_csv_series(path.path()).unwrap();
        let restored = TGASeries::from_csv_series(path.path()).unwrap();
        let restored_dataset = &restored.get_experiment_by_id("nullable").unwrap().dataset;
        let restored_frame = restored_dataset.frame.clone().collect().unwrap();

        assert_eq!(restored_frame.height(), 5);
        let rolling = restored_frame
            .column("rolling_mass")
            .unwrap()
            .f64()
            .unwrap();
        assert_eq!(
            rolling.iter().collect::<Vec<_>>(),
            vec![None, Some(9.5), Some(8.5), Some(7.5), Some(6.5)]
        );
        let gaps = restored_frame.column("with_gaps").unwrap().f64().unwrap();
        assert_eq!(
            gaps.iter().collect::<Vec<_>>(),
            vec![Some(1.0), None, Some(3.0), None, Some(5.0)]
        );
        assert_eq!(restored_frame.column("all_null").unwrap().null_count(), 5);
        for (name, unit, nature, origin) in expected_metadata {
            let restored_meta = &restored_dataset.schema.columns[name];
            assert_eq!(restored_meta.unit, unit, "unit for {name}");
            assert_eq!(restored_meta.nature, nature, "nature for {name}");
            assert_eq!(restored_meta.origin, origin, "origin for {name}");
        }

        let provenance = &restored_dataset.schema.columns["rolling_mass"].provenance;
        assert_eq!(provenance.steps.len(), 2);
        assert_eq!(provenance.steps[1].input_columns, vec!["mass"]);
        assert_eq!(provenance.steps[1].output_column, "rolling_mass");
        assert!(
            restored_dataset
                .column_provenance_text("rolling_mass")
                .unwrap()
                .contains("rolling_mean(window=2)")
        );
    }
}
