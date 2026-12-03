#[cfg(test)]
mod tests {

    use crate::Kinetics::experimental_kinetics::exp_engine_api::{
        GoldenPipelineConfig, SavGolConfig, SplineConfig,
    };
    use crate::Kinetics::experimental_kinetics::exp_kinetics_column_manipulation::column_stats;
    use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::*;
    use crate::Kinetics::experimental_kinetics::math::ndarray_statistics::{
        FilterQualityReport, filter_quality_from_arrays,
    };
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
        AffectedColumns, ColumnNature, ColumnOrigin, TGADataset, TGADomainError, Unit,
    };
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset_test::tests::{
        ds_from_csv, make_csv,
    };
    use crate::Kinetics::experimental_kinetics::testing_mod::{
        AdvancedTGAConfig, ExperimentMode, KineticModel, NoiseConfig, NoiseKind, NoiseModel,
        PipelineInvariantTest, SpikeModel, VirtualTGA, VirtualTGAConfig,
    };
    use RustedSciThe::numerical::data_processing::lowess_wrapper::LowessConfig;
    use RustedSciThe::numerical::data_processing::splines::SplineKind;
    use ndarray::Array1;
    use polars::prelude::*;

    fn build_advanced_synthetic_pair(
        mass_noise: Option<NoiseConfig>,
        temp_noise: Option<NoiseConfig>,
        spikes: Option<SpikeModel>,
        seed: u64,
    ) -> (TGADataset, TGADataset) {
        let base_cfg = AdvancedTGAConfig {
            n_points: 1_800,
            dt: 0.5,
            experiment_mode: ExperimentMode::NonIsothermal {
                t0: 360.0,
                heating_rates: vec![6.0],
            },
            kinetic_model: KineticModel::ArrheniusSingle {
                m0: 100.0,
                k0: 1.0e5,
                e: 82_000.0,
                r: 8.314,
            },
            mass_noise: None,
            temp_noise: None,
            spikes: None,
            seed,
        };

        let clean_simulated = VirtualTGA::generate_series(&base_cfg).unwrap();
        let mut noisy_cfg = base_cfg.clone();
        noisy_cfg.mass_noise = mass_noise;
        noisy_cfg.temp_noise = temp_noise;
        noisy_cfg.spikes = spikes;

        let noisy_simulated = VirtualTGA::generate_series(&noisy_cfg).unwrap();

        let clean =
            TGADataset::create_from_synthetic_data(&clean_simulated[0].virtual_tga).unwrap();
        let noisy =
            TGADataset::create_from_synthetic_data(&noisy_simulated[0].virtual_tga).unwrap();
        (clean, noisy)
    }

    fn filter_quality_for_columns(
        reference: &TGADataset,
        candidate: &TGADataset,
        reference_col: &str,
        candidate_col: &str,
    ) -> FilterQualityReport {
        let reference_df = reference.frame.clone().collect().unwrap();
        let candidate_df = candidate.frame.clone().collect().unwrap();

        let reference_values = reference_df.column(reference_col).unwrap().f64().unwrap();
        let candidate_values = candidate_df.column(candidate_col).unwrap().f64().unwrap();

        let mut raw = Vec::new();
        let mut filtered = Vec::new();

        for (reference_value, candidate_value) in
            reference_values.iter().zip(candidate_values.iter())
        {
            if let (Some(raw_value), Some(filtered_value)) = (reference_value, candidate_value) {
                raw.push(raw_value);
                filtered.push(filtered_value);
            }
        }

        filter_quality_from_arrays(
            &Array1::from_vec(raw),
            &Array1::from_vec(filtered),
            reference_col,
            candidate_col,
        )
        .unwrap()
    }

    fn quality_score(report: &FilterQualityReport) -> f64 {
        report.normalized_rmse
            + report.roughness_ratio_1st
            + report.roughness_ratio_2nd
            + (1.0 - report.correlation)
    }

    #[derive(Debug)]
    struct ShapeMetrics {
        signed_bias_fraction: f64,
        normalized_rmse: f64,
        max_error_fraction: f64,
        correlation: f64,
        range_ratio: f64,
    }

    fn shape_metrics(expected: &[f64], actual: &[f64]) -> ShapeMetrics {
        assert_eq!(expected.len(), actual.len());
        assert!(expected.len() >= 3);

        let expected_mean = expected.iter().sum::<f64>() / expected.len() as f64;
        let actual_mean = actual.iter().sum::<f64>() / actual.len() as f64;
        let expected_range = expected.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - expected.iter().copied().fold(f64::INFINITY, f64::min);
        let actual_range = actual.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - actual.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(expected_range.is_finite() && expected_range > 0.0);

        let squared_error = expected
            .iter()
            .zip(actual)
            .map(|(expected, actual)| (actual - expected).powi(2))
            .sum::<f64>();
        let max_error = expected
            .iter()
            .zip(actual)
            .map(|(expected, actual)| (actual - expected).abs())
            .fold(0.0_f64, f64::max);
        let covariance = expected
            .iter()
            .zip(actual)
            .map(|(expected, actual)| (expected - expected_mean) * (actual - actual_mean))
            .sum::<f64>();
        let expected_variance = expected
            .iter()
            .map(|value| (value - expected_mean).powi(2))
            .sum::<f64>();
        let actual_variance = actual
            .iter()
            .map(|value| (value - actual_mean).powi(2))
            .sum::<f64>();

        ShapeMetrics {
            signed_bias_fraction: (actual_mean - expected_mean) / expected_range,
            normalized_rmse: (squared_error / expected.len() as f64).sqrt() / expected_range,
            max_error_fraction: max_error / expected_range,
            correlation: covariance / (expected_variance * actual_variance).sqrt(),
            range_ratio: actual_range / expected_range,
        }
    }

    fn shape_is_preserved(metrics: &ShapeMetrics) -> bool {
        metrics.signed_bias_fraction.abs() <= 0.05
            && metrics.normalized_rmse <= 0.08
            && metrics.max_error_fraction <= 0.15
            && metrics.correlation >= 0.995
            && (0.85..=1.15).contains(&metrics.range_ratio)
    }

    fn transition_matrix_truth(signal: &str, time: f64) -> f64 {
        match signal {
            "mass" => 100.0 - 30.0 / (1.0 + (-(time - 120.0) / 16.0).exp()),
            _ => 300.0 + 0.08 * time + 2.0 / (1.0 + (-(time - 150.0) / 25.0).exp()),
        }
    }

    #[test]
    fn shape_criteria_reject_a_constant_offset_even_when_correlation_is_perfect() {
        let expected = [0.0, 1.0, 2.0, 3.0, 4.0];
        let offset = [2.0, 3.0, 4.0, 5.0, 6.0];
        let metrics = shape_metrics(&expected, &offset);

        assert!((metrics.correlation - 1.0).abs() < 1e-12);
        assert!(metrics.signed_bias_fraction.abs() > 0.05);
        assert!(!shape_is_preserved(&metrics));
    }

    #[derive(Debug)]
    struct SignalFidelity {
        peak_height_error: f64,
        peak_time_error: f64,
        integrated_area_error: f64,
        derivative_rmse: f64,
    }

    fn signal_fidelity(
        reference: &TGADataset,
        candidate: &TGADataset,
        reference_col: &str,
        candidate_col: &str,
    ) -> SignalFidelity {
        let reference_df = reference.frame.clone().collect().unwrap();
        let candidate_df = candidate.frame.clone().collect().unwrap();
        let time = reference_df.column("time").unwrap().f64().unwrap();
        let reference_values = reference_df.column(reference_col).unwrap().f64().unwrap();
        let candidate_time = candidate_df.column("time").unwrap().f64().unwrap();
        let candidate_values = candidate_df.column(candidate_col).unwrap().f64().unwrap();

        assert_eq!(time.len(), candidate_time.len());
        let mut samples = Vec::new();
        for row in 0..time.len() {
            if let (Some(t), Some(candidate_t), Some(expected), Some(actual)) = (
                time.get(row),
                candidate_time.get(row),
                reference_values.get(row),
                candidate_values.get(row),
            ) && t == candidate_t
                && t.is_finite()
                && expected.is_finite()
                && actual.is_finite()
            {
                samples.push((row, t, expected, actual));
            }
        }
        assert!(samples.len() > 2, "too few aligned finite samples");

        let mut expected_area = 0.0;
        let mut actual_area = 0.0;
        let mut squared_derivative_error = 0.0;
        let mut derivative_count = 0usize;
        let mut derivative_samples = Vec::new();
        for pair in samples.windows(2) {
            if pair[1].0 != pair[0].0 + 1 {
                continue;
            }
            let dt = pair[1].1 - pair[0].1;
            assert!(dt > 0.0 && dt.is_finite());
            expected_area += (pair[0].2 + pair[1].2) * 0.5 * dt;
            actual_area += (pair[0].3 + pair[1].3) * 0.5 * dt;
            let expected_rate = (pair[1].2 - pair[0].2) / dt;
            let actual_rate = (pair[1].3 - pair[0].3) / dt;
            squared_derivative_error += (expected_rate - actual_rate).powi(2);
            derivative_count += 1;
            derivative_samples.push(((pair[0].1 + pair[1].1) * 0.5, expected_rate, actual_rate));
        }
        assert!(derivative_count > 0);
        let expected_rate_peak = derivative_samples
            .iter()
            .max_by(|left, right| left.1.abs().total_cmp(&right.1.abs()))
            .unwrap();
        let actual_rate_peak = derivative_samples
            .iter()
            .max_by(|left, right| left.2.abs().total_cmp(&right.2.abs()))
            .unwrap();

        SignalFidelity {
            peak_height_error: (expected_rate_peak.1.abs() - actual_rate_peak.2.abs()).abs(),
            peak_time_error: (expected_rate_peak.0 - actual_rate_peak.0).abs(),
            integrated_area_error: (expected_area - actual_area).abs()
                / expected_area.abs().max(1.0),
            derivative_rmse: (squared_derivative_error / derivative_count as f64).sqrt(),
        }
    }

    fn known_peak_pair(noise: impl Fn(usize) -> f64) -> (TGADataset, TGADataset) {
        let time: Vec<f64> = (0..1201).map(|index| index as f64 * 0.5).collect();
        let clean_mass: Vec<f64> = time
            .iter()
            .map(|time| 100.0 - 35.0 / (1.0 + (-(*time - 300.0) / 35.0).exp()))
            .collect();
        let temperature: Vec<f64> = time.iter().map(|time| 350.0 + 0.1 * time).collect();
        let noisy_mass: Vec<f64> = clean_mass
            .iter()
            .enumerate()
            .map(|(index, mass)| mass + noise(index))
            .collect();
        let clean = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time: time.clone(),
            temperature: temperature.clone(),
            mass: clean_mass,
        })
        .unwrap();
        let noisy = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time,
            temperature,
            mass: noisy_mass,
        })
        .unwrap();
        (clean, noisy)
    }

    fn shuffled_csv_from_make_csv(n_points: usize, seed: u64) -> tempfile::NamedTempFile {
        let source = make_csv(n_points, seed);
        let content = std::fs::read_to_string(source.path()).unwrap();
        let mut lines = content.lines();
        let header = lines.next().unwrap().to_string();
        let mut rows: Vec<String> = lines.map(|line| line.to_string()).collect();
        if rows.len() > 12 {
            rows.swap(10, 11);
            rows.swap(100, 101);
        }

        let shuffled = tempfile::NamedTempFile::new().unwrap();
        let mut text = String::new();
        text.push_str(&header);
        text.push('\n');
        for row in rows {
            text.push_str(&row);
            text.push('\n');
        }
        std::fs::write(shuffled.path(), text).unwrap();
        shuffled
    }

    fn assert_filter_improves_quality(
        label: &str,
        reference: &TGADataset,
        noisy: &TGADataset,
        source_col: &str,
        filtered_col: &str,
        transform: fn(
            TGADataset,
        ) -> Result<
            TGADataset,
            crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
        >,
    ) {
        let raw_report = filter_quality_for_columns(reference, noisy, source_col, source_col);
        let reference_filtered = transform(reference.clone()).unwrap();
        let noisy_filtered = transform(noisy.clone()).unwrap();
        let filtered_report = filter_quality_for_columns(
            &reference_filtered,
            &noisy_filtered,
            filtered_col,
            filtered_col,
        );

        let raw_score = quality_score(&raw_report);
        let filtered_score = quality_score(&filtered_report);

        assert!(
            filtered_score < raw_score,
            "{}: filtered score {:.6} should be smaller than raw score {:.6}",
            label,
            filtered_score,
            raw_score
        );
        assert!(
            filtered_report.roughness_ratio_1st <= raw_report.roughness_ratio_1st * 1.05,
            "{}: first roughness ratio did not improve enough (raw {:.6}, filtered {:.6})",
            label,
            raw_report.roughness_ratio_1st,
            filtered_report.roughness_ratio_1st
        );
    }

    //================================================================================================
    // ROLLING MEAN
    #[test]
    fn rolling_mean_smoothes_signal() {
        let csv = make_csv(100_000, 9876);
        let ds = ds_from_csv(&csv);
        // Use a relatively large window to ensure smoothing effect
        let ds_sm = ds.clone().rolling_mean("mass", 125).unwrap();
        assert_eq!(
            ds_sm.internal_row_ids().unwrap(),
            ds.internal_row_ids().unwrap(),
            "same-frame smoothing must preserve physical row identities"
        );
        let df0 = ds.frame.collect().unwrap();
        let df_smooth = ds_sm.frame.collect().unwrap();

        let m0: Vec<f64> = df0
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let m_smooth: Vec<f64> = df_smooth
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        // lengths equal
        assert_eq!(m0.len(), m_smooth.len());
        // variance should not increase (rough heuristic)
        let mean0 = m0.iter().sum::<f64>() / m0.len() as f64;
        let var0 = m0.iter().map(|v| (v - mean0).powi(2)).sum::<f64>() / m0.len() as f64;
        let mean_smooth = m_smooth.iter().sum::<f64>() / m_smooth.len() as f64;
        let var_smooth = m_smooth
            .iter()
            .map(|v| (v - mean_smooth).powi(2))
            .sum::<f64>()
            / m_smooth.len() as f64;
        println!(
            "mean0 = {}, var0 = {}, mean1 = {}, var1 = {}",
            mean0, var0, mean_smooth, var_smooth
        );
        assert!(var_smooth <= var0 * 1.05); // allow small numerical tolerance
    }

    #[test]
    fn rolling_mean_reports_invalid_input_without_recording_a_mutation() {
        let csv = make_csv(80, 7319);
        let ds = ds_from_csv(&csv);
        let history_len = ds.history_of_operations.vector_of_operations.len();
        let result = ds.clone().rolling_mean("missing_column", 5);
        assert!(result.is_err());

        let invalid_csv = make_csv(80, 7320);
        let invalid_window = ds_from_csv(&invalid_csv).rolling_mean("mass", 0);
        assert!(matches!(
            invalid_window,
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
    }

    #[test]
    fn synchronized_rolling_mean_uses_one_complete_case_mask_and_one_undo_step() {
        let csv = make_csv(12, 7322);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => (0..12).map(|index| index as f64).collect::<Vec<_>>(),
            "mass" => (0..12).map(|index| (index < 4 || index > 5).then_some(index as f64)).collect::<Vec<_>>(),
            "temperature" => (0..12).map(|index| (index != 7).then_some(300.0 + index as f64)).collect::<Vec<_>>()
        )
        .unwrap()
        .lazy();

        let history_before = dataset.history_of_operations.vector_of_operations.len();
        let undo_before = dataset.undo_depth();
        let synchronized = dataset
            .clone()
            .rolling_mean_columns_synchronized_as(
                "time",
                &["mass", "temperature"],
                &[Some("rolling_mass"), Some("rolling_temperature")],
                3,
                Some("rolling_time"),
            )
            .unwrap();
        let frame = synchronized.frame.clone().collect().unwrap();
        let mass = frame.column("rolling_mass").unwrap().f64().unwrap();
        let temperature = frame.column("rolling_temperature").unwrap().f64().unwrap();
        let averaged_time = frame.column("rolling_time").unwrap().f64().unwrap();
        let mass_mask = mass.iter().map(|value| value.is_some()).collect::<Vec<_>>();
        assert_eq!(
            mass_mask,
            temperature
                .iter()
                .map(|value| value.is_some())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            mass_mask,
            averaged_time
                .iter()
                .map(|value| value.is_some())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            mass_mask,
            (0..12)
                .map(|index| [2, 3, 10, 11].contains(&index))
                .collect::<Vec<_>>()
        );
        assert_eq!(mass.get(3), Some(2.0));
        assert_eq!(temperature.get(3), Some(302.0));
        assert_eq!(averaged_time.get(3), Some(2.0));
        assert_eq!(frame.height(), 12);
        assert_eq!(frame.column("mass").unwrap().null_count(), 2);
        assert_eq!(synchronized.schema.time.as_deref(), Some("rolling_time"));
        assert_eq!(synchronized.schema.mass.as_deref(), Some("rolling_mass"));
        assert_eq!(
            synchronized.schema.temperature.as_deref(),
            Some("rolling_temperature")
        );
        assert_eq!(
            synchronized
                .history_of_operations
                .vector_of_operations
                .len(),
            history_before + 1
        );
        assert_eq!(synchronized.undo_depth(), undo_before + 1);

        let mut undo = synchronized.clone();
        undo.undo_last().unwrap();
        assert_eq!(undo.list_of_columns(), dataset.list_of_columns());
        assert_eq!(undo.schema.time, dataset.schema.time);
        assert_eq!(undo.schema.mass, dataset.schema.mass);
        assert_eq!(undo.schema.temperature, dataset.schema.temperature);
    }

    #[test]
    fn synchronized_rolling_mean_rejects_bad_names_and_short_common_runs_atomically() {
        let csv = make_csv(8, 7323);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => (0..8).map(|index| index as f64).collect::<Vec<_>>(),
            "mass" => [Some(1.0), None, Some(3.0), None, Some(5.0), None, Some(7.0), None],
            "temperature" => [Some(300.0), Some(301.0), Some(302.0), Some(303.0), Some(304.0), Some(305.0), Some(306.0), Some(307.0)]
        )
        .unwrap()
        .lazy();
        let columns_before = dataset.list_of_columns();
        let history_before = dataset.history_of_operations.vector_of_operations.len();
        let undo_before = dataset.undo_depth();

        let no_common_window = dataset
            .clone()
            .rolling_mean_columns_synchronized_as(
                "time",
                &["mass", "temperature"],
                &[None, None],
                2,
                None,
            )
            .unwrap_err();
        assert!(
            no_common_window
                .to_string()
                .contains("longest segment has 1 rows")
        );
        let conflicting_name = dataset
            .clone()
            .rolling_mean_columns_synchronized_as(
                "time",
                &["mass", "temperature"],
                &[Some("time"), Some("rolling_temperature")],
                1,
                None,
            )
            .unwrap_err();
        assert!(matches!(
            conflicting_name,
            TGADomainError::ColumnAlreadyExists(_)
        ));
        assert_eq!(dataset.list_of_columns(), columns_before);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            history_before
        );
        assert_eq!(dataset.undo_depth(), undo_before);
    }

    #[test]
    fn null_edge_trim_rejects_unknown_columns_without_mutating_history() {
        let csv = make_csv(80, 7321);
        let ds = ds_from_csv(&csv);
        let history_len = ds.history_of_operations.vector_of_operations.len();
        let result = ds.clone().trim_null_edges_for_columns(&["missing_column"]);
        assert!(
            matches!(&result, Err(TGADomainError::ColumnNotFound(name)) if name == "missing_column"),
            "unexpected trim error: {:?}",
            result.as_ref().err()
        );
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );

        let empty = ds.trim_null_edges_for_columns(&[]);
        assert!(matches!(empty, Err(TGADomainError::InvalidOperation(_))));
    }

    #[test]
    fn null_edge_trim_rejects_disjoint_valid_ranges_without_mutation() {
        let csv = make_csv(4, 7322);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0],
            "mass" => [None, None, Some(8.0), Some(7.0)],
            "temperature" => [Some(300.0), Some(301.0), None, None]
        )
        .unwrap()
        .lazy();
        let history_len = ds.history_of_operations.vector_of_operations.len();
        let undo_depth = ds.undo_depth();

        let result = ds.clone().trim_null_edges();

        assert!(matches!(result, Err(TGADomainError::InvalidOperation(_))));
        assert_eq!(ds.frame.clone().collect().unwrap().height(), 4);
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
        assert_eq!(ds.undo_depth(), undo_depth);

        let result = ds
            .clone()
            .trim_null_edges_for_columns(&["mass", "temperature"]);
        assert!(matches!(result, Err(TGADomainError::InvalidOperation(_))));
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
        assert_eq!(ds.undo_depth(), undo_depth);

        let mut all_null = ds.clone();
        all_null.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0],
            "mass" => [None::<f64>, None, None, None],
            "temperature" => [300.0, 301.0, 302.0, 303.0]
        )
        .unwrap()
        .lazy();
        assert!(matches!(
            all_null.trim_null_edges(),
            Err(TGADomainError::InvalidOperation(_))
        ));
    }

    #[test]
    fn targeted_null_edge_trim_ignores_unrelated_columns_and_logs_row_impact() {
        let csv = make_csv(5, 7323);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0, 4.0],
            "mass" => [None, Some(9.0), Some(8.0), Some(7.0), Some(6.0)],
            "unrelated" => [Some(1.0), Some(2.0), None, None, None]
        )
        .unwrap()
        .lazy();
        ds.data_lineage = Default::default();
        ds.initialize_row_identity().unwrap();

        let trimmed = ds
            .trim_null_edges_for_columns(&["mass"])
            .expect("targeted trim should retain rows supported by mass");
        let frame = trimmed.frame.collect().unwrap();

        assert_eq!(frame.height(), 4);
        assert_eq!(
            frame.column("time").unwrap().f64().unwrap().get(0),
            Some(1.0)
        );
        assert_eq!(frame.column("unrelated").unwrap().null_count(), 3);
        let record = trimmed
            .history_of_operations
            .vector_of_operations
            .last()
            .unwrap();
        assert!(matches!(&record.affected_columns, AffectedColumns::All));
    }

    #[test]
    fn smooth_columns_defaults_to_new_column_and_records_provenance() {
        let csv = make_csv(1200, 2024);
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .smooth_columns(&["mass"], SmoothStrategy::RollingMean { window: 21 })
            .unwrap();

        let df = ds2.frame.clone().collect().unwrap();
        assert!(df.column("mass").is_ok());
        assert!(df.column("rolling_mass").is_ok());

        let provenance = ds2.column_provenance_text("rolling_mass").unwrap();
        assert!(provenance.contains("raw("));
        assert!(provenance.contains("rolling_mean(window=21)"));
    }

    #[test]
    fn provenance_chain_keeps_previous_steps_when_transforming_again() {
        let csv = make_csv(1200, 2025);
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .smooth_columns(&["mass"], SmoothStrategy::RollingMean { window: 15 })
            .unwrap()
            .trim_null_edges()
            .unwrap();
        let ds3 = ds2
            .lowess_filter_column_as("rolling_mass", 0.2, Some("mass_lowess"))
            .unwrap();

        let provenance = ds3.column_provenance_text("mass_lowess").unwrap();
        assert!(provenance.contains("raw("));
        assert!(provenance.contains("rolling_mean(window=15)"));
        assert!(provenance.contains("lowess(frac=0.2)"));
        let steps = &ds3.schema.columns["mass_lowess"].provenance.steps;
        assert_eq!(steps[0].output_column, "mass");
        assert_eq!(steps[1].output_column, "rolling_mass");
        assert_eq!(steps[2].input_columns, vec!["rolling_mass"]);
        assert_eq!(steps[2].output_column, "mass_lowess");
    }
    //================================================================================================
    //              HAMPEL/MAD
    #[test]
    fn hampel_filter_replace_with_median() {
        use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::HampelStrategy;
        let csv = make_csv(1000, 777);
        let mut ds = ds_from_csv(&csv);
        let lineage_before = ds.data_lineage().clone();

        // Add artificial outliers
        let df = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        mass[100] = mass[100] * 10.0; // outlier
        mass[500] = mass[500] * 0.1; // outlier

        ds.frame = ds.frame.with_column(Series::new("mass".into(), mass).lit());

        let ds_filtered = ds
            .hampel_filter("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap();
        let df_filtered = ds_filtered.frame.clone().collect().unwrap();

        assert_eq!(df_filtered.height(), df.height());
        assert!(df_filtered.column("mass").is_ok());
        assert_eq!(ds_filtered.data_lineage(), &lineage_before);
    }

    #[test]
    fn sg_filter_records_history_and_can_be_undone() {
        let csv = make_csv(200, 991);
        let ds = ds_from_csv(&csv);
        let before = ds.frame.clone().collect().unwrap();
        let mut filtered = ds
            .sg_filter_column_as("mass", 11, 3, 0, 1.0, Some("sg_mass_audit"))
            .unwrap();

        assert!(
            filtered
                .list_of_columns()
                .contains(&"sg_mass_audit".to_string())
        );
        assert!(
            filtered
                .history_of_operations
                .vector_of_operations
                .iter()
                .any(|op| { op.operation_name == "sg_filter_column" })
        );
        filtered.undo_last().unwrap();
        let after_undo = filtered.frame.clone().collect().unwrap();
        assert!(
            !filtered
                .list_of_columns()
                .contains(&"sg_mass_audit".to_string())
        );
        assert_eq!(before.shape(), after_undo.shape());
    }

    #[test]
    fn other_smoothing_and_resampling_paths_record_history_and_support_undo() {
        let csv = make_csv(240, 994);
        let mut ds = ds_from_csv(&csv);
        ds.frame = ds.frame.collect().unwrap().lazy();

        let mut rolling = ds
            .clone()
            .rolling_mean_as("mass", 9, Some("rolling_mass_audit"))
            .unwrap();
        assert!(rolling.can_undo());
        assert!(
            rolling
                .history_of_operations
                .vector_of_operations
                .iter()
                .any(|op| op.operation_name == "rolling_mean")
        );
        rolling.undo_last().unwrap();
        assert!(
            !rolling
                .list_of_columns()
                .contains(&"rolling_mass_audit".to_string())
        );

        let mut lowess = ds
            .clone()
            .lowess_filter_column_as("mass", 0.2, Some("lowess_mass_audit"))
            .unwrap();
        assert!(
            lowess
                .history_of_operations
                .vector_of_operations
                .iter()
                .any(|op| op.operation_name == "lowess_filter")
        );
        lowess.undo_last().unwrap();
        assert!(
            !lowess
                .list_of_columns()
                .contains(&"lowess_mass_audit".to_string())
        );

        let mut spline = ds
            .clone()
            .spline_resample_columns_as(
                "time",
                "time_spline_audit",
                &["mass"],
                &[Some("mass_spline_audit")],
                120,
                SplineKind::Linear,
            )
            .unwrap();
        assert!(
            spline
                .history_of_operations
                .vector_of_operations
                .iter()
                .any(|op| op.operation_name == "spline_resample")
        );
        spline.undo_last().unwrap();
        assert!(
            !spline
                .list_of_columns()
                .contains(&"mass_spline_audit".to_string())
        );
        assert!(
            !spline
                .list_of_columns()
                .contains(&"time_spline_audit".to_string())
        );

        let mut lsq = ds
            .lsq_spline_resample_columns_as(
                "time",
                "time_lsq_audit",
                &["mass"],
                &[Some("mass_lsq_audit")],
                120,
                3,
                12,
                RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
            )
            .unwrap();
        assert!(
            lsq.history_of_operations
                .vector_of_operations
                .iter()
                .any(|op| op.operation_name == "lsq_spline_resample")
        );
        lsq.undo_last().unwrap();
        assert!(
            !lsq.list_of_columns()
                .contains(&"mass_lsq_audit".to_string())
        );
        assert!(
            !lsq.list_of_columns()
                .contains(&"time_lsq_audit".to_string())
        );
    }

    #[test]
    fn filter_rejects_output_name_used_by_another_column() {
        let csv = make_csv(200, 992);
        let ds = ds_from_csv(&csv);
        let result = ds.sg_filter_column_as("mass", 11, 3, 0, 1.0, Some("temperature"));
        assert!(result.is_err());
    }

    #[test]
    fn resample_all_columns_evaluates_at_the_requested_grid() {
        let x = vec![0.0, 1.0, 2.0, 3.0];
        let y = x.iter().map(|value| 2.0 * value + 1.0).collect::<Vec<_>>();
        let df = DataFrame::new(
            4,
            vec![
                Series::new("time".into(), x).into(),
                Series::new("mass".into(), y).into(),
            ],
        )
        .unwrap();
        let requested = [0.0, 0.5, 2.5, 3.0];

        let sampled = resample_all_columns(&df, "time", &requested, SplineKind::Linear).unwrap();
        let sampled_time: Vec<f64> = sampled
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let sampled_mass: Vec<f64> = sampled
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert_eq!(sampled_time, requested);
        assert_eq!(sampled_mass, vec![1.0, 2.0, 6.0, 7.0]);

        assert!(matches!(
            resample_all_columns(&df, "time", &[-0.1, 1.0], SplineKind::Linear),
            Err(TGADomainError::OutOfRange)
        ));
        assert!(matches!(
            resample_all_columns(&df, "time", &requested, SplineKind::Bezier(f64::NAN)),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));

        let gap_df = DataFrame::new(
            5,
            vec![
                Series::new(
                    "time".into(),
                    [Some(0.0), Some(1.0), Some(2.0), Some(3.0), Some(4.0)],
                )
                .into(),
                Series::new(
                    "mass".into(),
                    [Some(0.0), Some(1.0), None, Some(9.0), Some(16.0)],
                )
                .into(),
            ],
        )
        .unwrap();
        let gap_sampled = resample_all_columns(
            &gap_df,
            "time",
            &[0.0, 1.0, 2.0, 3.0, 4.0],
            SplineKind::Linear,
        )
        .unwrap();
        assert_eq!(gap_sampled.column("time").unwrap().null_count(), 1);
        assert_eq!(gap_sampled.column("mass").unwrap().null_count(), 1);
        assert_eq!(
            gap_sampled.column("time").unwrap().f64().unwrap().get(2),
            None
        );
        assert_eq!(
            gap_sampled.column("mass").unwrap().f64().unwrap().get(2),
            None
        );
    }

    #[test]
    fn window_filters_reject_invalid_parameters_without_panicking() {
        let csv = make_csv(20, 993);
        let ds = ds_from_csv(&csv);
        assert!(matches!(
            ds.clone()
                .hampel_filter("mass", 0, 3.0, HampelStrategy::ReplaceWithMedian),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));
        let oversized_window =
            ds.clone()
                .hampel_filter("mass", usize::MAX, 3.0, HampelStrategy::ReplaceWithMedian);
        assert!(
            matches!(
                &oversized_window,
                Err(TGADomainError::InvalidFilterParameters { .. })
            ),
            "unexpected oversized-window result: {oversized_window:?}"
        );
        assert!(ds.clone().sg_filter_column("mass", 10, 3, 0, 1.0).is_err());
        assert!(matches!(
            ds.clone().rolling_mean("mass", usize::MAX),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));
    }

    #[test]
    fn preprocessing_errors_include_operation_and_column_context() {
        let csv = make_csv(30, 994);
        let ds = ds_from_csv(&csv);

        let sg_error = ds
            .clone()
            .sg_filter_column_as("mass", 3, 2, 0, 1.0, Some("sg_mass"))
            .unwrap_err();
        let sg_message = sg_error.to_string();
        assert!(sg_message.contains("sg_filter_column"));
        assert!(sg_message.contains("column 'mass'"));
        assert!(!sg_message.contains("OperationContext"));
        assert!(matches!(
            sg_error,
            TGADomainError::OperationContext {
                operation,
                column: Some(column),
                source,
                ..
            } if operation == "sg_filter_column"
                && column == "mass"
                && matches!(*source, TGADomainError::InvalidFilterParameters { .. })
        ));

        let lowess_error = ds
            .clone()
            .lowess_filter_column_as("mass", f64::NAN, Some("lowess_mass"))
            .unwrap_err();
        assert!(matches!(
            lowess_error,
            TGADomainError::OperationContext {
                operation,
                column: Some(column),
                source,
                ..
            } if operation == "lowess_filter_column"
                && column == "mass"
                && matches!(*source, TGADomainError::InvalidFilterParameters { .. })
        ));

        let output_name_error = ds
            .lowess_filter_column_as("mass", 0.2, Some("temperature"))
            .unwrap_err();
        assert!(matches!(
            output_name_error,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));
    }

    #[test]
    fn filters_have_explicit_and_consistent_null_and_edge_behavior() {
        let csv = make_csv(30, 9941);
        let mut ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<Option<f64>> = frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect();
        mass[10] = None;
        frame
            .with_column(Series::new("mass".into(), mass.clone()).into())
            .unwrap();
        ds.frame = frame.lazy();

        let rolling = ds
            .clone()
            .rolling_mean_as("mass", 3, Some("rolling_mass"))
            .unwrap();
        let rolling_frame = rolling.frame.collect().unwrap();
        assert_eq!(rolling_frame.height(), 30);
        let rolling_values = rolling_frame.column("rolling_mass").unwrap().f64().unwrap();
        let null_rows: Vec<usize> = rolling_values
            .iter()
            .enumerate()
            .filter_map(|(index, value)| value.is_none().then_some(index))
            .collect();
        assert_eq!(null_rows, vec![0, 1, 10, 11, 12]);

        let hampel_default = ds
            .clone()
            .hampel_filter_as(
                "mass",
                3,
                3.0,
                HampelStrategy::ReplaceWithMedian,
                Some("hampel_mass"),
            )
            .unwrap();
        let hampel_default_frame = hampel_default.frame.collect().unwrap();
        assert_eq!(
            hampel_default_frame
                .column("hampel_mass")
                .unwrap()
                .null_count(),
            1
        );
        let hampel = ds
            .clone()
            .hampel_filter_null_safe_as(
                "mass",
                3,
                3.0,
                HampelStrategy::ReplaceWithMedian,
                Some("hampel_mass"),
            )
            .unwrap();
        let hampel_frame = hampel.frame.collect().unwrap();
        let hampel_values = hampel_frame.column("hampel_mass").unwrap().f64().unwrap();
        assert_eq!(hampel_values.null_count(), 1);
        assert_eq!(hampel_values.get(0), mass[0]);
        assert_eq!(hampel_values.get(29), mass[29]);

        let sg = ds
            .clone()
            .sg_filter_column_as("mass", 5, 2, 0, 1.0, Some("sg_mass"))
            .unwrap();
        let sg_values = sg
            .frame
            .collect()
            .unwrap()
            .column("sg_mass")
            .unwrap()
            .f64()
            .unwrap()
            .clone();
        assert_eq!(sg_values.len(), mass.len());
        assert_eq!(
            sg_values.null_count(),
            mass.iter().filter(|v| v.is_none()).count()
        );
        assert_eq!(sg_values.get(10), None);
        let lowess = ds
            .clone()
            .lowess_filter_column_as("mass", 0.2, Some("lowess_mass"))
            .unwrap();
        let lowess_values = lowess
            .frame
            .collect()
            .unwrap()
            .column("lowess_mass")
            .unwrap()
            .f64()
            .unwrap()
            .clone();
        assert_eq!(lowess_values.len(), mass.len());
        assert_eq!(lowess_values.get(10), None);
        let spline_after_nulls = ds
            .spline_resample_columns_as(
                "time",
                "time_spline",
                &["mass"],
                &[Some("mass_spline")],
                20,
                SplineKind::Linear,
            )
            .unwrap();
        let spline_df = spline_after_nulls.frame.collect().unwrap();
        assert_eq!(spline_df.height(), 30);
        assert!(spline_df.column("mass_spline").unwrap().null_count() >= 10);
    }

    #[test]
    fn resampling_rejects_oversized_grids_and_conflicting_output_names() {
        let csv = make_csv(40, 995);
        let ds = ds_from_csv(&csv);

        assert!(
            ds.clone()
                .spline_resample_columns_as(
                    "time",
                    "new_time",
                    &["mass"],
                    &[Some("spline_mass")],
                    41,
                    SplineKind::Linear,
                )
                .is_err()
        );

        assert!(
            ds.clone()
                .spline_resample_columns_as(
                    "time",
                    "new_time",
                    &["mass", "temperature"],
                    &[Some("duplicate"), Some("duplicate")],
                    20,
                    SplineKind::Linear,
                )
                .is_err()
        );

        assert!(
            ds.clone()
                .lsq_spline_resample_columns_as(
                    "time",
                    "new_time",
                    &["mass"],
                    &[Some("lsq_mass")],
                    41,
                    3,
                    10,
                    RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
                )
                .is_err()
        );

        assert!(
            ds.clone()
                .lsq_spline_resample_columns_as(
                    "time",
                    "time_degree",
                    &["mass"],
                    &[Some("mass_degree")],
                    20,
                    40,
                    0,
                    RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
                )
                .is_err()
        );

        assert!(
            ds.clone()
                .lsq_spline_resample_columns_as(
                    "time",
                    "time_knots",
                    &["mass"],
                    &[Some("mass_knots")],
                    20,
                    3,
                    100,
                    RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
                )
                .is_err()
        );

        assert!(
            ds.lsq_spline_resample_columns_as(
                "time",
                "new_time",
                &["mass"],
                &[Some("temperature")],
                20,
                3,
                10,
                RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
            )
            .is_err()
        );
    }

    #[test]
    fn hampel_filter_drop_outliers() {
        use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::HampelStrategy;
        let csv = make_csv(200, 888);
        let mut ds = ds_from_csv(&csv);

        let df = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        mass[50] = mass[50] * 20.0; // strong outlier

        ds.frame = ds.frame.with_column(Series::new("mass".into(), mass).lit());

        let ds_filtered = ds
            .hampel_filter("mass", 7, 2.0, HampelStrategy::Drop)
            .unwrap();
        let df_filtered = ds_filtered.frame.collect().unwrap();

        assert!(df_filtered.height() < df.height());
    }

    #[test]
    fn tga_hampel_replace_keeps_length_and_damps_outliers() {
        let csv = make_csv(1000, 777);
        let mut ds = ds_from_csv(&csv);

        // eager modification (SAFE)
        let mut df = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();

        let original = mass[100];
        mass[100] *= 10.0;

        df.replace("mass", Column::new("mass".into(), mass))
            .unwrap();
        ds.frame = df.clone().lazy();

        let ds2 = ds
            .hampel_filter_null_safe("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap();

        let df2 = ds2.frame.collect().unwrap();

        assert_eq!(df2.height(), df.height());

        let filtered = df2.column("mass").unwrap().f64().unwrap().get(100).unwrap();

        assert!(filtered < original * 2.0);
    }

    #[test]
    fn tga_hampel_drop_reduces_rows_consistently() {
        let csv = make_csv(300, 888);
        let mut ds = ds_from_csv(&csv);

        let mut df = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();

        mass[50] *= 20.0;

        df.replace("mass", Column::new("mass".into(), mass))
            .unwrap();
        ds.frame = df.clone().lazy();

        let ds2 = ds
            .hampel_filter_null_safe("mass", 7, 2.0, HampelStrategy::Drop)
            .unwrap();

        let df2 = ds2.frame.collect().unwrap();

        assert!(df2.height() < df.height());

        // column alignment invariant
        assert_eq!(
            df2.column("time").unwrap().len(),
            df2.column("mass").unwrap().len()
        );
    }
    //==========================================================================
    // SAVITSKY-GOLAY
    #[test]
    fn tga_sg_filter_smooths_mass() {
        let csv = make_csv(500, 42);
        let ds = ds_from_csv(&csv);

        let ds2 = ds.sg_filter_column("mass", 11, 3, 0, 1.0).unwrap();

        let df = ds2.frame.collect().unwrap();

        let mass = df.column("mass").unwrap().f64().unwrap();

        let roughness: f64 = mass
            .into_no_null_iter()
            .collect::<Vec<_>>()
            .windows(2)
            .map(|w| (w[1] - w[0]).abs())
            .sum();

        assert!(roughness.is_finite());
    }

    #[test]
    fn hampel_drop_preflight_matches_rows_removed_from_every_column() {
        let mut mass = vec![10.0; 31];
        mass[15] = 40.0;
        let synthetic = VirtualTGA {
            time: (0..31).map(|index| index as f64).collect(),
            temperature: (0..31).map(|index| 300.0 + index as f64).collect(),
            mass,
        };
        let dataset = TGADataset::create_from_synthetic_data(&synthetic).unwrap();
        let expected_removed = dataset.hampel_drop_count("mass", 5, 3.0).unwrap();
        assert_eq!(expected_removed, 1);
        assert_eq!(dataset.frame().clone().collect().unwrap().height(), 31);

        let dropped = dataset
            .clone()
            .hampel_filter_as("mass", 5, 3.0, HampelStrategy::Drop, Some("mass_hampel"))
            .unwrap();
        let frame = dropped.frame().clone().collect().unwrap();
        assert_eq!(frame.height(), 31 - expected_removed);
        assert_eq!(frame.column("time").unwrap().len(), frame.height());
        assert_eq!(frame.column("temperature").unwrap().len(), frame.height());
        assert_eq!(frame.column("mass").unwrap().len(), frame.height());
        assert_eq!(frame.column("mass_hampel").unwrap().len(), frame.height());

        let mut gapped = dataset.clone();
        let mut gapped_frame = gapped.frame.clone().collect().unwrap();
        let mut gapped_mass = gapped_frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        gapped_mass[12..18].fill(None);
        gapped_mass[25] = Some(40.0);
        gapped_frame
            .with_column(Series::new("mass".into(), gapped_mass).into())
            .unwrap();
        gapped.frame = gapped_frame.lazy();
        let gapped_expected = gapped.hampel_drop_count("mass", 5, 3.0).unwrap();
        assert_eq!(gapped_expected, 1);
        let gapped_dropped = gapped
            .clone()
            .hampel_filter_as("mass", 5, 3.0, HampelStrategy::Drop, Some("mass_hampel"))
            .unwrap();
        let gapped_result = gapped_dropped.frame().clone().collect().unwrap();
        assert_eq!(gapped_result.height(), 31 - gapped_expected);
        assert_eq!(gapped_result.column("mass").unwrap().null_count(), 6);
    }

    #[test]
    fn hampel_drop_rejects_resampled_mixed_grid_without_mutating_dataset() {
        let dataset = ds_from_csv(&make_csv(240, 9941))
            .lsq_spline_resample_columns_as(
                "time",
                "time_lsq",
                &["mass"],
                &[Some("mass_lsq")],
                120,
                3,
                12,
                RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
            )
            .unwrap();
        let before = dataset.frame().clone().collect().unwrap();
        let columns_before = dataset.list_of_columns();
        let history_before = dataset.history_of_operations.vector_of_operations.len();
        let undo_depth_before = dataset.undo_depth();

        let err = dataset
            .clone()
            .hampel_filter_as("mass_lsq", 5, 3.0, HampelStrategy::Drop, Some("mass_drop"))
            .unwrap_err();

        assert!(
            err.to_string()
                .contains("Hampel Drop removes complete dataframe rows")
        );
        assert_eq!(dataset.list_of_columns(), columns_before);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            history_before
        );
        assert_eq!(dataset.undo_depth(), undo_depth_before);
        let after = dataset.frame().clone().collect().unwrap();
        assert_eq!(before.shape(), after.shape());
        assert_eq!(
            before.column("time").unwrap(),
            after.column("time").unwrap()
        );
        assert_eq!(
            before.column("mass").unwrap(),
            after.column("mass").unwrap()
        );
    }

    #[test]
    fn hampel_drop_rejects_nulls_in_bound_time_before_recording_operation() {
        let csv = make_csv(80, 9942);
        let mut dataset = ds_from_csv(&csv);
        let mut frame = dataset.frame.clone().collect().unwrap();
        let mut times = frame
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        times[20] = None;
        frame
            .with_column(Series::new("time".into(), times).into())
            .unwrap();
        dataset.frame = frame.lazy();
        let history_before = dataset.history_of_operations.vector_of_operations.len();
        let undo_depth_before = dataset.undo_depth();

        let err = dataset
            .clone()
            .hampel_filter_as("mass", 5, 3.0, HampelStrategy::Drop, Some("mass_drop"))
            .unwrap_err();

        assert!(
            err.to_string()
                .contains("Hampel Drop removes complete dataframe rows")
        );
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            history_before
        );
        assert_eq!(dataset.undo_depth(), undo_depth_before);
        assert!(!dataset.list_of_columns().contains(&"mass_drop".to_string()));
    }

    #[test]
    fn sg_derivative_keeps_source_binding_and_records_rate_metadata() {
        let time = (0..31).map(|index| index as f64).collect::<Vec<_>>();
        let synthetic = VirtualTGA {
            temperature: time.iter().map(|t| 400.0 + 2.0 * t).collect(),
            mass: time.iter().map(|t| 100.0 - 0.5 * t).collect(),
            time,
        };
        let dataset = TGADataset::create_from_synthetic_data(&synthetic).unwrap();
        let original_mass = dataset.column_as_array1("mass").unwrap();

        let differentiated = dataset
            .sg_filter_column_as("mass", 5, 2, 1, 1.0, Some("mass_rate_sg"))
            .unwrap();
        assert_eq!(differentiated.schema.mass.as_deref(), Some("mass"));
        assert_eq!(differentiated.schema.dm_dt.as_deref(), Some("mass_rate_sg"));
        assert_eq!(
            differentiated.schema.columns["mass"].nature,
            ColumnNature::Mass
        );
        assert_eq!(differentiated.schema.columns["mass"].unit, Unit::Milligram);
        assert_eq!(
            differentiated.schema.columns["mass_rate_sg"].nature,
            ColumnNature::MassRate
        );
        assert_eq!(
            differentiated.schema.columns["mass_rate_sg"].unit,
            Unit::MilligramPerSecond
        );
        assert!(matches!(
            differentiated.schema.columns["mass_rate_sg"]
            .provenance
            .steps
            .last()
            .unwrap()
            .quality
            .as_ref()
            .map(|quality| &quality.status),
            Some(crate::Kinetics::experimental_kinetics::column_provenance::QualityStatus::NotApplicable(_))
        ));
        assert_eq!(
            differentiated.column_as_array1("mass").unwrap(),
            original_mass
        );

        let converted = differentiated
            .conversion_from_column("mass", 0.0, 30.0, "eta_from_raw_mass")
            .unwrap();
        let expected_initial_mass = original_mass.mean().unwrap();
        let expected_eta = 1.0 - original_mass[15] / expected_initial_mass;
        let actual_eta = converted.column_as_array1("eta_from_raw_mass").unwrap();
        assert!((actual_eta[15] - expected_eta).abs() < 1e-12);

        let differentiated_temperature = converted
            .sg_filter_column_as("temperature", 5, 2, 1, 1.0, Some("temperature_rate_sg"))
            .unwrap();
        assert_eq!(
            differentiated_temperature.schema.temperature.as_deref(),
            Some("temperature")
        );
        assert_eq!(
            differentiated_temperature.schema.dT_dt.as_deref(),
            Some("temperature_rate_sg")
        );
        assert_eq!(
            differentiated_temperature.schema.columns["temperature_rate_sg"].nature,
            ColumnNature::TemperatureRate
        );
        assert_eq!(
            differentiated_temperature.schema.columns["temperature_rate_sg"].unit,
            Unit::KelvinPerSecond
        );

        let csv = tempfile::NamedTempFile::new().unwrap();
        differentiated_temperature
            .to_csv_with_units(csv.path())
            .unwrap();
        let restored = TGADataset::from_csv_with_units(csv.path()).unwrap();
        assert_eq!(restored.schema.mass.as_deref(), Some("mass"));
        assert_eq!(
            restored.schema.dT_dt.as_deref(),
            Some("temperature_rate_sg")
        );
        assert_eq!(
            restored.schema.columns["temperature_rate_sg"].nature,
            ColumnNature::TemperatureRate
        );
        assert_eq!(
            restored.schema.columns["temperature_rate_sg"].unit,
            Unit::KelvinPerSecond
        );
    }

    #[test]
    fn sg_derivative_rejects_in_place_overwrite() {
        let synthetic = VirtualTGA {
            time: (0..11).map(|index| index as f64).collect(),
            temperature: vec![500.0; 11],
            mass: (0..11).map(|index| 10.0 - index as f64).collect(),
        };
        let dataset = TGADataset::create_from_synthetic_data(&synthetic).unwrap();
        let error = dataset
            .sg_filter_column_as("mass", 5, 2, 1, 1.0, Some("mass"))
            .unwrap_err();
        assert!(error.to_string().contains("separate output column"));
    }

    #[test]
    fn lowess_filter_column_overwrites_column() {
        let csv = make_csv(800, 903);
        let ds = ds_from_csv(&csv);

        let df0 = ds.frame.clone().collect().unwrap();
        let m0: Vec<f64> = df0
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let rough0: f64 = m0.windows(2).map(|w| (w[1] - w[0]).abs()).sum();

        let ds2 = ds.lowess_filter_column("mass", 0.2).unwrap();
        let df2 = ds2.frame.collect().unwrap();

        assert_eq!(df2.height(), df0.height());
        assert_eq!(df2.column("mass").unwrap().null_count(), 0);

        let m1: Vec<f64> = df2
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let rough1: f64 = m1.windows(2).map(|w| (w[1] - w[0]).abs()).sum();
        assert!(rough1 <= rough0 * 1.05);
    }

    #[test]
    fn lowess_smooth_columns_as_adds_named_columns() {
        let csv = make_csv(700, 91011);
        let ds = ds_from_csv(&csv);
        let source_row_ids = ds.internal_row_ids().unwrap();

        let ds2 = ds
            .lowess_smooth_columns_as(
                "time",
                &["mass", "temperature"],
                &[Some("mass_lowess"), Some("temperature_lowess")],
                LowessConfig {
                    fraction: 0.25,
                    ..LowessConfig::default()
                },
            )
            .unwrap();

        assert_eq!(
            ds2.internal_row_ids().unwrap(),
            source_row_ids,
            "same-frame LOWESS must preserve physical row identities"
        );

        let df = ds2.frame.collect().unwrap();
        assert!(df.column("mass_lowess").is_ok());
        assert!(df.column("temperature_lowess").is_ok());
        assert_eq!(df.column("mass_lowess").unwrap().len(), df.height());
        assert_eq!(df.column("temperature_lowess").unwrap().len(), df.height());
        assert_eq!(df.column("mass_lowess").unwrap().null_count(), 0);
        assert_eq!(df.column("temperature_lowess").unwrap().null_count(), 0);
    }

    #[test]
    fn lowess_rejects_non_monotone_x_without_mutating_dataset() {
        let csv = make_csv(40, 91012);
        let mut ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut time = frame
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect::<Vec<_>>();
        time.swap(18, 19);
        frame
            .with_column(Series::new("time".into(), time).into())
            .unwrap();
        ds.frame = frame.lazy();

        let history_len = ds.history_of_operations.vector_of_operations.len();
        let error = ds
            .clone()
            .lowess_smooth_column_as("time", "mass", Some("lowess_mass"), LowessConfig::default())
            .unwrap_err();

        assert!(error.to_string().contains("strictly increasing"));
        let bound_time_error = ds
            .clone()
            .lowess_filter_column_as("mass", 0.2, Some("bound_time_lowess"))
            .unwrap_err();
        assert!(bound_time_error.to_string().contains("strictly increasing"));
        let frame_after = ds.frame.clone().collect().unwrap();
        assert!(frame_after.column("lowess_mass").is_err());
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
    }

    #[test]
    fn smooth_strategy_lowess_path_works() {
        let csv = make_csv(600, 314159);
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .smooth_columns(&["mass"], SmoothStrategy::Lowess { frac: 0.3 })
            .unwrap();

        let df = ds2.frame.collect().unwrap();
        assert!(df.column("mass").is_ok());
        assert_eq!(df.column("mass").unwrap().null_count(), 0);
    }

    fn rolling_mean_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.rolling_mean_as("mass", 21, Some("rolling_mass"))
    }

    fn hampel_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.hampel_filter_null_safe_as(
            "mass",
            11,
            3.0,
            HampelStrategy::ReplaceWithMedian,
            Some("hampel_mass"),
        )
    }

    #[test]
    fn hampel_rejects_when_every_non_null_segment_is_shorter_than_window() {
        let csv = make_csv(7, 7324);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            "mass" => [Some(10.0), Some(9.0), None, Some(8.0), Some(7.0), None, Some(6.0)],
            "temperature" => [300.0, 301.0, 302.0, 303.0, 304.0, 305.0, 306.0]
        )
        .unwrap()
        .lazy();
        ds.data_lineage = Default::default();
        ds.initialize_row_identity().unwrap();
        let history_len = ds.history_of_operations.vector_of_operations.len();
        let undo_depth = ds.undo_depth();

        let result = ds.clone().hampel_filter_null_safe_as(
            "mass",
            3,
            3.0,
            HampelStrategy::ReplaceWithMedian,
            Some("hampel_mass"),
        );

        assert!(matches!(
            result,
            Err(TGADomainError::OperationContext { source, .. })
                if matches!(*source, TGADomainError::InvalidFilterParameters { .. })
        ));
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
        assert_eq!(ds.undo_depth(), undo_depth);
        assert!(
            ds.frame
                .clone()
                .collect()
                .unwrap()
                .column("hampel_mass")
                .is_err()
        );
    }

    fn sg_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.sg_filter_column_as("mass", 15, 3, 0, 1.0, Some("sg_mass"))
    }

    fn lowess_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.lowess_filter_column_as("mass", 0.2, Some("lowess_mass"))
    }

    fn rolling_mean_temperature(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.rolling_mean_as("temperature", 21, Some("rolling_temperature"))
    }

    fn hampel_temperature(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.hampel_filter_null_safe_as(
            "temperature",
            11,
            3.0,
            HampelStrategy::ReplaceWithMedian,
            Some("hampel_temperature"),
        )
    }

    fn sg_temperature(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.sg_filter_column_as("temperature", 15, 3, 0, 1.0, Some("sg_temperature"))
    }

    fn lowess_temperature(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.lowess_filter_column_as("temperature", 0.2, Some("lowess_temperature"))
    }

    #[test]
    fn smoothing_filters_improve_mass_quality_on_synthetic_noise() {
        let (clean, noisy) = build_advanced_synthetic_pair(
            Some(NoiseConfig {
                kind: NoiseKind::Gaussian { sigma: 0.45 },
            }),
            Some(NoiseConfig {
                kind: NoiseKind::Drift { slope: 0.0009 },
            }),
            Some(SpikeModel {
                probability: 0.02,
                amplitude: 1.8,
            }),
            20240621,
        );

        let scenarios: &[(
            &str,
            &str,
            fn(
                TGADataset,
            ) -> Result<
                TGADataset,
                crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
            >,
        )] = &[
            ("rolling mean", "rolling_mass", rolling_mean_mass),
            ("hampel", "hampel_mass", hampel_mass),
            ("savitzky-golay", "sg_mass", sg_mass),
            ("lowess", "lowess_mass", lowess_mass),
        ];

        for (label, filtered_col, transform) in scenarios {
            assert_filter_improves_quality(label, &clean, &noisy, "mass", filtered_col, *transform);
        }
    }

    #[test]
    fn smoothing_filters_preserve_peak_area_and_derivative_against_clean_signal() {
        let (clean, noisy) = known_peak_pair(|index| {
            let periodic_noise = 0.25 * (index as f64 * 0.37).sin();
            let impulse = if index == 215 || index == 870 {
                1.0
            } else {
                0.0
            };
            periodic_noise + impulse
        });
        let raw_fidelity = signal_fidelity(&clean, &noisy, "mass", "mass");
        let filters: &[(
            &str,
            &str,
            fn(TGADataset) -> Result<TGADataset, TGADomainError>,
        )] = &[
            ("rolling mean", "rolling_mass", rolling_mean_mass),
            ("Hampel", "hampel_mass", hampel_mass),
            ("Savitzky-Golay", "sg_mass", sg_mass),
            ("LOWESS", "lowess_mass", lowess_mass),
        ];

        for (label, output_col, apply_filter) in filters {
            let filtered = apply_filter(noisy.clone()).unwrap();
            let fidelity = signal_fidelity(&clean, &filtered, "mass", output_col);
            assert!(
                fidelity.peak_height_error < raw_fidelity.peak_height_error,
                "{label} did not improve rate-peak height: raw={raw_fidelity:?}, filtered={fidelity:?}"
            );
            assert!(
                fidelity.peak_time_error < 10.0,
                "{label} shifted the rate peak by 10 seconds or more: raw={raw_fidelity:?}, filtered={fidelity:?}"
            );
            assert!(
                fidelity.integrated_area_error < 0.005,
                "{label} distorted integrated area by more than 0.5%: raw={raw_fidelity:?}, filtered={fidelity:?}"
            );
            assert!(
                fidelity.derivative_rmse < raw_fidelity.derivative_rmse,
                "{label} did not improve derivative error: raw={raw_fidelity:?}, filtered={fidelity:?}"
            );
        }
    }

    #[test]
    fn smoothing_filters_retain_rate_peak_under_drift_and_flicker_noise() {
        let (clean, noisy) = known_peak_pair(|index| {
            0.35 * (index as f64 * 0.025).sin()
                + 0.15 * (index as f64 * 0.19).sin()
                + index as f64 * 0.00015
        });
        let filters: &[(
            &str,
            &str,
            fn(TGADataset) -> Result<TGADataset, TGADomainError>,
        )] = &[
            ("rolling mean", "rolling_mass", rolling_mean_mass),
            ("Hampel", "hampel_mass", hampel_mass),
            ("Savitzky-Golay", "sg_mass", sg_mass),
            ("LOWESS", "lowess_mass", lowess_mass),
        ];

        for (label, output_col, apply_filter) in filters {
            let filtered = apply_filter(noisy.clone()).unwrap();
            let fidelity = signal_fidelity(&clean, &filtered, "mass", output_col);
            assert!(
                fidelity.peak_height_error < 0.1,
                "{label} changed rate-peak height excessively: {fidelity:?}"
            );
            assert!(
                fidelity.peak_time_error < 15.0,
                "{label} shifted the rate peak by 15 seconds or more: {fidelity:?}"
            );
            assert!(
                fidelity.integrated_area_error < 0.01,
                "{label} distorted area by more than 1%: {fidelity:?}"
            );
            assert!(
                fidelity.derivative_rmse < 0.05,
                "{label} derivative error exceeded tolerance: {fidelity:?}"
            );
        }
    }

    #[test]
    fn smoothing_filters_improve_temperature_quality_on_synthetic_noise() {
        let (clean, noisy) = build_advanced_synthetic_pair(
            Some(NoiseConfig {
                kind: NoiseKind::Impulse {
                    probability: 0.01,
                    amplitude: 0.9,
                },
            }),
            Some(NoiseConfig {
                kind: NoiseKind::Flicker { amplitude: 0.08 },
            }),
            None,
            20240622,
        );

        let scenarios: &[(
            &str,
            &str,
            fn(
                TGADataset,
            ) -> Result<
                TGADataset,
                crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
            >,
        )] = &[
            (
                "rolling mean",
                "rolling_temperature",
                rolling_mean_temperature,
            ),
            ("hampel", "hampel_temperature", hampel_temperature),
            ("savitzky-golay", "sg_temperature", sg_temperature),
            ("lowess", "lowess_temperature", lowess_temperature),
        ];

        for (label, filtered_col, transform) in scenarios {
            assert_filter_improves_quality(
                label,
                &clean,
                &noisy,
                "temperature",
                filtered_col,
                *transform,
            );
        }
    }

    fn spline_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.spline_resample_columns_as(
            "time",
            "time_splined",
            &["mass"],
            &[Some("mass_splined")],
            300,
            SplineKind::Cosine,
        )
    }

    fn lsq_spline_mass(
        ds: TGADataset,
    ) -> Result<
        TGADataset,
        crate::Kinetics::experimental_kinetics::one_experiment_dataset::TGADomainError,
    > {
        ds.lsq_spline_resample_columns_as(
            "time",
            "time_lsq",
            &["mass"],
            &[Some("mass_lsq")],
            300,
            3,
            20,
            RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
        )
    }

    #[test]
    fn resampling_filters_improve_mass_quality_and_keep_monotonic_time() {
        let (clean, noisy) = build_advanced_synthetic_pair(
            Some(NoiseConfig {
                kind: NoiseKind::Gaussian { sigma: 0.45 },
            }),
            Some(NoiseConfig {
                kind: NoiseKind::Gaussian { sigma: 0.12 },
            }),
            Some(SpikeModel {
                probability: 0.01,
                amplitude: 1.2,
            }),
            20240623,
        );

        let spline_clean = spline_mass(clean.clone()).unwrap();
        let spline_noisy = spline_mass(noisy.clone()).unwrap();
        let lsq_clean = lsq_spline_mass(clean.clone()).unwrap();
        let lsq_noisy = lsq_spline_mass(noisy.clone()).unwrap();

        let raw_report = filter_quality_for_columns(&clean, &noisy, "mass", "mass");

        let spline_report = filter_quality_for_columns(
            &spline_clean,
            &spline_noisy,
            "mass_splined",
            "mass_splined",
        );
        let lsq_report = filter_quality_for_columns(&lsq_clean, &lsq_noisy, "mass_lsq", "mass_lsq");

        assert!(quality_score(&spline_report) < quality_score(&raw_report));
        assert!(quality_score(&lsq_report) < quality_score(&raw_report));

        let spline_df = spline_noisy.frame.collect().unwrap();
        let spline_time: Vec<f64> = spline_df
            .column("time_splined")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!(!spline_time.is_empty());
        assert!(spline_time.iter().all(|v| v.is_finite()));

        let lsq_df = lsq_noisy.frame.collect().unwrap();
        let lsq_time: Vec<f64> = lsq_df
            .column("time_lsq")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!(!lsq_time.is_empty());
        assert!(lsq_time.iter().all(|v| v.is_finite()));
    }
    //==============================================================================
    // FULL PIPELINE

    #[test]
    fn pipeline_smoke_test() {
        let csv = make_csv(1000, 123);
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .trim_edges(5, 5)
            .unwrap()
            .hampel_filter("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            .assert_no_nulls("hampel")
            .unwrap()
            .rolling_mean("mass", 9)
            .unwrap()
            .trim_null_edges()
            .unwrap()
            .assert_no_nulls("rolling_mean")
            .unwrap()
            .sg_filter_column("mass", 11, 3, 0, 1.0)
            .unwrap()
            .derive_mass_rate("dm_dt")
            .unwrap();

        let df = ds2.frame.collect().unwrap();

        assert!(df.column("dm_dt").is_ok());
        assert!(df.height() > 10);
    }

    #[test]
    fn golden_tga_pipeline_produces_physical_dm_dt() {
        let cfg = VirtualTGAConfig {
            n_points: 10_0,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.2 },
            m0: 10.0,
            k: 0.01,
            mass_noise: NoiseModel { sigma: 0.02 },
            spikes: Some(SpikeModel {
                probability: 0.01,
                amplitude: 1.0,
            }),
            seed: 2024,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let txt = virtual_tga.write_txt().unwrap();
        let csv = tempfile::NamedTempFile::new().unwrap();
        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .trim_edges(10, 10)
            .unwrap()
            .hampel_filter("mass", 15, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            .assert_no_nulls("hampel")
            .unwrap()
            .sg_filter_column("mass", 15, 3, 0, 1.0)
            .unwrap()
            .check_nulls_for_operation("SG")
            .unwrap()
            .derive_mass_rate("dm_dt")
            .unwrap();

        let df = ds2.frame.collect().unwrap();
        let dm_dt = df.column("dm_dt").unwrap().f64().unwrap();
        let dm_dt_vec: Vec<f64> = dm_dt.clone().into_no_null_iter().collect();
        println!("{:?}", dm_dt_vec);
        // физический инвариант: dm/dt < 0
        let neg_fraction =
            dm_dt.into_no_null_iter().filter(|v| *v < 0.0).count() as f64 / df.height() as f64;

        assert!(neg_fraction > 0.9);
    }

    #[test]
    fn golden_pipeline_smoke_test() {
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

        let ds = ds
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::MilliVolt)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap()
            // калибровка
            .calibrate_mass(1.0, 0.1, "mass")
            .unwrap()
            // отсечь начальный мусор
            .trim_edges(50, 0)
            .unwrap()
            // единицы
            .celsius_to_kelvin()
            .unwrap()
            .seconds_to_hours()
            .unwrap()
            // выбросы
            .hampel_filter("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            // сглаживание
            .sg_filter_column("mass", 11, 3, 0, 1.0)
            .unwrap()
            .rolling_mean("mass", 9)
            .unwrap()
            // синхронизация
            .trim_null_edges()
            .unwrap()
            // степень превращения
            .dimensionless_mass(0.0, 10., "alpha")
            .unwrap()
            .derive_mass_rate("dalpha_dt")
            .unwrap()
            // финальная чистка
            .trim_null_edges()
            .unwrap();

        let df = ds.frame.collect().unwrap();

        // --- Инварианты ---
        assert!(df.height() > 1000);
        for col in df.columns() {
            assert_eq!(col.null_count(), 0);
        }
    }

    #[test]
    fn golden_pipeline_test2() {
        // --- Virtual experiment ---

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

        // --- Full pipeline ---
        let ds = ds
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::MilliVolt)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap()
            // calibration
            .calibrate_mass(1.0, 0.1, "mass")
            .unwrap()
            // trim startup
            .trim_edges(50, 0)
            .unwrap()
            // units
            .celsius_to_kelvin()
            .unwrap()
            .seconds_to_hours()
            .unwrap()
            // outliers
            .hampel_filter("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            // smoothing
            .sg_filter_column("mass", 11, 3, 0, 1.0)
            .unwrap()
            .rolling_mean("mass", 9)
            .unwrap()
            // synchronization after smoothing
            .trim_null_edges()
            .unwrap()
            // kinetics
            .dimensionless_mass(0.0, 10.0, "alpha")
            .unwrap()
            .derive_dalpha_dt("dalpha_dt")
            .unwrap()
            // final cleanup
            .trim_null_edges()
            .unwrap();
        assert!(ds.get_dalpha_dt().is_ok());
        assert!(ds.get_alpha().is_ok());
        // --- Invariants ---
        let inv = PipelineInvariantTest::from_lazy(&ds.frame).unwrap();

        inv.same_length(&["time", "mass", "temperature", "alpha", "dalpha_dt"]);
        inv.no_nulls(&["time", "mass", "temperature", "alpha", "dalpha_dt"]);
        inv.monotonic_increasing("time");

        assert!(inv.df.height() > 1000);
    }

    #[test]
    fn apply_golden_pipeline_adds_expected_columns_and_reports_them() {
        let csv = make_csv(1200, 20260304);
        let mut ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::MilliVolt)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap();
        let mut source_frame = ds.frame.clone().collect().unwrap();
        let mut temperatures = source_frame
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        temperatures[..12].fill(None);
        source_frame
            .with_column(Series::new("temperature".into(), temperatures).into())
            .unwrap();
        ds.frame = source_frame.lazy();

        let cfg = GoldenPipelineConfig {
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
            save_to_new_experiment: false,
            del_old_experiment: false,
        };

        let (ds2, new_columns) = ds.apply_golden_pipeline(cfg).unwrap();
        let df = ds2.frame.collect().unwrap();

        for col in [
            "lsq_spline_mass",
            "lsq_spline_alpha",
            "lsq_spline_eta",
            "lsq_spline_temperature",
            "dT/dt",
            "dalpha_dt",
            "deta_dt",
            "time_splined",
        ] {
            assert!(df.column(col).is_ok(), "missing output column {}", col);
            assert!(
                new_columns.iter().any(|c| c == col),
                "not reported: {}",
                col
            );
        }
        assert_eq!(
            df.height(),
            300,
            "source temperature nulls must not trim the resampled grid"
        );
        assert!(
            !new_columns
                .iter()
                .any(|column| column == "alpha" || column == "eta")
        );

        assert_eq!(
            ds2.schema.columns.get("dT/dt").unwrap().unit,
            Unit::KelvinPerHour
        );
        assert_eq!(
            ds2.schema.columns.get("dalpha_dt").unwrap().unit,
            Unit::PerHour
        );
        assert_eq!(
            ds2.schema.columns.get("deta_dt").unwrap().unit,
            Unit::PerHour
        );

        let time_splined = df.column("time_splined").unwrap().f64().unwrap();
        let non_null: Vec<f64> = time_splined.iter().flatten().collect();
        assert!(!non_null.is_empty());
        assert!(non_null.iter().all(|v| v.is_finite()));
        assert!(non_null.windows(2).all(|pair| pair[1] > pair[0]));
    }

    #[test]
    fn apply_golden_pipeline_repairs_non_monotonic_time_before_processing() {
        let csv = shuffled_csv_from_make_csv(1200, 20260305);
        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::MilliVolt)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap();

        let cfg = GoldenPipelineConfig {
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
            save_to_new_experiment: false,
            del_old_experiment: false,
        };

        let (ds2, _) = ds.apply_golden_pipeline(cfg).unwrap();
        let df = ds2.frame.collect().unwrap();
        let time_splined = df.column("time_splined").unwrap().f64().unwrap();
        let non_null: Vec<f64> = time_splined.iter().flatten().collect();
        assert!(non_null.windows(2).all(|pair| pair[1] > pair[0]));
    }

    #[test]
    fn spline_smooth_removes_spikes() {
        let cfg = VirtualTGAConfig {
            n_points: 50_000,
            dt: 1.0,
            temperature: 500.0,
            temp_noise: NoiseModel { sigma: 0.5 },
            m0: 10.0,
            k: 15e-5,
            mass_noise: NoiseModel { sigma: 0.05 },
            spikes: Some(SpikeModel {
                probability: 0.02,
                amplitude: 2.0,
            }),
            seed: 42,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let txt = virtual_tga.write_txt().unwrap();

        let csv = tempfile::NamedTempFile::new().unwrap();
        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();

        let ds = ds_from_csv(&csv);

        let ds = ds
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap()
            .trim_edges(10, 10)
            .unwrap()
            .hampel_filter_null_safe("mass", 11, 3.0, HampelStrategy::ReplaceWithMedian)
            .unwrap()
            .trim_null_edges()
            .unwrap()
            .assert_no_nulls("hampel")
            .unwrap()
            .spline_resample_columns("time", "new_time", &["mass"], 300, SplineKind::Cosine)
            .unwrap();
        let _inv = PipelineInvariantTest::from_lazy(&ds.frame).unwrap();
        let aligned = ds.materialize("new_time", &["mass"]).unwrap();
        let mass = aligned.columns["mass"].as_slice();
        println!("mass {:?}", mass);
        let df = ds.frame.collect().unwrap();
        let stats = column_stats(&df, "mass").unwrap();
        println!("columstats {:?}", stats);
        let mass_vals = mass;
        let time_vals = aligned.grid.as_slice();
        assert!(!mass_vals.is_empty());
        assert_eq!(mass_vals.len(), time_vals.len());
        assert!(!time_vals.is_empty());
        assert!(mass_vals.iter().all(|v| v.is_finite()));
        assert!(time_vals.windows(2).all(|pair| pair[1] > pair[0]));
        // --- Invariants ---
    }

    #[test]
    fn hampel_rejects_non_finite_values_without_panicking_or_snapshotting() {
        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let csv = make_csv(40, 861);
            let mut ds = ds_from_csv(&csv);
            let mut frame = ds.frame.clone().collect().unwrap();
            let mut mass: Vec<f64> = frame
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect();
            mass[20] = invalid;
            frame
                .with_column(Series::new("mass".into(), mass).into())
                .unwrap();
            ds.frame = frame.lazy();
            let history_len = ds.history_of_operations.vector_of_operations.len();
            let undo_depth = ds.undo_depth();

            let result = ds.clone().hampel_filter_as(
                "mass",
                5,
                3.0,
                HampelStrategy::ReplaceWithMedian,
                Some("mass_hampel"),
            );
            assert!(matches!(
                result,
                Err(TGADomainError::InvalidColumnValues { .. })
            ));
            assert_eq!(
                ds.history_of_operations.vector_of_operations.len(),
                history_len
            );
            assert_eq!(ds.undo_depth(), undo_depth);
        }
    }

    #[test]
    fn null_safe_hampel_rejects_non_finite_non_null_values() {
        let csv = make_csv(40, 862);
        let mut ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut mass: Vec<f64> = frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        mass[20] = f64::NAN;
        frame
            .with_column(Series::new("mass".into(), mass).into())
            .unwrap();
        ds.frame = frame.lazy();

        let result = ds.clone().hampel_filter_null_safe_as(
            "mass",
            5,
            3.0,
            HampelStrategy::ReplaceWithMedian,
            Some("mass_hampel"),
        );
        assert!(matches!(
            result,
            Err(TGADomainError::InvalidColumnValues { .. })
        ));
    }

    #[test]
    fn lsq_spline_resample_columns_as_adds_padded_columns() {
        let csv = make_csv(1000, 31415);
        let ds = ds_from_csv(&csv);
        let source_time_unit = ds.schema.columns["time"].unit;
        let source_mass_unit = ds.schema.columns["mass"].unit;
        let source_time_nature = ds.schema.columns["time"].nature;
        let source_mass_nature = ds.schema.columns["mass"].nature;
        let source_row_ids = ds.internal_row_ids().unwrap();

        let ds2 = ds
            .lsq_spline_resample_columns_as(
                "time",
                "time_lsq",
                &["mass"],
                &[Some("mass_lsq")],
                300,
                3,
                20,
                RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
            )
            .unwrap();

        assert_eq!(
            ds2.internal_row_ids().unwrap(),
            source_row_ids,
            "same-frame LSQ resampling must keep row-slot identities while padding its new grid"
        );

        let df = ds2.frame.collect().unwrap();
        assert_eq!(df.height(), 1000);

        let mass_lsq = df.column("mass_lsq").unwrap();
        let time_lsq = df.column("time_lsq").unwrap();
        assert_eq!(mass_lsq.null_count(), 700);
        assert_eq!(time_lsq.null_count(), 700);

        let mass_vals: Vec<f64> = mass_lsq.f64().unwrap().iter().flatten().collect();
        let time_vals: Vec<f64> = time_lsq.f64().unwrap().iter().flatten().collect();
        assert_eq!(mass_vals.len(), 300);
        assert_eq!(time_vals.len(), 300);
        assert!(mass_vals.iter().all(|v| v.is_finite()));
        for i in 1..time_vals.len() {
            assert!(time_vals[i] > time_vals[i - 1]);
        }

        assert_eq!(ds2.schema.time.as_deref(), Some("time_lsq"));
        assert_eq!(ds2.schema.mass.as_deref(), Some("mass_lsq"));
        assert_eq!(ds2.schema.columns["time_lsq"].unit, source_time_unit);
        assert_eq!(ds2.schema.columns["mass_lsq"].unit, source_mass_unit);
        assert_eq!(ds2.schema.columns["time_lsq"].nature, source_time_nature);
        assert_eq!(ds2.schema.columns["mass_lsq"].nature, source_mass_nature);
        assert_eq!(
            ds2.schema.columns["time_lsq"].origin,
            ColumnOrigin::NumericDerived
        );
        assert_eq!(
            ds2.schema.columns["mass_lsq"].origin,
            ColumnOrigin::NumericDerived
        );
    }

    #[test]
    fn splines_keep_common_null_gaps_and_allow_smoothing_after_resampling() {
        let csv = make_csv(300, 8128);
        let ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut mass = frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        let mut temperature = frame
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        for value in &mut mass[95..125] {
            *value = None;
        }
        for value in &mut temperature[115..145] {
            *value = None;
        }
        frame
            .with_column(Series::new("mass".into(), mass).into())
            .unwrap();
        frame
            .with_column(Series::new("temperature".into(), temperature).into())
            .unwrap();
        let mut ds = ds;
        ds.frame = frame.lazy();

        let lowess = ds
            .clone()
            .lowess_smooth_columns_as(
                "time",
                &["mass", "temperature"],
                &[Some("mass_lowess"), Some("temperature_lowess")],
                LowessConfig::default(),
            )
            .unwrap();
        let lowess_frame = lowess.frame.collect().unwrap();
        let lowess_mass = lowess_frame.column("mass_lowess").unwrap().f64().unwrap();
        let lowess_temp = lowess_frame
            .column("temperature_lowess")
            .unwrap()
            .f64()
            .unwrap();
        assert_eq!(lowess_mass.null_count(), lowess_temp.null_count());
        for index in 95..145 {
            assert_eq!(lowess_mass.get(index), None);
            assert_eq!(lowess_temp.get(index), None);
        }

        let ordinary = ds
            .clone()
            .spline_resample_columns_as(
                "time",
                "time_spline",
                &["mass", "temperature"],
                &[Some("mass_spline"), Some("temperature_spline")],
                200,
                SplineKind::Linear,
            )
            .unwrap();
        let ordinary_frame = ordinary.frame.clone().collect().unwrap();
        let ordinary_time = ordinary_frame.column("time_spline").unwrap().f64().unwrap();
        let ordinary_mass = ordinary_frame.column("mass_spline").unwrap().f64().unwrap();
        let ordinary_temp = ordinary_frame
            .column("temperature_spline")
            .unwrap()
            .f64()
            .unwrap();
        let gap_rows = (0..200)
            .filter(|&i| ordinary_time.get(i).is_none())
            .collect::<Vec<_>>();
        assert!(!gap_rows.is_empty());
        for index in &gap_rows {
            assert_eq!(ordinary_mass.get(*index), None);
            assert_eq!(ordinary_temp.get(*index), None);
        }
        assert_eq!(ordinary_time.null_count(), ordinary_mass.null_count());
        assert_eq!(ordinary_time.null_count(), ordinary_temp.null_count());
        assert_eq!(ordinary_frame.column("mass").unwrap().null_count(), 30);
        assert_eq!(
            ordinary_frame.column("temperature").unwrap().null_count(),
            30
        );

        let lsq = ds
            .lsq_spline_resample_columns_as(
                "time",
                "time_lsq",
                &["mass", "temperature"],
                &[Some("mass_lsq"), Some("temperature_lsq")],
                200,
                3,
                5,
                RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
            )
            .unwrap();
        let lsq_frame = lsq.frame.clone().collect().unwrap();
        let lsq_time = lsq_frame.column("time_lsq").unwrap().f64().unwrap();
        let lsq_mass = lsq_frame.column("mass_lsq").unwrap().f64().unwrap();
        let lsq_temp = lsq_frame.column("temperature_lsq").unwrap().f64().unwrap();
        let lsq_gap_rows = (0..200)
            .filter(|&i| lsq_time.get(i).is_none())
            .collect::<Vec<_>>();
        assert!(!lsq_gap_rows.is_empty());
        for index in &lsq_gap_rows {
            assert_eq!(lsq_mass.get(*index), None);
            assert_eq!(lsq_temp.get(*index), None);
        }
        assert_eq!(lsq_time.null_count(), lsq_mass.null_count());
        assert_eq!(lsq_time.null_count(), lsq_temp.null_count());

        let smoothed = lsq
            .sg_filter_column_as("mass_lsq", 9, 2, 0, 1.0, Some("sg_mass_lsq"))
            .unwrap();
        let smoothed_frame = smoothed.frame.collect().unwrap();
        let smoothed_mass = smoothed_frame.column("sg_mass_lsq").unwrap().f64().unwrap();
        for index in &lsq_gap_rows {
            assert_eq!(smoothed_mass.get(*index), None);
        }
    }

    #[test]
    fn lsq_spline_resample_column_default_overwrites_column() {
        let csv = make_csv(600, 2718);
        let ds = ds_from_csv(&csv);

        let ds2 = ds
            .lsq_spline_resample_column("time", "time_lsq_default", "mass", 200)
            .unwrap();

        let df = ds2.frame.collect().unwrap();
        assert_eq!(df.height(), 600);
        assert_eq!(df.column("mass").unwrap().null_count(), 400);
        assert_eq!(df.column("time_lsq_default").unwrap().null_count(), 400);
    }

    #[test]
    fn preprocessing_method_transition_matrix_preserves_alignment_and_reports_coverage() {
        #[derive(Clone, Copy, Debug)]
        enum Method {
            Rolling,
            Hampel,
            SavitzkyGolay,
            Lowess,
            Spline,
            LsqSpline,
        }

        impl Method {
            fn tag(self) -> &'static str {
                match self {
                    Self::Rolling => "rolling",
                    Self::Hampel => "hampel",
                    Self::SavitzkyGolay => "sg",
                    Self::Lowess => "lowess",
                    Self::Spline => "spline",
                    Self::LsqSpline => "lsq",
                }
            }

            fn apply(
                self,
                dataset: TGADataset,
                input: &str,
                output: &str,
                time_column: &str,
            ) -> Result<TGADataset, TGADomainError> {
                match self {
                    Self::Rolling => dataset.rolling_mean_as(input, 7, Some(output)),
                    Self::Hampel => dataset.hampel_filter_null_safe_as(
                        input,
                        7,
                        3.0,
                        HampelStrategy::ReplaceWithMedian,
                        Some(output),
                    ),
                    Self::SavitzkyGolay => {
                        dataset.sg_filter_column_as(input, 7, 2, 0, 1.0, Some(output))
                    }
                    Self::Lowess => dataset.lowess_filter_column_as(input, 0.2, Some(output)),
                    Self::Spline => dataset.spline_resample_columns_as(
                        time_column,
                        &format!("{output}_x"),
                        &[input],
                        &[Some(output)],
                        140,
                        SplineKind::Linear,
                    ),
                    Self::LsqSpline => dataset.lsq_spline_resample_columns_as(
                        time_column,
                        &format!("{output}_x"),
                        &[input],
                        &[Some(output)],
                        140,
                        3,
                        6,
                        RustedSciThe::numerical::data_processing::LSQSplines::SolverKind::Banded,
                    ),
                }
            }
        }

        let time = (0..240).map(|index| index as f64).collect::<Vec<_>>();
        let mut mass = time
            .iter()
            .map(|t| Some(transition_matrix_truth("mass", *t)))
            .collect::<Vec<_>>();
        let mut temperature = time
            .iter()
            .map(|t| Some(transition_matrix_truth("temperature", *t)))
            .collect::<Vec<_>>();
        for value in &mut mass[70..76] {
            *value = None;
        }
        for value in &mut temperature[112..118] {
            *value = None;
        }
        let source_mass = mass.clone();
        let source_temperature = temperature.clone();
        let mut base = ds_from_csv(&make_csv(240, 7231));
        base.frame = df!("time" => time, "temperature" => temperature, "mass" => mass)
            .unwrap()
            .lazy();
        base.data_lineage = Default::default();
        base.initialize_row_identity().unwrap();

        let methods = [
            Method::Rolling,
            Method::Hampel,
            Method::SavitzkyGolay,
            Method::Lowess,
            Method::Spline,
            Method::LsqSpline,
        ];
        let mut transitions = 0;
        let mut max_bias_fraction = 0.0_f64;
        let mut max_normalized_rmse = 0.0_f64;
        let mut max_error_fraction = 0.0_f64;
        let mut min_correlation = 1.0_f64;
        let mut min_range_ratio = f64::INFINITY;
        let mut max_range_ratio = 0.0_f64;
        for signal in ["mass", "temperature"] {
            let expected_source = if signal == "mass" {
                &source_mass
            } else {
                &source_temperature
            };
            for first in methods {
                for second in methods {
                    let first_name = format!("{}_first", first.tag());
                    let second_name = format!("{}_second", second.tag());
                    let first_result = first
                        .apply(base.clone(), signal, &first_name, "time")
                        .unwrap_or_else(|error| {
                            panic!("first stage {first:?} failed for {signal}: {error:?}")
                        });
                    let active_time = first_result.schema.time.clone().unwrap();
                    let second_result = second
                        .apply(first_result, &first_name, &second_name, &active_time)
                        .unwrap_or_else(|error| {
                            panic!(
                                "transition {first:?} -> {second:?} failed for {signal}: {error:?}"
                            )
                        });

                    let frame = second_result.frame.clone().collect().unwrap();
                    assert_eq!(frame.height(), 240, "{first:?} -> {second:?}");
                    let preserved_source = frame
                        .column(signal)
                        .unwrap()
                        .f64()
                        .unwrap()
                        .iter()
                        .collect::<Vec<_>>();
                    assert_eq!(&preserved_source, expected_source);

                    let final_time = second_result.schema.time.as_deref().unwrap();
                    let x_values = frame.column(final_time).unwrap().f64().unwrap();
                    let y_values = frame.column(&second_name).unwrap().f64().unwrap();
                    for row in 0..frame.height() {
                        if y_values.get(row).is_some() {
                            assert!(
                                x_values.get(row).is_some(),
                                "{first:?} -> {second:?} produced Y without its X at row {row}"
                            );
                        }
                    }
                    let block = second_result
                        .materialize(final_time, &[&second_name])
                        .unwrap();
                    let values = block.columns.get(&second_name).unwrap();
                    assert!(
                        values.len() >= 80,
                        "{first:?} -> {second:?}: {} points",
                        values.len()
                    );
                    assert!(block.grid.windows(2).all(|pair| pair[1] > pair[0]));
                    let expected_values = block
                        .grid
                        .iter()
                        .map(|x| transition_matrix_truth(signal, *x))
                        .collect::<Vec<_>>();
                    let shape = shape_metrics(&expected_values, values);
                    max_bias_fraction = max_bias_fraction.max(shape.signed_bias_fraction.abs());
                    max_normalized_rmse = max_normalized_rmse.max(shape.normalized_rmse);
                    max_error_fraction = max_error_fraction.max(shape.max_error_fraction);
                    min_correlation = min_correlation.min(shape.correlation);
                    min_range_ratio = min_range_ratio.min(shape.range_ratio);
                    max_range_ratio = max_range_ratio.max(shape.range_ratio);
                    assert!(
                        shape_is_preserved(&shape),
                        "{first:?} -> {second:?} on {signal}: shape changed beyond tolerance: {shape:?}"
                    );

                    let coverage = second_result
                        .column_provenance(&second_name)
                        .and_then(|provenance| provenance.steps.last())
                        .and_then(|step| step.coverage.as_ref())
                        .unwrap_or_else(|| panic!("missing coverage for {first:?} -> {second:?}"));
                    assert!(coverage.input_valid_rows > 0);
                    assert!(coverage.output_defined_rows > 0);
                    assert!(coverage.output_rows <= 240);
                    transitions += 1;
                }
            }
        }
        assert_eq!(transitions, 72);
        println!(
            "transition-matrix shape gates: max |bias|={max_bias_fraction:.4}, max NRMSE={max_normalized_rmse:.4}, max point error={max_error_fraction:.4}, min corr={min_correlation:.6}, range ratio=[{min_range_ratio:.4}, {max_range_ratio:.4}]"
        );
    }
}
