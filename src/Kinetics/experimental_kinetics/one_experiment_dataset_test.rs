#[cfg(test)]
pub mod tests {
    use crate::Kinetics::experimental_kinetics::column_provenance::ColumnProvenance;
    use crate::Kinetics::experimental_kinetics::exp_engine_api::XY;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::*;

    // use crate::Kinetics::experimental_kinetics::math::exp_kinetics_smooth_filter::*;
    use crate::Kinetics::experimental_kinetics::testing_mod::*;
    use polars::prelude::*;

    pub fn make_csv(n_points: usize, seed: u64) -> tempfile::NamedTempFile {
        let cfg = VirtualTGAConfig {
            n_points,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.1 },
            m0: 10.0,
            k: 1e-4,
            mass_noise: NoiseModel { sigma: 1e-3 },
            spikes: None,
            seed,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let txt = virtual_tga.write_txt().unwrap();
        let csv = tempfile::NamedTempFile::new().unwrap();
        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();
        csv
    }

    pub fn ds_from_csv(csv: &tempfile::NamedTempFile) -> TGADataset {
        TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "temperature", "mass").unwrap()
    }

    #[test]
    fn append_continuation_offsets_reset_clock_and_preserves_sources() {
        let mut first = ds_from_csv(&make_csv(3, 101));
        first.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [10.0, 9.0, 8.0]
        )
        .unwrap()
        .lazy();
        first.initialize_row_identity().unwrap();
        let mut next = ds_from_csv(&make_csv(3, 102));
        next.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [303.0, 304.0, 305.0],
            "mass" => [7.0, 6.0, 5.0]
        )
        .unwrap()
        .lazy();
        next.initialize_row_identity().unwrap();

        let combined = first.append_continuation(&next).unwrap();
        let frame = combined.frame.clone().collect().unwrap();
        let time = frame.column("time").unwrap().f64().unwrap();
        assert_eq!(
            time.into_no_null_iter().collect::<Vec<_>>(),
            vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        );
        assert_eq!(frame.height(), 6);
        assert_eq!(combined.internal_row_ids().unwrap(), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(
            combined.data_lineage().row_namespace,
            first.data_lineage().row_namespace
        );
        assert_eq!(first.frame.clone().collect().unwrap().height(), 3);
        assert_eq!(next.frame.clone().collect().unwrap().height(), 3);
        assert!(
            combined
                .history_of_operations
                .feed_text()
                .contains("append_continuation")
        );
    }

    #[test]
    fn appended_dataset_keeps_mixed_sources_and_reconstructed_rows_in_one_column() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataRowReference, DataSource, RowIdRange,
        };

        let first_csv = make_csv(3, 1701);
        let second_csv = make_csv(3, 1702);
        let first = ds_from_csv(&first_csv);
        let mut second = ds_from_csv(&second_csv);
        let second_namespace = second.data_lineage().row_namespace.clone();
        second.initialize_source_lineage(
            DataSource::Simulated {
                model: "test IVP".into(),
                parameters: vec![("k".into(), 0.1)],
            },
            second.list_of_columns(),
        );

        let mut combined = first.append_continuation(&second).unwrap();
        let output_namespace = combined.data_lineage().row_namespace.clone();
        combined
            .record_data_contribution(DataContribution {
                source: DataSource::Reconstructed {
                    method: "test fit".into(),
                    parameters: vec![("slope".into(), -0.5)],
                },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(output_namespace, 3, 5).unwrap()],
                input_refs: vec![DataRowReference {
                    namespace: second_namespace.clone(),
                    row_ranges: vec![RowIdRange::new(second_namespace.clone(), 0, 2).unwrap()],
                    columns: vec!["time".into(), "mass".into()],
                }],
                operation_id: None,
            })
            .unwrap();

        let lineage = combined.data_lineage();
        lineage.validate().unwrap();
        assert!(lineage.contributions.iter().any(|entry| {
            matches!(entry.source, DataSource::Measured { .. })
                && entry.columns.contains(&"mass".into())
                && entry
                    .row_ranges
                    .iter()
                    .any(|range| range.first == 0 && range.last == 2)
        }));
        assert!(lineage.contributions.iter().any(|entry| {
            matches!(entry.source, DataSource::Simulated { .. })
                && entry.columns.contains(&"mass".into())
                && entry
                    .row_ranges
                    .iter()
                    .any(|range| range.first == 3 && range.last == 5)
        }));
        let reconstructed = lineage
            .contributions
            .iter()
            .find(|entry| matches!(entry.source, DataSource::Reconstructed { .. }))
            .unwrap();
        assert_eq!(reconstructed.columns, vec!["mass"]);
        assert_eq!(reconstructed.row_ranges[0].first, 3);
        assert_eq!(reconstructed.row_ranges[0].last, 5);
        assert_eq!(reconstructed.input_refs[0].namespace, second_namespace);

        let expected_lineage = lineage.clone();
        combined.sort_by_bound_time_inplace().unwrap();
        let expected_frame = combined.frame().collect().unwrap();
        let expected_time = expected_frame
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect::<Vec<_>>();
        let expected_mass = expected_frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect::<Vec<_>>();
        let sorted_ids = combined.internal_row_ids().unwrap();
        let mut cut = combined.cut_interval("time", 0.15, 0.25).unwrap();
        assert_eq!(cut.internal_row_ids().unwrap().len(), sorted_ids.len() - 1);
        cut.undo_last().unwrap();
        assert_eq!(cut.internal_row_ids().unwrap(), sorted_ids);
        assert_eq!(cut.data_lineage(), &expected_lineage);
        let restored_rows = cut.frame().collect().unwrap();
        assert_eq!(
            restored_rows
                .column("time")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            expected_time
        );
        assert_eq!(
            restored_rows
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            expected_mass
        );

        let mut series =
            crate::Kinetics::experimental_kinetics::experiment_series_main::TGASeries::new();
        series
            .push(
                crate::Kinetics::experimental_kinetics::experiment_series_main::TGAExperiment::new(
                    cut,
                )
                .with_id("mixed_lineage"),
            )
            .unwrap();
        let csv = tempfile::NamedTempFile::new().unwrap();
        series
            .to_csv_series_selected(
                csv.path(),
                &["mixed_lineage".to_string()],
                &std::collections::HashMap::from([(
                    "mixed_lineage".to_string(),
                    vec!["time".to_string(), "mass".to_string()],
                )]),
            )
            .unwrap();
        let restored = crate::Kinetics::experimental_kinetics::experiment_series_main::TGASeries::from_csv_series(csv.path()).unwrap();
        let restored_dataset = &restored.experiments()[0].dataset;
        let exported_rows = restored_dataset.frame().collect().unwrap();
        assert_eq!(
            exported_rows
                .column("time")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            expected_time
        );
        assert_eq!(
            exported_rows
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            expected_mass
        );
        let restored_columns = restored_dataset.list_of_columns();
        assert_eq!(restored_columns.len(), 2);
        assert!(restored_columns.contains(&"time".to_string()));
        assert!(restored_columns.contains(&"mass".to_string()));
        let restored_lineage = restored_dataset.data_lineage();
        restored_lineage.validate().unwrap();
        assert!(restored_lineage.contributions.iter().any(|entry| {
            matches!(entry.source, DataSource::Measured { .. })
                && entry.columns.len() == 2
                && entry.columns.contains(&"time".to_string())
                && entry.columns.contains(&"mass".to_string())
        }));
        assert!(
            restored_lineage.contributions.iter().any(|entry| {
                matches!(entry.source, DataSource::Simulated { .. })
                    && entry.columns.len() == 2
                    && entry.columns.contains(&"time".to_string())
                    && entry.columns.contains(&"mass".to_string())
            }),
            "restored contributions: {:#?}",
            restored_lineage.contributions
        );
        assert!(restored_lineage.contributions.iter().any(|entry| {
            matches!(entry.source, DataSource::Reconstructed { .. })
                && entry.columns == vec!["mass"]
        }));
    }

    #[test]
    fn append_continuation_offsets_operation_references_into_merged_history() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataRowReference, DataSource, RowIdRange,
        };

        let first_csv = make_csv(3, 1401);
        let next_csv = make_csv(3, 1402);
        let mut first = ds_from_csv(&first_csv);
        let mut next = ds_from_csv(&next_csv);
        for dataset in [&mut first, &mut next] {
            let namespace = dataset.data_lineage().row_namespace.clone();
            let input_ref = DataRowReference {
                namespace: namespace.clone(),
                row_ranges: vec![RowIdRange::new(namespace.clone(), 0, 2).unwrap()],
                columns: vec!["mass".into()],
            };
            dataset
                .record_data_contribution(DataContribution {
                    source: DataSource::Measured { artifact_id: None },
                    columns: vec!["mass".into()],
                    row_ranges: vec![RowIdRange::new(namespace, 0, 2).unwrap()],
                    input_refs: vec![input_ref],
                    operation_id: None,
                })
                .unwrap();
        }
        let target_history_len = first.history_of_operations.vector_of_operations.len();
        let continuation_namespace = next.data_lineage().row_namespace.clone();
        let continuation_operation = next
            .data_lineage()
            .contributions
            .last()
            .unwrap()
            .operation_id
            .unwrap();

        let combined = first.append_continuation(&next).unwrap();
        let appended_operation = combined
            .data_lineage()
            .contributions
            .last()
            .unwrap()
            .operation_id
            .unwrap();
        assert_eq!(
            appended_operation,
            target_history_len + continuation_operation
        );
        assert_eq!(
            combined.history_of_operations.vector_of_operations[appended_operation].operation_name,
            "record_data_contribution"
        );
        let appended = combined.data_lineage().contributions.last().unwrap();
        assert_eq!(
            appended.row_ranges[0].namespace,
            combined.data_lineage().row_namespace
        );
        assert_eq!(appended.row_ranges[0].first, 3);
        assert_eq!(appended.row_ranges[0].last, 5);
        assert_eq!(appended.input_refs[0].namespace, continuation_namespace);
        assert_eq!(appended.input_refs[0].row_ranges[0].first, 0);
        assert_eq!(appended.input_refs[0].row_ranges[0].last, 2);
        assert!(
            combined.history_of_operations.vector_of_operations
                [target_history_len..appended_operation]
                .iter()
                .all(|operation| !operation.reversible && operation.expr.is_none())
        );
    }

    #[test]
    fn append_continuation_preserves_already_continuous_timestamps() {
        let mut first = ds_from_csv(&make_csv(3, 103));
        first.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [10.0, 9.0, 8.0]
        )
        .unwrap()
        .lazy();
        first.initialize_row_identity().unwrap();
        let mut next = ds_from_csv(&make_csv(2, 104));
        next.frame = df!(
            "time" => [3.0, 4.0],
            "temperature" => [303.0, 304.0],
            "mass" => [7.0, 6.0]
        )
        .unwrap()
        .lazy();
        next.initialize_row_identity().unwrap();

        let frame = first
            .append_continuation(&next)
            .unwrap()
            .frame
            .collect()
            .unwrap();
        let time = frame.column("time").unwrap().f64().unwrap();
        assert_eq!(
            time.into_no_null_iter().collect::<Vec<_>>(),
            vec![0.0, 1.0, 2.0, 3.0, 4.0]
        );
    }

    #[test]
    fn append_continuation_rejects_schema_mismatch_without_mutating_sources() {
        let mut first = ds_from_csv(&make_csv(3, 105));
        first.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [10.0, 9.0, 8.0]
        )
        .unwrap()
        .lazy();
        let mut next = ds_from_csv(&make_csv(2, 106));
        next.frame = df!(
            "time" => [0.0, 1.0],
            "temperature" => [303.0, 304.0],
            "other" => [7.0, 6.0]
        )
        .unwrap()
        .lazy();

        assert!(first.append_continuation(&next).is_err());
        assert_eq!(first.frame.clone().collect().unwrap().height(), 3);
        assert_eq!(next.frame.clone().collect().unwrap().height(), 2);
    }

    #[test]
    fn preview_rows_keeps_columns_aligned_and_preserves_nulls() {
        let mut dataset = ds_from_csv(&make_csv(4, 15));
        let frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0],
            "mass" => [Some(10.0), None, Some(8.0), Some(7.0)],
            "temperature" => [Some(300.0), Some(301.0), None, Some(303.0)]
        )
        .unwrap();
        dataset.frame = frame.lazy();

        let preview = dataset
            .preview_rows(&["time", "mass", "temperature"], 10)
            .unwrap();

        assert_eq!(preview.row_indices, vec![0, 1, 2, 3]);
        assert_eq!(
            preview.columns["mass"],
            vec![Some(10.0), None, Some(8.0), Some(7.0)]
        );
        assert_eq!(
            preview.columns["temperature"],
            vec![Some(300.0), Some(301.0), None, Some(303.0)]
        );
    }

    #[test]
    fn preview_rows_page_preserves_source_indices_nulls_and_alignment() {
        let mut dataset = ds_from_csv(&make_csv(5, 151));
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0, 4.0],
            "mass" => [Some(10.0), None, Some(8.0), Some(7.0), Some(6.0)],
            "temperature" => [Some(300.0), Some(301.0), None, Some(303.0), Some(304.0)]
        )
        .unwrap()
        .lazy();
        dataset.data_lineage = Default::default();
        dataset.initialize_row_identity().unwrap();

        let page = dataset
            .preview_rows_page(&["time", "mass", "temperature"], 1, 3)
            .unwrap();

        assert_eq!(page.row_indices, vec![1, 2, 3]);
        assert_eq!(page.columns["time"], vec![Some(1.0), Some(2.0), Some(3.0)]);
        assert_eq!(page.columns["mass"], vec![None, Some(8.0), Some(7.0)]);
        assert_eq!(
            page.columns["temperature"],
            vec![Some(301.0), None, Some(303.0)]
        );
    }

    #[test]
    fn preview_rows_page_handles_end_and_empty_ranges() {
        let csv = make_csv(3, 152);
        let dataset = ds_from_csv(&csv);

        let past_end = dataset.preview_rows_page(&["time", "mass"], 10, 5).unwrap();
        assert!(past_end.row_indices.is_empty());
        assert!(past_end.columns["time"].is_empty());
        assert!(past_end.columns["mass"].is_empty());

        let empty = dataset.preview_rows_page(&["time", "mass"], 1, 0).unwrap();
        assert_eq!(empty.row_indices, Vec::<usize>::new());
        assert!(empty.columns["time"].is_empty());
        assert!(empty.columns["mass"].is_empty());
    }

    #[test]
    fn numeric_search_walks_forward_and_backward_without_wrapping() {
        let csv = make_csv(5, 153);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0, 4.0],
            "mass" => [10.0, 4.0, 10.05, 10.2, 10.0]
        )
        .unwrap()
        .lazy();

        let first = dataset
            .find_numeric_row("mass", 10.0, 0.1, None, RowSearchDirection::Forward)
            .unwrap()
            .unwrap();
        assert_eq!(
            first,
            NumericRowMatch {
                row_index: 0,
                value: 10.0
            }
        );

        let next = dataset
            .find_numeric_row(
                "mass",
                10.0,
                0.1,
                Some(first.row_index),
                RowSearchDirection::Forward,
            )
            .unwrap()
            .unwrap();
        assert_eq!(
            next,
            NumericRowMatch {
                row_index: 2,
                value: 10.05
            }
        );

        let previous = dataset
            .find_numeric_row("mass", 10.0, 0.1, Some(4), RowSearchDirection::Backward)
            .unwrap()
            .unwrap();
        assert_eq!(
            previous,
            NumericRowMatch {
                row_index: 2,
                value: 10.05
            }
        );

        assert!(
            dataset
                .find_numeric_row("mass", 10.0, 0.1, Some(0), RowSearchDirection::Backward,)
                .unwrap()
                .is_none()
        );
        assert!(
            dataset
                .find_numeric_row("mass", 10.0, 0.1, Some(4), RowSearchDirection::Forward,)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn numeric_search_rejects_invalid_parameters_and_ignores_nulls() {
        let csv = make_csv(4, 154);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0],
            "mass" => [None, Some(10.05), Some(f64::NAN), Some(9.0)]
        )
        .unwrap()
        .lazy();

        let found = dataset
            .find_numeric_row("mass", 10.0, 0.1, None, RowSearchDirection::Forward)
            .unwrap()
            .unwrap();
        assert_eq!(found.row_index, 1);
        assert_eq!(found.value, 10.05);
        assert!(
            dataset
                .find_numeric_row(
                    "mass",
                    f64::INFINITY,
                    0.1,
                    None,
                    RowSearchDirection::Forward
                )
                .is_err()
        );
        assert!(
            dataset
                .find_numeric_row("mass", 10.0, -0.1, None, RowSearchDirection::Forward)
                .is_err()
        );
    }

    #[test]
    fn deleting_source_rows_keeps_columns_aligned_and_can_be_undone() {
        let csv = make_csv(5, 155);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0, 4.0],
            "mass" => [Some(10.0), None, Some(8.0), Some(7.0), Some(6.0)],
            "temperature" => [Some(300.0), Some(301.0), None, Some(303.0), Some(304.0)]
        )
        .unwrap()
        .lazy();
        dataset.data_lineage.next_row_id = 0;
        dataset.initialize_row_identity().unwrap();
        let original_history_len = dataset.history_of_operations.vector_of_operations.len();

        dataset.delete_rows_by_index(&[3, 1]).unwrap();
        let reduced = dataset.frame.clone().collect().unwrap();
        assert_eq!(reduced.height(), 3);
        assert_eq!(
            reduced
                .column("time")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            vec![0.0, 2.0, 4.0]
        );
        assert_eq!(
            reduced
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            vec![Some(10.0), Some(8.0), Some(6.0)]
        );
        assert_eq!(
            reduced
                .column("temperature")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            vec![Some(300.0), None, Some(304.0)]
        );
        assert!(
            dataset
                .history_of_operations
                .feed_text()
                .contains("delete_rows_by_index")
        );
        assert_eq!(dataset.undo_depth(), 1);

        dataset.undo_last().unwrap();
        assert_eq!(dataset.frame.clone().collect().unwrap().height(), 5);
        assert!(dataset.history_of_operations.vector_of_operations.len() > original_history_len);
    }

    #[test]
    fn sparse_bulk_row_deletion_preserves_id_and_column_alignment() {
        let csv = make_csv(5_000, 1703);
        let mut dataset = ds_from_csv(&csv);
        let deleted = (0..5_000).step_by(7).collect::<Vec<_>>();
        dataset.delete_rows_by_index(&deleted).unwrap();

        let ids = dataset.internal_row_ids().unwrap();
        let frame = dataset.frame().collect().unwrap();
        let times = frame.column("time").unwrap().f64().unwrap();
        assert_eq!(ids.len(), 5_000 - deleted.len());
        assert_eq!(frame.height(), ids.len());
        for (row, id) in ids.iter().enumerate() {
            assert!(!deleted.contains(&(*id as usize)));
            assert_eq!(times.get(row).unwrap(), *id as f64 * 0.1);
        }
        dataset.data_lineage().validate_current_rows(&ids).unwrap();

        dataset.undo_last().unwrap();
        assert_eq!(
            dataset.internal_row_ids().unwrap(),
            (0..5_000).collect::<Vec<_>>()
        );
    }

    #[test]
    fn filtering_preserves_row_ids_and_clips_lineage_and_undo_restores_both() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataSource, RowIdRange,
        };

        let csv = make_csv(5, 159);
        let mut dataset = ds_from_csv(&csv);
        let namespace = dataset.data_lineage().row_namespace.clone();
        let original_ids = dataset.internal_row_ids().unwrap();
        dataset
            .record_data_contribution(DataContribution {
                source: DataSource::Measured { artifact_id: None },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(namespace.clone(), 0, 4).unwrap()],
                input_refs: Vec::new(),
                operation_id: None,
            })
            .unwrap();

        let mut dataset = dataset.filter_rows(col("time").gt_eq(lit(0.2))).unwrap();
        assert_eq!(dataset.internal_row_ids().unwrap(), vec![2, 3, 4]);
        assert_eq!(
            dataset.data_lineage().contributions[0].row_ranges,
            vec![RowIdRange::new(namespace.clone(), 2, 4).unwrap()]
        );

        dataset.undo_last().unwrap();
        assert_eq!(dataset.internal_row_ids().unwrap(), original_ids);
        assert_eq!(
            dataset.data_lineage().contributions[0].row_ranges,
            vec![RowIdRange::new(namespace, 0, 4).unwrap()]
        );
    }

    #[test]
    fn lineage_recording_rejects_partially_missing_range_without_mutation() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataSource, RowIdRange,
        };

        let csv = make_csv(5, 1591);
        let mut dataset = ds_from_csv(&csv)
            .filter_rows(col("time").gt_eq(lit(0.2)))
            .unwrap();
        let namespace = dataset.data_lineage().row_namespace.clone();
        let history_len = dataset.history_of_operations.vector_of_operations.len();
        let undo_depth = dataset.undo_depth();
        let error = dataset
            .record_data_contribution(DataContribution {
                source: DataSource::Measured { artifact_id: None },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(namespace, 0, 4).unwrap()],
                input_refs: Vec::new(),
                operation_id: None,
            })
            .unwrap_err();

        assert!(
            matches!(error, TGADomainError::InvalidOperation(message) if message.contains("exactly match live rows"))
        );
        assert_eq!(dataset.data_lineage().contributions.len(), 1);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            history_len
        );
        assert_eq!(dataset.undo_depth(), undo_depth);
    }

    #[test]
    fn missing_reserved_row_id_is_rejected_without_reissuing_identity() {
        use crate::Kinetics::experimental_kinetics::row_identity::ROW_ID_COLUMN;

        let csv = make_csv(5, 1592);
        let mut dataset = ds_from_csv(&csv);
        let namespace = dataset.data_lineage().row_namespace.clone();
        dataset.frame = dataset
            .frame
            .select([col("time"), col("temperature"), col("mass")]);
        let before = dataset.data_lineage().clone();

        assert!(matches!(
            dataset.ensure_row_identity(),
            Err(TGADomainError::InvalidOperation(_))
        ));
        assert_eq!(dataset.data_lineage(), &before);
        assert!(
            dataset
                .frame
                .clone()
                .collect_schema()
                .unwrap()
                .get(ROW_ID_COLUMN)
                .is_none()
        );
        assert_eq!(namespace, before.row_namespace);

        let fresh = ds_from_csv(&csv);
        let out = tempfile::NamedTempFile::new().unwrap();
        assert!(
            fresh
                .to_csv_with_units_selected(out.path(), &[ROW_ID_COLUMN])
                .is_err()
        );
    }

    #[test]
    fn csv_import_records_measured_lineage_for_bound_source_columns() {
        let csv = make_csv(5, 1596);
        let dataset = ds_from_csv(&csv);
        let contributions = &dataset.data_lineage().contributions;
        assert_eq!(contributions.len(), 1);
        assert!(matches!(
            contributions[0].source,
            crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Measured { .. }
        ));
        assert_eq!(
            contributions[0].columns,
            vec!["time", "temperature", "mass"]
        );
        assert_eq!(contributions[0].row_ranges[0].first, 0);
        assert_eq!(contributions[0].row_ranges[0].last, 4);
    }

    #[test]
    fn append_uses_high_water_mark_after_tail_trim_and_undo() {
        let first = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            first.path(),
            "time,mass,temperature\n0,10,300\n1,9,301\n2,8,302\n3,7,303\n",
        )
        .unwrap();
        let mut base = ds_from_csv(&first);
        base.frame = base.frame.filter(col("time").lt_eq(lit(1.0)));
        assert_eq!(base.internal_row_ids().unwrap(), vec![0, 1]);
        assert_eq!(base.data_lineage().next_row_id, 4);

        let second = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(second.path(), "time,mass,temperature\n0,6,304\n1,5,305\n").unwrap();
        let continuation = ds_from_csv(&second);
        let appended = base.append_continuation(&continuation).unwrap();
        assert_eq!(appended.internal_row_ids().unwrap(), vec![0, 1, 4, 5]);
        assert_eq!(appended.data_lineage().next_row_id, 6);

        let mut undone = appended;
        undone.undo_last().unwrap();
        assert_eq!(undone.internal_row_ids().unwrap(), vec![0, 1]);
        assert_eq!(undone.data_lineage().next_row_id, 6);
        let appended_again = undone.append_continuation(&continuation).unwrap();
        assert_eq!(appended_again.internal_row_ids().unwrap(), vec![0, 1, 6, 7]);
    }

    #[test]
    fn independent_fork_changes_namespace_but_preserves_row_values() {
        let csv = make_csv(4, 1593);
        let original = ds_from_csv(&csv);
        let fork = original.fork_independent();
        assert_ne!(
            original.data_lineage().row_namespace,
            fork.data_lineage().row_namespace
        );
        assert_eq!(
            original.internal_row_ids().unwrap(),
            fork.internal_row_ids().unwrap()
        );
        assert!(fork.undo_depth() == 0);
        assert_eq!(
            original.frame.clone().collect().unwrap(),
            fork.frame.clone().collect().unwrap()
        );
    }

    #[test]
    fn independent_fork_rekeys_output_rows_but_keeps_origin_references() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataRowReference, DataSource, RowIdRange,
        };

        let csv = make_csv(4, 1597);
        let mut original = ds_from_csv(&csv);
        let original_namespace = original.data_lineage().row_namespace.clone();
        original
            .record_data_contribution(DataContribution {
                source: DataSource::Reconstructed {
                    method: "fit".into(),
                    parameters: Vec::new(),
                },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(original_namespace.clone(), 0, 3).unwrap()],
                input_refs: vec![DataRowReference {
                    namespace: original_namespace.clone(),
                    row_ranges: vec![RowIdRange::new(original_namespace.clone(), 0, 3).unwrap()],
                    columns: vec!["time".into(), "mass".into()],
                }],
                operation_id: None,
            })
            .unwrap();

        let fork = original.fork_independent();
        let fork_namespace = &fork.data_lineage().row_namespace;
        assert_ne!(fork_namespace, &original_namespace);
        let contribution = fork.data_lineage().contributions.last().unwrap();
        assert_eq!(contribution.row_ranges[0].namespace, *fork_namespace);
        assert_eq!(contribution.input_refs[0].namespace, original_namespace);
        assert_eq!(
            contribution.input_refs[0].row_ranges[0].namespace,
            original_namespace
        );
    }

    #[test]
    fn restore_rejects_high_water_mark_below_saved_ids_atomically() {
        let csv = make_csv(3, 1594);
        let mut dataset = ds_from_csv(&csv);
        dataset.data_lineage.next_row_id = 1;
        let original_namespace = dataset.data_lineage.row_namespace.clone();
        let original_ids = dataset.internal_row_ids().unwrap();

        let result = dataset.restore_row_identity("new-namespace".into(), vec![10, 11, 12]);
        assert!(result.is_err());
        assert_eq!(dataset.data_lineage.row_namespace, original_namespace);
        assert_eq!(dataset.internal_row_ids().unwrap(), original_ids);
        assert_eq!(dataset.data_lineage.next_row_id, 1);
    }

    #[test]
    fn row_id_exhaustion_is_reported_without_wrapping() {
        let csv = make_csv(2, 1595);
        let mut dataset = ds_from_csv(&csv);
        let result = dataset.restore_row_identity("overflow-test".into(), vec![u64::MAX]);
        assert!(result.is_err());
        assert_eq!(dataset.internal_row_ids().unwrap(), vec![0, 1]);
        assert_ne!(dataset.data_lineage.row_namespace, "overflow-test");
    }

    #[test]
    fn sorting_preserves_lineage_and_cut_removes_only_deleted_row_references() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataSource, RowIdRange,
        };

        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0,10,300\n2,8,302\n1,9,301\n",
        )
        .unwrap();
        let mut dataset = ds_from_csv(&csv);
        let namespace = dataset.data_lineage().row_namespace.clone();
        dataset
            .record_data_contribution(DataContribution {
                source: DataSource::Measured { artifact_id: None },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(namespace.clone(), 0, 2).unwrap()],
                input_refs: Vec::new(),
                operation_id: None,
            })
            .unwrap();

        dataset.sort_by_bound_time_inplace().unwrap();
        assert_eq!(dataset.internal_row_ids().unwrap(), vec![0, 2, 1]);
        assert_eq!(
            dataset.data_lineage().contributions[0].row_ranges,
            vec![RowIdRange::new(namespace.clone(), 0, 2).unwrap()]
        );

        let dataset = dataset.cut_interval("time", 0.5, 1.5).unwrap();
        assert_eq!(dataset.internal_row_ids().unwrap(), vec![0, 1]);
        assert_eq!(
            dataset.data_lineage().contributions[0].row_ranges,
            vec![RowIdRange::new(namespace, 0, 1).unwrap()]
        );
    }

    #[test]
    fn invalid_row_deletion_is_rejected_without_changing_frame_or_history() {
        let csv = make_csv(3, 156);
        let mut dataset = ds_from_csv(&csv);
        let original_history_len = dataset.history_of_operations.vector_of_operations.len();

        assert!(dataset.delete_rows_by_index(&[]).is_err());
        assert!(dataset.delete_rows_by_index(&[1, 1]).is_err());
        assert!(dataset.delete_rows_by_index(&[3]).is_err());

        assert_eq!(dataset.frame.clone().collect().unwrap().height(), 3);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            original_history_len
        );
        assert_eq!(dataset.undo_depth(), 0);
    }

    #[test]
    fn replacing_one_numeric_cell_preserves_other_values_and_can_be_undone() {
        let csv = make_csv(4, 157);
        let mut dataset = ds_from_csv(&csv);
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0, 3.0],
            "mass" => [Some(10.0), Some(9.0), None, Some(7.0)],
            "temperature" => [300.0, 301.0, 302.0, 303.0]
        )
        .unwrap()
        .lazy();

        dataset
            .replace_numeric_cell_at_row("mass", 1, 9.0, 8.5)
            .unwrap();
        let updated = dataset.frame.clone().collect().unwrap();
        assert_eq!(
            updated
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            vec![Some(10.0), Some(8.5), None, Some(7.0)]
        );
        assert_eq!(
            updated
                .column("temperature")
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .collect::<Vec<_>>(),
            vec![300.0, 301.0, 302.0, 303.0]
        );
        assert!(
            dataset
                .history_of_operations
                .feed_text()
                .contains("replace_numeric_cell_at_row")
        );
        assert_eq!(dataset.undo_depth(), 1);

        dataset.undo_last().unwrap();
        let restored = dataset.frame.clone().collect().unwrap();
        assert_eq!(
            restored
                .column("mass")
                .unwrap()
                .f64()
                .unwrap()
                .iter()
                .collect::<Vec<_>>(),
            vec![Some(10.0), Some(9.0), None, Some(7.0)]
        );
    }

    #[test]
    fn cell_replacement_rejects_stale_values_and_invalid_targets_without_mutation() {
        let csv = make_csv(3, 158);
        let mut dataset = ds_from_csv(&csv);
        let original_history_len = dataset.history_of_operations.vector_of_operations.len();

        assert!(
            dataset
                .replace_numeric_cell_at_row("mass", 1, 999.0, 8.0)
                .is_err()
        );
        assert!(
            dataset
                .replace_numeric_cell_at_row("mass", 3, 10.0, 8.0)
                .is_err()
        );
        assert!(
            dataset
                .replace_numeric_cell_at_row("mass", 1, 10.0, f64::NAN)
                .is_err()
        );

        assert_eq!(dataset.frame.clone().collect().unwrap().height(), 3);
        assert_eq!(
            dataset.history_of_operations.vector_of_operations.len(),
            original_history_len
        );
        assert_eq!(dataset.undo_depth(), 0);
    }

    #[test]
    fn full_column_tsv_preserves_source_rows_nulls_and_units() {
        let mut dataset = ds_from_csv(&make_csv(3, 159));
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "mass" => [Some(10.0), None, Some(8.25)],
            "temperature" => [300.0, 301.0, 302.0]
        )
        .unwrap()
        .lazy();
        dataset.schema.columns.get_mut("mass").unwrap().unit = Unit::Milligram;

        let (tsv, row_count) = dataset.numeric_column_tsv("mass").unwrap();

        assert_eq!(row_count, 3);
        assert_eq!(
            tsv,
            "source_row\tmass [Milligram]\n0\t10\n1\tnull\n2\t8.25\n"
        );
        assert!(dataset.numeric_column_tsv("missing").is_err());
    }

    #[test]
    fn numeric_column_diagnostics_count_invalid_values_and_time_order_issues() {
        let mut dataset = ds_from_csv(&make_csv(7, 160));
        dataset.frame = df!(
            "time" => [Some(0.0), Some(1.0), Some(1.0), Some(0.5), Some(f64::NAN), Some(f64::INFINITY), None],
            "mass" => [10.0, 9.0, 8.0, 7.0, 6.0, 5.0, 4.0]
        )
        .unwrap()
        .lazy();

        let report = dataset.numeric_column_diagnostics("time").unwrap();
        assert_eq!(report.row_count, 7);
        assert_eq!(report.finite_count, 4);
        assert_eq!(report.null_count, 1);
        assert_eq!(report.nan_count, 1);
        assert_eq!(report.infinite_count, 1);
        assert_eq!(report.finite_min, Some(0.0));
        assert_eq!(report.finite_max, Some(1.0));
        let order = report.time_order.unwrap();
        assert_eq!(order.duplicate_count, 1);
        assert_eq!(order.decreasing_count, 1);
        assert_eq!(order.duplicate_examples[0].index, 2);
        assert_eq!(order.decreasing_examples[0].index, 3);

        let mass_report = dataset.numeric_column_diagnostics("mass").unwrap();
        assert!(mass_report.time_order.is_none());
        assert_eq!(mass_report.finite_min, Some(4.0));
        assert_eq!(mass_report.finite_max, Some(10.0));
    }

    #[test]
    fn domain_error_context_keeps_typed_source() {
        let error = TGADomainError::NoConvergence {
            method: "test solver".into(),
            details: "iteration limit reached".into(),
        }
        .with_context("fit", Some("exp-1"), Some("mass"));

        match &error {
            TGADomainError::OperationContext {
                experiment_id,
                column,
                operation,
                source,
            } => {
                assert_eq!(experiment_id.as_deref(), Some("exp-1"));
                assert_eq!(column.as_deref(), Some("mass"));
                assert_eq!(operation, "fit");
                assert!(matches!(
                    source.as_ref(),
                    TGADomainError::NoConvergence { method, .. } if method == "test solver"
                ));
            }
            other => panic!("expected contextual error, got {other:?}"),
        }

        let source = std::error::Error::source(&error).unwrap();
        assert!(matches!(
            source.downcast_ref::<TGADomainError>(),
            Some(TGADomainError::NoConvergence { .. })
        ));
    }

    #[test]
    fn all_binding_entry_points_reject_non_numeric_columns_atomically() {
        let csv = make_csv(12, 907);
        let mut ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        frame
            .with_column(Series::new("label".into(), vec!["a"; frame.height()]).into())
            .unwrap();
        ds.frame = frame.lazy();
        ds.schema.columns.insert(
            "label".to_string(),
            ColumnMeta::raw("label", Unit::Unknown, ColumnNature::Unknown),
        );

        let original_meta = ds.schema.columns["label"].clone();
        let original_schema = ds.schema.clone();
        let original_history = ds.history_of_operations.vector_of_operations.len();
        let original_undo_depth = ds.undo_depth();

        assert!(matches!(
            ds.bind_time_inplace("label", Unit::Second),
            Err(TGADomainError::NonNumericColumn { .. })
        ));
        assert!(matches!(
            ds.bind_temperature_inplace("label", Unit::Kelvin),
            Err(TGADomainError::NonNumericColumn { .. })
        ));
        assert!(matches!(
            ds.bind_mass_inplace("label", Unit::Milligram),
            Err(TGADomainError::NonNumericColumn { .. })
        ));
        assert!(matches!(
            ds.bind_column_inplace(ColumnRole::Time, "label", Unit::Second),
            Err(TGADomainError::NonNumericColumn { .. })
        ));

        assert_eq!(ds.schema.columns["label"].unit, original_meta.unit);
        assert_eq!(ds.schema.columns["label"].nature, original_meta.nature);
        assert_eq!(ds.schema.time, original_schema.time);
        assert_eq!(ds.schema.temperature, original_schema.temperature);
        assert_eq!(ds.schema.mass, original_schema.mass);
        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            original_history
        );
        assert_eq!(ds.undo_depth(), original_undo_depth);
    }

    #[test]
    fn rebinding_keeps_column_origin_and_previous_provenance_steps() {
        let csv = make_csv(12, 908);
        let mut ds = ds_from_csv(&csv);
        let original_origin = ds.schema.columns["mass"].origin;
        let original_provenance = ds.schema.columns["mass"].provenance.clone();

        ds.bind_mass_inplace("mass", Unit::Gram).unwrap();
        ds.bind_mass_inplace("mass", Unit::Milligram).unwrap();

        let meta = &ds.schema.columns["mass"];
        assert_eq!(meta.origin, original_origin);
        assert_eq!(meta.unit, Unit::Milligram);
        assert_eq!(meta.nature, ColumnNature::Mass);
        assert_eq!(
            meta.provenance.steps[0].output_column,
            original_provenance.steps[0].output_column
        );
        assert_eq!(
            meta.provenance.steps[0].input_columns,
            original_provenance.steps[0].input_columns
        );
        assert_eq!(
            meta.provenance.steps.len(),
            original_provenance.steps.len() + 2
        );
    }

    #[test]
    fn cut_interval_has_one_history_record_and_one_matching_undo() {
        let csv = make_csv(32, 909);
        let ds = ds_from_csv(&csv);
        let original_height = ds.frame.clone().collect().unwrap().height();
        let original_history_len = ds.history_of_operations.vector_of_operations.len();

        let mut cut = ds.cut_interval("time", 1.0, 2.0).unwrap();
        assert_eq!(
            cut.history_of_operations.vector_of_operations.len(),
            original_history_len + 1
        );
        assert_eq!(
            cut.history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .operation_name,
            "cut_interval"
        );

        cut.undo_last().unwrap();
        assert_eq!(cut.frame.collect().unwrap().height(), original_height);
        assert_eq!(
            cut.history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .operation_name,
            "undo_last"
        );
    }

    #[test]
    fn normalize_txt_to_csv_writes_header_and_rows() {
        let csv = make_csv(1_000, 42);
        let content = std::fs::read_to_string(csv.path()).unwrap();
        let mut lines = content.lines();
        assert_eq!(lines.next().unwrap(), "time,mass,temperature");
        // header + data lines
        assert_eq!(content.lines().count(), 1_000 + 1);
        // check parseability of a data line (skip header)
        let parts: Vec<&str> = lines.next().unwrap().split(',').collect();
        assert_eq!(parts.len(), 3);
        for p in parts {
            p.parse::<f64>().unwrap();
        }
    }

    #[test]
    fn from_csv_sets_schema_and_can_collect() {
        let csv = make_csv(500, 1);
        let ds = ds_from_csv(&csv);
        assert_eq!(ds.schema.time.clone().unwrap(), "time");
        assert_eq!(ds.schema.temperature.clone().unwrap(), "temperature");
        assert_eq!(ds.schema.mass.clone().unwrap(), "mass");
        assert_eq!(ds.schema.columns.get("time").unwrap().unit, Unit::Second);
        assert_eq!(
            ds.schema.columns.get("temperature").unwrap().unit,
            Unit::Celsius
        );
        assert_eq!(ds.schema.columns.get("mass").unwrap().unit, Unit::Milligram);

        let df = ds.frame.collect().unwrap();
        assert_eq!(df.height(), 500);
        assert!(df.column("time").is_ok());
        assert!(df.column("mass").is_ok());
        assert!(df.column("temperature").is_ok());
    }

    #[test]
    fn from_csv_rejects_one_column_bound_to_multiple_primary_roles() {
        let csv = make_csv(8, 110);
        let result = TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "time", "mass");
        assert!(result.is_err());
    }

    #[test]
    fn sort_by_bound_time_keeps_row_alignment() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0.0,10.0,100.0\n2.0,20.0,200.0\n1.0,15.0,150.0\n",
        )
        .unwrap();

        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap()
            .sort_by_bound_time()
            .unwrap();

        assert_eq!(ds.internal_row_ids().unwrap(), vec![0, 2, 1]);

        let df = ds.frame.collect().unwrap();
        let time: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let temp: Vec<f64> = df
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();

        assert_eq!(time, vec![0.0, 1.0, 2.0]);
        assert_eq!(mass, vec![10.0, 15.0, 20.0]);
        assert_eq!(temp, vec![100.0, 150.0, 200.0]);
    }

    #[test]
    fn time_monotonicity_report_detects_decrease_and_preserves_old_contract() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0.0,10.0,100.0\n2.0,20.0,200.0\n1.0,15.0,150.0\n",
        )
        .unwrap();

        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap();

        let report = ds.time_monotonicity_report().unwrap();
        assert_eq!(report.time_column, "time");
        assert_eq!(report.len, 3);
        assert!(report.sortable_without_data_loss);
        assert!(!report.is_strictly_increasing);
        assert!(report.null_indices.is_empty());
        assert!(report.nan_indices.is_empty());
        assert!(report.infinite_indices.is_empty());
        assert_eq!(report.decreasing_pairs.len(), 1);
        assert_eq!(report.decreasing_pairs[0].index, 2);
        assert_eq!(report.decreasing_pairs[0].previous, 2.0);
        assert_eq!(report.decreasing_pairs[0].current, 1.0);
        assert_eq!(ds.monotony_of_time_check().unwrap(), vec![1.0]);
    }

    #[test]
    fn time_monotonicity_report_detects_duplicate_timestamps() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0.0,10.0,300.0\n1.0,9.0,301.0\n1.0,8.0,302.0\n",
        )
        .unwrap();

        let ds = ds_from_csv(&csv).bind_time("time", Unit::Second).unwrap();
        let report = ds.time_monotonicity_report().unwrap();

        assert!(report.sortable_without_data_loss);
        assert!(!report.is_strictly_increasing);
        assert_eq!(report.duplicate_pairs.len(), 1);
        assert_eq!(report.duplicate_pairs[0].index, 2);
        assert_eq!(report.duplicate_pairs[0].previous, 1.0);
        assert_eq!(report.duplicate_pairs[0].current, 1.0);
        assert_eq!(ds.monotony_of_time_check().unwrap(), vec![1.0]);
    }

    #[test]
    fn sort_by_bound_time_rejects_invalid_time_values() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0.0,10.0,100.0\nNaN,20.0,200.0\n1.0,15.0,150.0\n",
        )
        .unwrap();

        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap()
            .bind_temperature("temperature", Unit::Celsius)
            .unwrap();

        let err = ds.sort_by_bound_time().unwrap_err();
        match err {
            TGADomainError::InvalidOperation(msg) => {
                assert!(msg.contains("NaNs"));
                assert!(msg.contains("time"));
            }
            other => panic!("unexpected error: {:?}", other),
        }
    }

    #[test]
    fn cut_interval_preserves_alignment() {
        let csv = make_csv(1_000, 42);
        let ds = ds_from_csv(&csv);

        let ds2 = ds.cut_time_interval(10.0, 20.0).unwrap();
        let df = ds2.frame.collect().unwrap();

        let n = df.height();
        assert!(n > 0);
        assert_eq!(df.column("time").unwrap().len(), n);
        assert_eq!(df.column("mass").unwrap().len(), n);
        assert_eq!(df.column("temperature").unwrap().len(), n);
    }

    #[test]
    fn trim_range_limits_time_inclusive() {
        let csv = make_csv(2_000, 7);
        let ds = ds_from_csv(&csv);
        let ds_trim = ds.trim_range("time", 5.0, 50.0).unwrap();
        let df = ds_trim.frame.collect().unwrap();
        assert!(df.height() > 0);
        let time: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let min_t = time.iter().copied().fold(f64::INFINITY, f64::min);
        let max_t = time.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(min_t >= 5.0 - 1e-12);
        assert!(max_t <= 50.0 + 1e-12);
    }

    #[test]
    fn trim_range_inverse_removes_time_interval_inclusive() {
        let csv = make_csv(2_000, 70);
        let ds = ds_from_csv(&csv);
        let ds_trim = ds.trim_range_inverse("time", 5.0, 50.0).unwrap();
        let df = ds_trim.frame.collect().unwrap();
        assert!(df.height() > 0);
        let time: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!(time.iter().all(|&t| t < 5.0 || t > 50.0));
    }

    #[test]
    fn cut_range_inverse_x_or_y_removes_selected_axis_interval() {
        let csv = make_csv(2_000, 71);
        let ds = ds_from_csv(&csv)
            .set_oneframeplot_x("time")
            .unwrap()
            .set_oneframeplot_y("mass")
            .unwrap()
            .cut_range_inverse_x_or_y(XY::X, 5.0, 50.0)
            .unwrap();

        let x = ds.get_x_as_vec().unwrap();
        let y = ds.get_y_as_vec().unwrap();
        assert_eq!(x.len(), y.len());
        assert!(x.iter().all(|&t| t < 5.0 || t > 50.0));
    }

    #[test]
    fn vector_getters_reject_nulls_instead_of_compacting_rows() {
        let csv = make_csv(40, 7101);
        let mut ds = ds_from_csv(&csv)
            .set_oneframeplot_x("time")
            .unwrap()
            .set_oneframeplot_y("mass")
            .unwrap();
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut mass = frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        mass[7] = None;
        frame
            .with_column(Series::new("mass".into(), mass).into())
            .unwrap();
        ds.frame = frame.lazy();

        assert!(ds.get_mass().is_err());
        assert!(ds.get_y_as_vec().is_err());
        assert_eq!(ds.frame.clone().collect().unwrap().height(), 40);
    }

    #[test]
    fn scale_columns_multiplies_mass() {
        let csv = make_csv(500, 9);
        let ds_base = ds_from_csv(&csv);
        let ds_scaled = ds_from_csv(&csv).scale_columns(&["mass"], 2.0);

        let df_base = ds_base.frame.collect().unwrap();
        let df_scaled = ds_scaled.frame.collect().unwrap();

        let m0: Vec<f64> = df_base
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let m1: Vec<f64> = df_scaled
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert_eq!(m0.len(), m1.len());
        for (a, b) in m0.iter().zip(m1.iter()) {
            assert!((b - 2.0 * a).abs() < 1e-9);
        }
    }

    #[test]
    fn offset_column_shifts_time() {
        let csv = make_csv(300, 10);
        let ds_base = ds_from_csv(&csv);
        let ds_off = ds_from_csv(&csv).offset_column("time", 5.0);

        let df0 = df_collect_col(&ds_base, "time");
        let df1 = df_collect_col(&ds_off, "time");
        assert_eq!(df0.len(), df1.len());
        for (a, b) in df0.iter().zip(df1.iter()) {
            assert!((b - (a + 5.0)).abs() < 1e-12);
        }
    }

    #[test]
    fn celsius_to_kelvin_updates_schema_and_values() {
        let csv = make_csv(400, 11);
        let ds_base = ds_from_csv(&csv);
        let ds_kelvin = ds_from_csv(&csv).celsius_to_kelvin().unwrap();
        let temp_col = ds_kelvin.schema.temperature.clone().unwrap();
        assert_eq!(
            ds_kelvin.schema.columns.get(&temp_col).unwrap().unit,
            Unit::Kelvin
        );
        assert_eq!(
            ds_kelvin.schema.columns.get(&temp_col).unwrap().origin,
            ColumnOrigin::PolarsDerived
        );

        let t0 = df_collect_col(&ds_base, "temperature");
        let t1 = df_collect_col(&ds_kelvin, "temperature");
        assert_eq!(t0.len(), t1.len());
        for (a, b) in t0.iter().zip(t1.iter()) {
            assert!((b - (a + 273.15)).abs() < 1e-9);
        }
    }

    #[test]
    fn seconds_to_hours_updates_schema_and_values() {
        let csv = make_csv(400, 12);
        let ds_base = ds_from_csv(&csv);
        let ds_hr = ds_from_csv(&csv).seconds_to_hours().unwrap();
        let time_col = ds_hr.schema.time.clone().unwrap();
        assert_eq!(
            ds_hr.schema.columns.get(&time_col).unwrap().unit,
            Unit::Hour
        );
        assert_eq!(
            ds_hr.schema.columns.get(&time_col).unwrap().origin,
            ColumnOrigin::PolarsDerived
        );

        let t0 = df_collect_col(&ds_base, "time");
        let t1 = df_collect_col(&ds_hr, "time");
        for (a, b) in t0.iter().zip(t1.iter()) {
            assert!((b - (a / 3600.0)).abs() < 1e-12);
        }
    }

    #[test]
    fn seconds_to_hours_is_idempotent_when_time_is_already_in_hours() {
        let csv = make_csv(400, 12);
        let ds_hr = ds_from_csv(&csv).seconds_to_hours().unwrap();
        let once = df_collect_col(&ds_hr, "time");
        let twice = ds_hr.clone().seconds_to_hours().unwrap();
        let after = df_collect_col(&twice, "time");

        assert_eq!(twice.schema.columns.get("time").unwrap().unit, Unit::Hour);
        assert_eq!(once, after);
    }

    #[test]
    fn role_dependent_operations_return_typed_errors_when_binding_is_missing() {
        let csv = make_csv(20, 121);
        let ds = ds_from_csv(&csv);

        let mut without_time = ds.clone();
        without_time.schema.time = None;
        assert!(matches!(
            without_time.clone().cut_time_interval(1.0, 2.0),
            Err(TGADomainError::TimeNotBound)
        ));
        assert!(matches!(
            without_time.clone().cut_after_time(2.0),
            Err(TGADomainError::TimeNotBound)
        ));
        let history_before = without_time
            .history_of_operations
            .vector_of_operations
            .len();
        assert!(matches!(
            without_time.seconds_to_hours_inplace(),
            Err(TGADomainError::TimeNotBound)
        ));
        assert_eq!(
            without_time
                .history_of_operations
                .vector_of_operations
                .len(),
            history_before
        );

        let mut without_temperature = ds.clone();
        without_temperature.schema.temperature = None;
        assert!(matches!(
            without_temperature.celsius_to_kelvin_inplace(),
            Err(TGADomainError::TemperatureNotBound)
        ));

        let mut without_mass = ds;
        without_mass.schema.mass = None;
        assert!(matches!(
            without_mass.calibrate_mass_from_voltage(2.0, 1.0),
            Err(TGADomainError::MassNotBound)
        ));
    }

    #[test]
    fn calibrate_mass_from_voltage_applies_linear_transform_and_updates_meta() {
        let csv = make_csv(350, 13);
        let ds_base = ds_from_csv(&csv);
        let ds_cal = ds_from_csv(&csv)
            .calibrate_mass_from_voltage(3.0, 5.0)
            .unwrap();
        let mass_col = ds_cal.schema.mass.clone().unwrap();
        assert_eq!(
            ds_cal.schema.columns.get(&mass_col).unwrap().unit,
            Unit::Milligram
        );
        assert_eq!(
            ds_cal.schema.columns.get(&mass_col).unwrap().origin,
            ColumnOrigin::PolarsDerived
        );

        let m0 = df_collect_col(&ds_base, "mass");
        let m1 = df_collect_col(&ds_cal, "mass");
        for (a, b) in m0.iter().zip(m1.iter()) {
            assert!((b - (3.0 * a + 5.0)).abs() < 1e-9);
        }
    }

    #[test]
    fn materialize_returns_expected_vectors() {
        let csv = make_csv(123, 21);
        let ds = ds_from_csv(&csv);
        let nb = ds.materialize("time", &["mass", "temperature"]).unwrap();
        assert_eq!(nb.grid.len(), 123);
        assert!(nb.columns.contains_key("mass"));
        assert!(nb.columns.contains_key("temperature"));
        assert_eq!(nb.columns["mass"].len(), 123);
        assert_eq!(nb.columns["temperature"].len(), 123);

        // spot check equality with collected DataFrame values
        let df = ds_from_csv(&csv).frame.collect().unwrap();
        let time: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!((nb.grid[0] - time[0]).abs() < 1e-12);
        assert!((nb.grid[122] - time[122]).abs() < 1e-12);
    }

    #[test]
    fn one_row_dataset_materializes_and_supports_logged_operation_and_undo() {
        let ds = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time: vec![0.0],
            temperature: vec![300.0],
            mass: vec![10.0],
        })
        .unwrap();

        let block = ds.materialize("time", &["mass", "temperature"]).unwrap();
        assert_eq!(block.grid.as_slice(), &[0.0]);
        assert_eq!(block.columns["mass"].as_slice(), &[10.0]);
        assert_eq!(block.columns["temperature"].as_slice(), &[300.0]);

        let scaled = ds.scale_column("mass", 2.0);
        assert_eq!(
            scaled.column_as_array1("mass").unwrap().as_slice().unwrap(),
            &[20.0]
        );
        assert!(
            scaled
                .history_of_operations
                .feed_text()
                .contains("scale_column")
        );

        let mut restored = scaled;
        restored.undo_last().unwrap();
        assert_eq!(
            restored
                .column_as_array1("mass")
                .unwrap()
                .as_slice()
                .unwrap(),
            &[10.0]
        );
    }

    #[test]
    fn materialize_drops_null_rows_with_one_shared_mask() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0,10,300\n1,,301\n2,8,\n3,7,303\n",
        )
        .unwrap();
        let ds = TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "temperature", "mass")
            .unwrap();

        let block = ds.materialize("time", &["mass", "temperature"]).unwrap();
        assert_eq!(*block.grid, vec![0.0, 3.0]);
        assert_eq!(*block.columns["mass"], vec![10.0, 7.0]);
        assert_eq!(*block.columns["temperature"], vec![300.0, 303.0]);
        assert_eq!(block.grid.len(), block.columns["mass"].len());
        assert_eq!(block.grid.len(), block.columns["temperature"].len());
    }

    #[test]
    fn materialize_trims_derivative_edges_without_breaking_alignment() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "time,mass,temperature\n0,10,300\n1,9,301\n2,8,302\n3,7,303\n4,6,304\n",
        )
        .unwrap();
        let ds = TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "temperature", "mass")
            .unwrap()
            .derive_mass_rate("dm_dt")
            .unwrap();

        let block = ds.materialize("time", &["dm_dt"]).unwrap();
        assert_eq!(*block.grid, vec![1.0, 2.0, 3.0]);
        assert_eq!(block.columns["dm_dt"].len(), 3);
        assert!(block.columns["dm_dt"].iter().all(|rate| rate.is_finite()));
    }

    #[test]
    fn materialize_rejects_non_finite_values_and_non_monotonic_bound_time() {
        let non_finite = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            non_finite.path(),
            "time,mass,temperature\n0,10,300\n1,NaN,301\n",
        )
        .unwrap();
        let ds = TGADataset::from_csv(
            non_finite.path().to_str().unwrap(),
            "time",
            "temperature",
            "mass",
        )
        .unwrap();
        assert!(ds.materialize("time", &["mass"]).is_err());

        let non_monotonic = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            non_monotonic.path(),
            "time,mass,temperature\n0,10,300\n2,9,301\n1,8,302\n",
        )
        .unwrap();
        let ds = TGADataset::from_csv(
            non_monotonic.path().to_str().unwrap(),
            "time",
            "temperature",
            "mass",
        )
        .unwrap();
        assert!(ds.materialize("time", &["mass"]).is_err());
    }

    #[test]
    fn add_numeric_column_inserts_column_and_is_retrievable() {
        let csv = make_csv(200, 30);
        let ds = ds_from_csv(&csv);
        // build a deterministic vector: index as f64
        let df0 = ds.frame.clone().collect().unwrap();
        let n = df0.height();
        let data: Arc<Vec<f64>> = Arc::new((0..n).map(|i| i as f64).collect());

        let ds2 = ds
            .add_numeric_column(
                "row_index",
                Unit::Dimensionless,
                data,
                ColumnNature::Unknown,
            )
            .unwrap();

        // column is present and materializable
        let nb = ds2.materialize("time", &["row_index"]).unwrap();
        assert_eq!(nb.grid.len(), n);
        let idx = nb.columns.get("row_index").unwrap();
        assert_eq!(idx.len(), n);
        assert!((idx[0] - 0.0).abs() < 1e-12);
        assert!((idx[n - 1] - (n as f64 - 1.0)).abs() < 1e-12);

        // schema updated
        let meta = ds2.schema.columns.get("row_index").unwrap();
        assert_eq!(meta.name, "row_index");
        assert_eq!(meta.unit, Unit::Dimensionless);
        assert_eq!(meta.origin, ColumnOrigin::NumericDerived);
    }

    #[test]
    fn cut_before_time_keeps_min_time() {
        let csv = make_csv(600, 77);
        let ds = ds_from_csv(&csv);
        let t_start = 12.3;
        let df = ds
            .cut_before_time(t_start)
            .unwrap()
            .frame
            .collect()
            .unwrap();
        let t: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let min_t = t.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(min_t >= t_start - 1e-12);
    }

    #[test]
    fn cut_before_time_without_binding_returns_error() {
        let result = TGADataset::default().cut_before_time(1.0);
        assert!(matches!(result, Err(TGADomainError::TimeNotBound)));
    }

    #[test]
    fn filter_by_mask_applies_predicate() {
        let csv = make_csv(500, 88);
        let ds = ds_from_csv(&csv);
        let th = 15.0; // seconds
        let ds2 = ds.filter_by_mask(col("time").lt(lit(th))).unwrap();
        let df = ds2.frame.collect().unwrap();
        let t: Vec<f64> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!(t.iter().all(|&x| x < th + 1e-12));
        assert!(df.height() > 0);
    }

    #[test]
    fn with_column_expr_adds_and_computes_column() {
        let csv = make_csv(250, 99);
        let ds = ds_from_csv(&csv);
        let meta = ColumnMeta::new(
            "temp_plus10",
            Unit::Celsius,
            ColumnOrigin::PolarsDerived,
            ColumnNature::Temperature,
            ColumnProvenance::manual(
                "temp_plus10",
                "with_column_expr",
                Some("temperature + 10".to_string()),
            ),
        );
        let ds2 = ds
            .with_column_expr(meta.clone(), col("temperature") + lit(10.0))
            .unwrap();
        // schema contains the derived column
        assert!(ds2.schema.columns.contains_key("temp_plus10"));

        let df = ds2.frame.collect().unwrap();
        let t: Vec<f64> = df
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let t10: Vec<f64> = df
            .column("temp_plus10")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (a, b) in t.iter().zip(t10.iter()) {
            assert!((b - (a + 10.0)).abs() < 1e-12);
        }
    }

    // helper to collect a single f64 column from a lazy dataset
    fn df_collect_col(ds: &TGADataset, name: &str) -> Vec<f64> {
        ds.frame
            .clone()
            .collect()
            .unwrap()
            .column(name)
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect()
    }

    #[test]
    fn test_dataset_correctness() {
        let cfg = VirtualTGAConfig {
            n_points: 2000,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.1 },
            m0: 10.0,
            k: 1e-3,
            mass_noise: NoiseModel { sigma: 1e-4 },
            spikes: None,
            seed: 1,
        };

        let v = VirtualTGA::generate(&cfg).unwrap();
        let txt = v.write_txt().unwrap();
        let csv = tempfile::NamedTempFile::new().unwrap();

        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();

        let ds = TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "temperature", "mass")
            .unwrap();
        let schema = &ds.schema;
        println!("schema {:?}", schema);
        let temp = schema.temperature.clone().unwrap();
        let mass = schema.mass.clone().unwrap();
        println!("names {}, {}", temp, mass);
        let termo_meta = ds.schema.columns.get(&temp).unwrap();
        let mass_meta = ds.schema.columns.get(&mass).unwrap();
        println!("{:?}, {:?}", termo_meta, mass_meta);
    }

    #[test]
    fn mass_rate_is_negative_on_average() {
        let cfg = VirtualTGAConfig {
            n_points: 2000,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.1 },
            m0: 10.0,
            k: 1e-3,
            mass_noise: NoiseModel { sigma: 1e-4 },
            spikes: None,
            seed: 1,
        };

        let v = VirtualTGA::generate(&cfg).unwrap();
        let txt = v.write_txt().unwrap();
        let csv = tempfile::NamedTempFile::new().unwrap();

        TGADataset::normalize_txt_to_csv(txt.path(), csv.path()).unwrap();

        let ds = TGADataset::from_csv(csv.path().to_str().unwrap(), "time", "temperature", "mass")
            .unwrap();

        let ds = ds.derive_mass_rate("dm_dt").unwrap();
        let df = ds.frame.collect().unwrap();

        let mean = df.column("dm_dt").unwrap().f64().unwrap().mean().unwrap();

        assert!(mean < 0.0);
    }

    #[test]
    fn mean_on_interval_matches_manual_average() {
        let csv = make_csv(1000, 123);
        let ds = ds_from_csv(&csv);
        let df = ds.frame.clone().collect().unwrap();
        let from = 5.0;
        let to = 10.0;
        let m = ds.mean_on_interval("mass", "time", from, to).unwrap();

        let mask: Vec<bool> = df
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .map(|t| t >= from && t <= to)
            .collect();
        let mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let mut sum = 0.0;
        let mut cnt = 0usize;
        for (v, keep) in mass.into_iter().zip(mask.into_iter()) {
            if keep {
                sum += v;
                cnt += 1;
            }
        }
        let avg = sum / cnt as f64;
        assert!((m - avg).abs() < 1e-9);
    }

    #[test]
    fn empty_aggregates_and_zero_baseline_return_domain_errors() {
        let csv = make_csv(40, 122);
        let mut ds = ds_from_csv(&csv);
        assert!(matches!(
            ds.mean_on_interval("mass", "time", 1.0e9, 1.0e9 + 1.0),
            Err(TGADomainError::EmptyColumn(column)) if column == "mass"
        ));

        ds.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [0.0, 0.0, 0.0]
        )
        .unwrap()
        .lazy();
        assert!(matches!(
            ds.derive_dimensionless_mass(0.0, 2.0),
            Err(TGADomainError::InvalidReferenceMass)
        ));
    }

    #[test]
    fn mean_on_interval_on_own_range_matches_manual() {
        let csv = make_csv(1000, 123);
        let ds = ds_from_csv(&csv);
        let df = ds.frame.clone().collect().unwrap();
        let from = 5.0;
        let to = 10.0;
        let m = ds.mean_on_interval_on_own_range("mass", from, to).unwrap();

        let mask: Vec<bool> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .map(|v| v >= from && v <= to)
            .collect();
        let mass: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let mut sum = 0.0;
        let mut cnt = 0usize;
        for (v, keep) in mass.into_iter().zip(mask.into_iter()) {
            if keep {
                sum += v;
                cnt += 1;
            }
        }
        let avg = sum / cnt as f64;
        assert!((m - avg).abs() < 1e-9);
    }

    #[test]
    fn mean_on_column_matches_manual() {
        let csv = make_csv(1000, 123);
        let ds = ds_from_csv(&csv);
        let df = ds.frame.clone().collect().unwrap();
        let m = ds.mean_on_column("mass").unwrap();
        let manual = df.column("mass").unwrap().f64().unwrap().mean().unwrap();
        assert_eq!(m, manual);
    }

    #[test]
    fn exp_and_ln_columns_added_and_correct() {
        let csv = make_csv(200, 321);
        let ds = ds_from_csv(&csv);

        // shift mass positive if needed (generator should already be >0)
        let ds_ln = ds.clone().ln_column("mass").unwrap();
        let ds_exp = ds.clone().exp_column("mass").unwrap();

        // ln_mass exists and equals ln(mass)
        let df_ln = ds_ln.frame.collect().unwrap();
        let mass: Vec<f64> = df_ln
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let ln_mass: Vec<f64> = df_ln
            .column("ln_mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (m, l) in mass.iter().zip(ln_mass.iter()) {
            assert!((l - m.ln()).abs() < 1e-9);
        }

        // exp_mass exists and equals exp(mass)
        let df_exp = ds_exp.frame.collect().unwrap();
        let mass2: Vec<f64> = df_exp
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let exp_mass: Vec<f64> = df_exp
            .column("exp_mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (m, e) in mass2.iter().zip(exp_mass.iter()) {
            assert!((e - m.exp()).abs() < 1e-9);
        }
    }

    #[test]
    fn exp_column_accepts_negative_inputs() {
        let csv = make_csv(3, 321);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!("mass" => [-1.0, -2.0]).unwrap().lazy();

        let result = ds.exp_column("mass").unwrap();
        let values: Vec<f64> = result
            .frame
            .collect()
            .unwrap()
            .column("exp_mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert!((values[0] - (-1.0f64).exp()).abs() < 1e-12);
        assert!((values[1] - (-2.0f64).exp()).abs() < 1e-12);
    }

    #[test]
    fn dimensionless_and_conversion_columns() {
        let csv = make_csv(800, 456);
        let ds = ds_from_csv(&csv);
        // Choose averaging window on early time where mass ~ m0
        let ds_dim = ds
            .derive_dimensionless_mass(0.0, 5.0)
            .unwrap()
            .derive_conversion()
            .unwrap();

        // check schema has both
        assert!(ds_dim.schema.columns.contains_key("alpha"));
        assert!(ds_dim.schema.columns.contains_key("eta"));

        let df = ds_dim.frame.collect().unwrap();
        let m_dim: Vec<f64> = df
            .column("alpha")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let conv: Vec<f64> = df
            .column("eta")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (z, c) in m_dim.iter().zip(conv.iter()) {
            assert!((c - (1.0 - z)).abs() < 1e-12);
            assert!((*z + *c - 1.0).abs() < 1e-12);
        }
        assert_eq!(
            ds_dim.schema.columns.get("alpha").unwrap().unit,
            Unit::Dimensionless
        );
        assert_eq!(
            ds_dim.schema.columns.get("eta").unwrap().unit,
            Unit::Dimensionless
        );
    }

    #[test]
    fn dimensionless_mass_rejects_empty_reference_window() {
        let csv = make_csv(200, 33);
        let ds = ds_from_csv(&csv);
        let err = ds.derive_dimensionless_mass(0.0, 0.0).unwrap_err();
        assert!(matches!(err, TGADomainError::InvalidConversionRange));
    }

    #[test]
    fn conversion_rejects_empty_reference_window() {
        let csv = make_csv(200, 34);
        let ds = ds_from_csv(&csv);
        let ds_dim = ds.derive_dimensionless_mass(0.0, 20.0).unwrap();
        let err = ds_dim.conversion(0.0, 0.0, "conv").unwrap_err();
        assert!(matches!(err, TGADomainError::InvalidConversionRange));
    }

    #[test]
    fn derive_temperature_rate_basic_properties() {
        let csv = make_csv(600, 789);
        let ds = ds_from_csv(&csv);
        let ds = ds.derive_temperature_rate("dT_dt").unwrap();
        assert_eq!(
            ds.schema.columns.get("dT_dt").unwrap().unit,
            Unit::CelsiusPerSecond
        );
        let df = ds.frame.collect().unwrap();
        let dTdt = df.column("dT_dt").unwrap().f64().unwrap();
        let dTdt_mean_polars = dTdt.mean().unwrap();
        assert!(dTdt.mean().unwrap().abs() < 1e-2);
        // let dTdt_vec: Vec<f64> = dTdt.into_no_null_iter().collect();
        // let dTdt_mean_custom: f64 = dTdt_vec.iter().sum::<f64>() / dTdt.len() as f64;
        println!("dTdt mean ={}", dTdt_mean_polars);
        //  assert!( (dTdt_mean_custom - dTdt_mean_polars).abs() <1e-4);
        // temperature should not increase because there is isothermic regime
    }

    #[test]
    fn derivative_is_exact_for_quadratic_signal_on_nonuniform_time_grid() {
        let csv = make_csv(3, 791);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => [0.0, 1.0, 3.0],
            "temperature" => [300.0, 301.0, 303.0],
            "mass" => [0.0, 1.0, 9.0]
        )
        .unwrap()
        .lazy();

        let df = ds
            .derive_rate("mass", "mass_rate", ColumnNature::MassRate)
            .unwrap()
            .frame
            .collect()
            .unwrap();
        let rate = df.column("mass_rate").unwrap().f64().unwrap();
        assert_eq!(rate.get(0), None);
        assert!((rate.get(1).unwrap() - 2.0).abs() < 1e-12);
        assert_eq!(rate.get(2), None);
    }

    #[test]
    fn derivative_marks_both_sides_of_large_time_gap_null_by_default() {
        let time = [0.0, 1.0, 2.0, 3.0, 23.0, 24.0, 25.0];
        let csv = make_csv(time.len(), 792);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => time,
            "temperature" => [300.0, 301.0, 302.0, 303.0, 323.0, 324.0, 325.0],
            "mass" => time.map(|t| t * t)
        )
        .unwrap()
        .lazy();

        let df = ds
            .derive_rate("mass", "mass_rate", ColumnNature::MassRate)
            .unwrap()
            .frame
            .collect()
            .unwrap();
        let rate = df.column("mass_rate").unwrap().f64().unwrap();

        assert_eq!(rate.get(0), None);
        assert!((rate.get(2).unwrap() - 4.0).abs() < 1e-12);
        assert_eq!(rate.get(3), None);
        assert_eq!(rate.get(4), None);
        assert!((rate.get(5).unwrap() - 48.0).abs() < 1e-12);
        assert_eq!(rate.get(6), None);
    }

    #[test]
    fn derivative_gap_policy_can_explicitly_allow_long_intervals() {
        let time = [0.0, 1.0, 2.0, 3.0, 23.0, 24.0, 25.0];
        let csv = make_csv(time.len(), 793);
        let mut ds = ds_from_csv(&csv);
        ds.frame = df!(
            "time" => time,
            "temperature" => [300.0, 301.0, 302.0, 303.0, 323.0, 324.0, 325.0],
            "mass" => time.map(|t| t * t)
        )
        .unwrap()
        .lazy();

        let df = ds
            .derive_rate_with_gap_policy(
                "mass",
                "mass_rate",
                ColumnNature::MassRate,
                TimeGapPolicy::Allow,
            )
            .unwrap()
            .frame
            .collect()
            .unwrap();
        let rate = df.column("mass_rate").unwrap().f64().unwrap();
        assert!((rate.get(3).unwrap() - 6.0).abs() < 1e-12);
        assert!((rate.get(4).unwrap() - 46.0).abs() < 1e-12);
    }

    #[test]
    fn derive_conversion_rate_uses_time_unit_in_metadata() {
        let csv = make_csv(600, 790);
        let ds_alpha = ds_from_csv(&csv)
            .seconds_to_hours()
            .unwrap()
            .derive_dimensionless_mass(0.0, 5.0)
            .unwrap()
            .derive_dalpha_dt("dalpha_dt")
            .unwrap();
        assert_eq!(
            ds_alpha.schema.columns.get("dalpha_dt").unwrap().unit,
            Unit::PerHour
        );
        assert_eq!(
            ds_alpha.schema.columns.get("dalpha_dt").unwrap().nature,
            ColumnNature::DimensionlessMassRate
        );

        let ds_eta = ds_from_csv(&csv)
            .seconds_to_hours()
            .unwrap()
            .derive_dimensionless_mass(0.0, 5.0)
            .unwrap()
            .derive_conversion()
            .unwrap()
            .derive_deta_dt("deta_dt")
            .unwrap();
        assert_eq!(
            ds_eta.schema.columns.get("deta_dt").unwrap().unit,
            Unit::PerHour
        );
        assert_eq!(
            ds_eta.schema.columns.get("deta_dt").unwrap().nature,
            ColumnNature::ConversionRate
        );

        let deta_dt_series = ds_eta.frame.clone().collect().unwrap();
        let deta_dt_series = deta_dt_series.column("deta_dt").unwrap().f64().unwrap();
        assert_eq!(deta_dt_series.get(0), None);
        assert_eq!(deta_dt_series.get(deta_dt_series.len() - 1), None);

        let dalpha_dt: Vec<f64> = ds_alpha
            .frame
            .clone()
            .collect()
            .unwrap()
            .column("dalpha_dt")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .flatten()
            .collect();
        let deta_dt: Vec<f64> = ds_eta
            .frame
            .clone()
            .collect()
            .unwrap()
            .column("deta_dt")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .flatten()
            .collect();

        let max_sign_gap = dalpha_dt
            .iter()
            .zip(deta_dt.iter())
            .filter(|(a, b)| a.is_finite() && b.is_finite())
            .map(|(a, b)| (a + b).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_sign_gap < 1e-10,
            "deta_dt should be the negation of dalpha_dt, got max gap {}",
            max_sign_gap
        );
    }

    #[test]
    fn to_csv_with_units_writes_expected_header_and_data() {
        let csv = make_csv(200, 4242);
        let ds = ds_from_csv(&csv);

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let content = std::fs::read_to_string(out.path()).unwrap();
        let mut lines = content.lines();
        // header line 1: meta tag
        assert_eq!(lines.next().unwrap(), "# KiThe TGA Dataset");
        // header line 2: units for each column
        let meta_line = lines.next().unwrap();
        assert!(meta_line.starts_with("# "));
        // should contain tokens like "time [s]", "mass [mg]", "temperature [C]" (order may vary)
        assert!(meta_line.contains("time [s]"));
        assert!(meta_line.contains("mass [mg]"));
        assert!(meta_line.contains("temperature [C]") || meta_line.contains("temperature [K]"));
        assert!(lines.next().unwrap().starts_with("# Bindings: "));
        assert!(lines.next().unwrap().starts_with("# Column metadata: "));
        // Then the CSV header row.
        let header_row = lines.next().unwrap();
        let cols: Vec<&str> = header_row.split(',').collect();
        assert!(cols.contains(&"time"));
        assert!(cols.contains(&"mass"));
        assert!(cols.contains(&"temperature"));
        assert!(!header_row.contains("__kithe_internal_row_id"));
        // and at least one data row
        assert!(lines.next().is_some());
    }

    #[test]
    fn roundtrip_to_from_csv_with_units_preserves_schema_and_values() {
        let csv = make_csv(300, 5151);
        // modify schema to ensure units change appears in meta
        let ds = ds_from_csv(&csv).celsius_to_kelvin().unwrap();

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let ds2 = TGADataset::from_csv_with_units(out.path()).unwrap();
        // println!("ds2 {:?}", ds2);
        // compare schema units for primary columns
        let time_col = ds.schema.time.clone().unwrap();
        let temp_col = ds.schema.temperature.clone().unwrap();
        let mass_col = ds.schema.mass.clone().unwrap();
        assert_eq!(
            ds2.schema.columns.get(&time_col).unwrap().unit,
            ds.schema.columns.get(&time_col).unwrap().unit
        );
        assert_eq!(
            ds2.schema.columns.get(&temp_col).unwrap().unit,
            ds.schema.columns.get(&temp_col).unwrap().unit
        );
        assert_eq!(
            ds2.schema.columns.get(&mass_col).unwrap().unit,
            ds.schema.columns.get(&mass_col).unwrap().unit
        );

        // compare few values across columns
        let df1 = ds.frame().collect().unwrap();
        let df2 = ds2.frame().collect().unwrap();
        assert_eq!(df1.get_column_names(), df2.get_column_names());
        for name in df1.get_column_names() {
            let v1: Vec<f64> = df1
                .column(name)
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .take(5)
                .collect();
            let v2: Vec<f64> = df2
                .column(name)
                .unwrap()
                .f64()
                .unwrap()
                .into_no_null_iter()
                .take(5)
                .collect();
            for (a, b) in v1.iter().zip(v2.iter()) {
                assert!((a - b).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn csv_roundtrip_preserves_explicit_bindings_for_nonstandard_headers() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "elapsed_s,thermocouple_C,voltage_mV\n0,25,100\n1,30,95\n",
        )
        .unwrap();
        let ds = TGADataset::from_csv(
            csv.path().to_str().unwrap(),
            "elapsed_s",
            "thermocouple_C",
            "voltage_mV",
        )
        .unwrap();

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();
        let restored = TGADataset::from_csv_with_units(out.path()).unwrap();

        assert_eq!(restored.schema.time.as_deref(), Some("elapsed_s"));
        assert_eq!(
            restored.schema.temperature.as_deref(),
            Some("thermocouple_C")
        );
        assert_eq!(restored.schema.mass.as_deref(), Some("voltage_mV"));
        assert_eq!(
            restored.schema.columns["voltage_mV"].nature,
            ColumnNature::Mass
        );
    }

    #[test]
    fn csv_roundtrip_preserves_column_nature_and_origin_without_changing_bindings() {
        let csv = make_csv(16, 718);
        let ds = ds_from_csv(&csv)
            .add_column_from_vec(
                "time_candidate",
                Unit::Second,
                ColumnNature::Time,
                (0..16).map(|i| i as f64).collect(),
            )
            .unwrap();
        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let restored = TGADataset::from_csv_with_units(out.path()).unwrap();
        assert_eq!(restored.schema.time.as_deref(), Some("time"));
        assert_eq!(restored.schema.columns["time"].nature, ColumnNature::Time);
        assert_eq!(
            restored.schema.columns["time_candidate"].nature,
            ColumnNature::Time
        );
        assert_eq!(
            restored.schema.columns["time_candidate"].origin,
            ColumnOrigin::NumericDerived
        );
    }

    #[test]
    fn optional_numeric_column_keeps_nulls_row_aligned_and_is_undoable() {
        let csv = make_csv(3, 719);
        let ds = ds_from_csv(&csv);
        let updated = ds
            .add_optional_column_from_vec(
                "fit_signal",
                Unit::Milligram,
                ColumnNature::FittedCurve,
                vec![Some(1.0), None, Some(3.0)],
            )
            .unwrap();
        assert_eq!(
            updated
                .numeric_column_values_with_nulls("fit_signal")
                .unwrap(),
            vec![Some(1.0), None, Some(3.0)]
        );
        assert_eq!(updated.frame.clone().collect().unwrap().height(), 3);
        assert!(
            updated
                .history_of_operations
                .feed_text()
                .contains("add_optional_column_from_vec")
        );

        let mut restored = updated;
        restored.undo_last().unwrap();
        assert!(!restored.schema.columns.contains_key("fit_signal"));
        assert_eq!(restored.frame.collect().unwrap().height(), 3);
    }

    #[test]
    fn optional_numeric_column_rejects_length_mismatch_and_non_finite_values() {
        let csv = make_csv(3, 720);
        let ds = ds_from_csv(&csv);
        assert!(
            ds.clone()
                .add_optional_column_from_vec(
                    "bad_length",
                    Unit::Dimensionless,
                    ColumnNature::FittedCurve,
                    vec![Some(1.0), Some(2.0)],
                )
                .is_err()
        );
        assert!(
            ds.add_optional_column_from_vec(
                "bad_value",
                Unit::Dimensionless,
                ColumnNature::FittedCurve,
                vec![Some(1.0), Some(f64::INFINITY), None],
            )
            .is_err()
        );
    }

    #[test]
    fn csv_with_units_accepts_partial_primary_bindings() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            csv.path(),
            "# KiThe TGA Dataset\n# time [s],signal [mV]\ntime,signal\n0,1\n1,2\n",
        )
        .unwrap();

        let ds = TGADataset::from_csv_with_units(csv.path()).unwrap();
        assert_eq!(ds.schema.time.as_deref(), Some("time"));
        assert_eq!(ds.schema.temperature, None);
        assert_eq!(ds.schema.mass, None);
        assert_eq!(ds.schema.columns["signal"].nature, ColumnNature::Unknown);
        assert_eq!(ds.frame.collect().unwrap().height(), 2);
    }

    #[test]
    fn csv_with_units_rejects_malformed_or_duplicate_metadata_without_panicking() {
        let malformed = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            malformed.path(),
            "# KiThe TGA Dataset\n# time [s\ntime\n0\n",
        )
        .unwrap();
        assert!(TGADataset::from_csv_with_units(malformed.path()).is_err());

        let duplicate = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            duplicate.path(),
            "# KiThe TGA Dataset\n# time [s],time [s]\ntime,time\n0,1\n",
        )
        .unwrap();
        assert!(TGADataset::from_csv_with_units(duplicate.path()).is_err());

        let malformed_bindings = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            malformed_bindings.path(),
            "# KiThe TGA Dataset\n# time [s]\n# Bindings: not-json\ntime\n0\n",
        )
        .unwrap();
        assert!(TGADataset::from_csv_with_units(malformed_bindings.path()).is_err());

        let missing_binding_column = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            missing_binding_column.path(),
            "# KiThe TGA Dataset\n# time [s]\n# Bindings: {\"time\":\"missing\"}\ntime\n0\n",
        )
        .unwrap();
        assert!(TGADataset::from_csv_with_units(missing_binding_column.path()).is_err());

        let conflicting_bindings = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            conflicting_bindings.path(),
            "# KiThe TGA Dataset\n# time [s]\n# Bindings: {\"time\":\"time\",\"mass\":\"time\"}\ntime\n0\n",
        )
        .unwrap();
        assert!(TGADataset::from_csv_with_units(conflicting_bindings.path()).is_err());
    }

    #[test]
    fn from_csv_universal_reads_units_format_via_metadata_header() {
        let csv = make_csv(180, 7171);
        let ds = ds_from_csv(&csv).celsius_to_kelvin().unwrap();

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let ds2 = TGADataset::from_csv_universal(out.path()).unwrap();

        let time_col = ds.schema.time.clone().unwrap();
        let temp_col = ds.schema.temperature.clone().unwrap();
        let mass_col = ds.schema.mass.clone().unwrap();

        assert_eq!(
            ds2.schema.columns.get(&time_col).unwrap().unit,
            ds.schema.columns.get(&time_col).unwrap().unit
        );
        assert_eq!(
            ds2.schema.columns.get(&temp_col).unwrap().unit,
            ds.schema.columns.get(&temp_col).unwrap().unit
        );
        assert_eq!(
            ds2.schema.columns.get(&mass_col).unwrap().unit,
            ds.schema.columns.get(&mass_col).unwrap().unit
        );
    }

    #[test]
    fn from_csv_universal_reads_raw_csv_without_metadata_header() {
        let csv = make_csv(160, 8181);

        let ds_universal = TGADataset::from_csv_universal(csv.path()).unwrap();
        let ds_raw = TGADataset::from_csv_raw(csv.path()).unwrap();

        assert_eq!(ds_universal.schema.time, None);
        assert_eq!(ds_universal.schema.temperature, None);
        assert_eq!(ds_universal.schema.mass, None);

        let df_u = ds_universal.frame.collect().unwrap();
        let df_r = ds_raw.frame.collect().unwrap();
        assert_eq!(df_u.shape(), df_r.shape());
        assert_eq!(df_u.get_column_names(), df_r.get_column_names());
    }

    #[test]
    fn raw_csv_import_does_not_bind_roles_without_unit_information() {
        let csv = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(csv.path(), "mass,T,aux,t\n10,300,7,0\n9,310,8,1\n").unwrap();

        let ds = TGADataset::from_csv_raw(csv.path()).unwrap();
        assert_eq!(ds.schema.time, None);
        assert_eq!(ds.schema.temperature, None);
        assert_eq!(ds.schema.mass, None);
        assert_eq!(ds.schema.columns["aux"].nature, ColumnNature::Unknown);
    }

    #[test]
    fn rename_column_updates_schema_and_references() {
        let csv = make_csv(100, 111);
        let ds = ds_from_csv(&csv).rename_column("time", "t").unwrap();
        assert_eq!(ds.schema.time.unwrap(), "t");
        assert!(ds.schema.columns.contains_key("t"));
        assert!(!ds.schema.columns.contains_key("time"));
        let df = ds.frame.collect().unwrap();
        assert!(df.column("t").is_ok());
    }

    #[test]
    fn lineage_column_references_follow_rename_and_drop() {
        use crate::Kinetics::experimental_kinetics::data_lineage::{
            DataContribution, DataSource, RowIdRange,
        };

        let csv = make_csv(4, 1111);
        let mut dataset = ds_from_csv(&csv);
        let namespace = dataset.data_lineage().row_namespace.clone();
        dataset
            .record_data_contribution(DataContribution {
                source: DataSource::Measured { artifact_id: None },
                columns: vec!["mass".into()],
                row_ranges: vec![RowIdRange::new(namespace, 0, 3).unwrap()],
                input_refs: Vec::new(),
                operation_id: None,
            })
            .unwrap();

        let dataset = dataset.rename_column("mass", "mass_renamed").unwrap();
        assert!(
            dataset
                .data_lineage()
                .contributions
                .iter()
                .any(|contribution| contribution.columns.contains(&"mass_renamed".to_string()))
        );
        let dataset = dataset.drop_column("mass_renamed").unwrap();
        assert!(
            dataset
                .data_lineage()
                .contributions
                .iter()
                .all(|contribution| !contribution.columns.contains(&"mass_renamed".to_string()))
        );
    }

    #[test]
    fn filtering_and_column_edits_preserve_repeated_nature_and_active_binding() {
        let csv = make_csv(12, 112);
        let ds = ds_from_csv(&csv)
            .add_numeric_column(
                "time_copy",
                Unit::Second,
                std::sync::Arc::new((0..12).map(|i| i as f64).collect()),
                ColumnNature::Time,
            )
            .unwrap()
            .filter_by_mask(col("time").gt(lit(3.0)))
            .unwrap()
            .rename_column("time_copy", "elapsed_copy")
            .unwrap();

        assert_eq!(ds.schema.time.as_deref(), Some("time"));
        assert_eq!(ds.schema.columns["time"].nature, ColumnNature::Time);
        assert_eq!(ds.schema.columns["elapsed_copy"].nature, ColumnNature::Time);
        assert_eq!(
            ds.get_column_by_nature(ColumnNature::Time)
                .unwrap()
                .as_deref(),
            Some("time")
        );

        let ds = ds.drop_column("elapsed_copy").unwrap();
        assert_eq!(ds.schema.time.as_deref(), Some("time"));
        let ds = ds.drop_column("time").unwrap();
        assert_eq!(ds.schema.time, None);
    }

    #[test]
    fn cut_mass_and_temperature_intervals() {
        let csv = make_csv(1000, 222);
        let ds = ds_from_csv(&csv);
        let df_orig = ds.frame.clone().collect().unwrap();
        let mass_vals: Vec<f64> = df_orig
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let temp_vals: Vec<f64> = df_orig
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();

        let mass_min = mass_vals.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let mass_max = mass_vals.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b));
        let temp_min = temp_vals.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let temp_max = temp_vals.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b));

        let mass_cut = (mass_min + mass_max) / 2.0;
        let temp_cut = (temp_min + temp_max) / 2.0;

        let ds_mass_cut = ds
            .clone()
            .cut_mass_interval(mass_cut - 0.1, mass_cut + 0.1)
            .unwrap();
        let ds_temp_cut = ds
            .cut_temperature_interval(temp_cut - 1.0, temp_cut + 1.0)
            .unwrap();

        assert!(ds_mass_cut.frame.collect().unwrap().height() < df_orig.height());
        assert!(ds_temp_cut.frame.collect().unwrap().height() < df_orig.height());
    }

    #[test]
    fn trim_edges_removes_specified_rows() {
        let csv = make_csv(100, 333);
        let ds = ds_from_csv(&csv);
        let orig_height = ds.frame.clone().collect().unwrap().height();
        let ds_trimmed = ds.trim_edges(5, 10).unwrap();
        let new_height = ds_trimmed.frame.collect().unwrap().height();
        assert_eq!(new_height, orig_height - 15);
    }

    #[test]
    fn binding_rejects_physically_invalid_units() {
        let csv = make_csv(120, 777);

        let time_err = ds_from_csv(&csv)
            .bind_time("time", Unit::Milligram)
            .unwrap_err();
        assert!(matches!(
            time_err,
            TGADomainError::InvalidUnitForBinding {
                field: "time",
                unit: Unit::Milligram
            }
        ));

        let temp_err = ds_from_csv(&csv)
            .bind_temperature("temperature", Unit::Hour)
            .unwrap_err();
        assert!(matches!(
            temp_err,
            TGADomainError::InvalidUnitForBinding {
                field: "temperature",
                unit: Unit::Hour
            }
        ));

        let mass_err = ds_from_csv(&csv)
            .bind_mass("mass", Unit::Celsius)
            .unwrap_err();
        assert!(matches!(
            mass_err,
            TGADomainError::InvalidUnitForBinding {
                field: "mass",
                unit: Unit::Celsius
            }
        ));

        let generic_err = ds_from_csv(&csv)
            .bind_column(ColumnRole::Time, "time", Unit::Gram)
            .unwrap_err();
        assert!(matches!(
            generic_err,
            TGADomainError::InvalidUnitForBinding {
                field: "time",
                unit: Unit::Gram
            }
        ));
    }

    #[test]
    fn binding_updates_column_nature_and_rejects_missing_frame_column() {
        let csv = make_csv(120, 779);
        let mut ds = ds_from_csv(&csv);
        ds.bind_time_inplace("mass", Unit::Second).unwrap();
        assert_eq!(ds.schema.columns["mass"].nature, ColumnNature::Time);
        assert_eq!(ds.schema.time.as_deref(), Some("mass"));
        assert_eq!(ds.schema.mass, None);

        let mut ds = ds_from_csv(&csv)
            .dimensionless_mass(0.0, 2.0, "alpha")
            .unwrap()
            .bind_time("alpha", Unit::Second)
            .unwrap();
        assert_eq!(ds.schema.time.as_deref(), Some("alpha"));
        assert_eq!(ds.schema.alpha, None);
        assert_eq!(ds.schema.columns["alpha"].nature, ColumnNature::Time);

        let err = ds.bind_column_inplace(ColumnRole::Mass, "not_in_frame", Unit::Milligram);
        assert!(matches!(err, Err(TGADomainError::ColumnNotFound(name)) if name == "not_in_frame"));
    }

    #[test]
    fn binding_rejects_frame_columns_without_metadata_before_recording_history() {
        let csv = make_csv(40, 788);
        let mut ds = ds_from_csv(&csv);
        ds.frame = ds.frame.with_column(lit(1.0).alias("frame_only"));
        let history_len = ds.history_of_operations.vector_of_operations.len();
        let undo_depth = ds.undo_depth();

        let results = [
            ds.bind_time_inplace("frame_only", Unit::Second),
            ds.bind_temperature_inplace("frame_only", Unit::Celsius),
            ds.bind_mass_inplace("frame_only", Unit::Milligram),
            ds.bind_column_inplace(ColumnRole::Mass, "frame_only", Unit::Milligram),
        ];
        for result in results {
            assert!(matches!(
                result,
                Err(TGADomainError::ColumnNotFound(name)) if name == "frame_only"
            ));
        }

        assert_eq!(
            ds.history_of_operations.vector_of_operations.len(),
            history_len
        );
        assert_eq!(ds.undo_depth(), undo_depth);
        assert_eq!(ds.schema.time.as_deref(), Some("time"));
        assert_eq!(ds.schema.temperature.as_deref(), Some("temperature"));
        assert_eq!(ds.schema.mass.as_deref(), Some("mass"));
    }

    #[test]
    fn bind_time_accepts_minute_and_roundtrips_units() {
        let csv = make_csv(180, 778);
        let ds = ds_from_csv(&csv).bind_time("time", Unit::Minute).unwrap();
        assert_eq!(ds.schema.columns.get("time").unwrap().unit, Unit::Minute);

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let content = std::fs::read_to_string(out.path()).unwrap();
        assert!(content.contains("time [min]"));

        let ds2 = TGADataset::from_csv_with_units(out.path()).unwrap();
        assert_eq!(ds2.schema.columns.get("time").unwrap().unit, Unit::Minute);
        assert_eq!(
            ds2.internal_row_ids().unwrap(),
            ds.internal_row_ids().unwrap()
        );
        assert!(matches!(
            ds2.data_lineage().contributions[0].source,
            crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Measured { .. }
        ));
    }

    #[test]
    fn csv_roundtrip_distinguishes_unknown_and_dimensionless() {
        let csv = make_csv(90, 779);
        let ds = ds_from_csv(&csv)
            .add_numeric_column(
                "aux_unknown",
                Unit::Unknown,
                vec![1.0; 90].into(),
                ColumnNature::Unknown,
            )
            .unwrap()
            .add_numeric_column(
                "aux_dimensionless",
                Unit::Dimensionless,
                vec![2.0; 90].into(),
                ColumnNature::Unknown,
            )
            .unwrap();

        let out = tempfile::NamedTempFile::new().unwrap();
        ds.to_csv_with_units(out.path()).unwrap();

        let content = std::fs::read_to_string(out.path()).unwrap();
        assert!(content.contains("aux_unknown [Unknown]"));
        assert!(content.contains("aux_dimensionless [Dimensionless]"));

        let ds2 = TGADataset::from_csv_with_units(out.path()).unwrap();
        assert_eq!(
            ds2.schema.columns.get("aux_unknown").unwrap().unit,
            Unit::Unknown
        );
        assert_eq!(
            ds2.schema.columns.get("aux_dimensionless").unwrap().unit,
            Unit::Dimensionless
        );
    }

    #[test]
    fn duplicate_column_name_is_rejected_for_creation() {
        let csv = make_csv(60, 782);
        let ds = ds_from_csv(&csv);

        let err = ds
            .clone()
            .add_numeric_column(
                "time",
                Unit::Dimensionless,
                vec![0.0; 60].into(),
                ColumnNature::Unknown,
            )
            .unwrap_err();
        assert!(matches!(err, PolarsError::ComputeError(_)));

        let err = ds
            .clone()
            .with_column_expr(
                ColumnMeta::new(
                    "mass",
                    Unit::Milligram,
                    ColumnOrigin::PolarsDerived,
                    ColumnNature::Mass,
                    ColumnProvenance::manual(
                        "mass",
                        "with_column_expr",
                        Some("attempted rename collision".to_string()),
                    ),
                ),
                col("mass") + lit(1.0),
            )
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "mass"
        ));
    }

    #[test]
    fn rename_column_rejects_existing_target_name() {
        let csv = make_csv(60, 783);
        let ds = ds_from_csv(&csv);

        let err = ds.rename_column("mass", "time").unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "time"
        ));
    }

    #[test]
    fn rename_and_drop_keep_all_semantic_schema_bindings_consistent() {
        let csv = make_csv(80, 787);
        let mut ds = ds_from_csv(&csv)
            .dimensionless_mass(0.0, 2.0, "alpha")
            .unwrap()
            .derive_conversion()
            .unwrap()
            .derive_mass_rate("dm_dt")
            .unwrap()
            .derive_deta_dt("deta_dt")
            .unwrap();
        ds.schema.E = Some("alpha".to_string());
        ds.schema.R2 = Some("eta".to_string());

        let ds = ds
            .rename_column("alpha", "relative_mass")
            .unwrap()
            .rename_column("eta", "conversion")
            .unwrap()
            .rename_column("deta_dt", "conversion_rate")
            .unwrap();
        assert_eq!(ds.schema.alpha.as_deref(), Some("relative_mass"));
        assert_eq!(ds.schema.E.as_deref(), Some("relative_mass"));
        assert_eq!(ds.schema.eta.as_deref(), Some("conversion"));
        assert_eq!(ds.schema.R2.as_deref(), Some("conversion"));
        assert_eq!(ds.schema.deta_dt.as_deref(), Some("conversion_rate"));
        assert!(!ds.schema.columns.contains_key("alpha"));
        assert!(!ds.schema.columns.contains_key("eta"));
        assert!(!ds.schema.columns.contains_key("deta_dt"));

        let ds = ds
            .drop_column("relative_mass")
            .unwrap()
            .drop_column("conversion")
            .unwrap()
            .drop_column("conversion_rate")
            .unwrap();
        assert_eq!(ds.schema.alpha, None);
        assert_eq!(ds.schema.eta, None);
        assert_eq!(ds.schema.deta_dt, None);
        assert_eq!(ds.schema.E, None);
        assert_eq!(ds.schema.R2, None);
    }

    #[test]
    fn output_column_operations_reject_existing_names() {
        let csv = make_csv(60, 784);
        let ds = ds_from_csv(&csv);

        let err = ds.clone().conversion(0.0, 2.0, "temperature").unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));

        let err = ds
            .clone()
            .calibrate_mass(1.0, 0.0, "temperature")
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));

        let err = ds
            .clone()
            .derive_mass_rate_from_column("mass", "temperature")
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));

        let err = ds
            .clone()
            .derive_temperature_rate_from_column("temperature", "mass")
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "mass"
        ));

        let err = ds
            .clone()
            .dimensionless_mass(0.0, 2.0, "temperature")
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));
    }

    #[test]
    fn dimensionless_rate_wrappers_reject_existing_names() {
        let csv = make_csv(60, 785);
        let ds = ds_from_csv(&csv)
            .dimensionless_mass(0.0, 2.0, "alpha")
            .unwrap()
            .derive_conversion()
            .unwrap();

        let err = ds.clone().derive_deta_dt("temperature").unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));

        let err = ds.clone().derive_dalpha_dt("temperature").unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));

        let err = ds
            .clone()
            .derive_dimensionless_rate("eta", "temperature")
            .unwrap_err();
        assert!(matches!(
            err,
            TGADomainError::ColumnAlreadyExists(name) if name == "temperature"
        ));
    }

    #[test]
    fn undo_rate_creation_restores_rate_bindings() {
        let csv = make_csv(60, 786);
        let mut ds = ds_from_csv(&csv).derive_mass_rate("dm_dt").unwrap();

        assert_eq!(ds.schema.dm_dt.as_deref(), Some("dm_dt"));
        ds.undo_last().unwrap();
        assert_eq!(ds.schema.dm_dt, None);
        assert!(!ds.schema.columns.contains_key("dm_dt"));

        let mut ds = ds
            .dimensionless_mass(0.0, 2.0, "alpha")
            .unwrap()
            .derive_conversion()
            .unwrap()
            .derive_deta_dt("deta_dt")
            .unwrap();
        assert_eq!(ds.schema.deta_dt.as_deref(), Some("deta_dt"));

        ds.undo_last().unwrap();
        assert_eq!(ds.schema.deta_dt, None);
        assert!(!ds.schema.columns.contains_key("deta_dt"));
    }

    #[test]
    fn imported_dataset_writes_history_feed() {
        let csv = make_csv(40, 780);
        let ds = ds_from_csv(&csv);
        let feed = ds.history_of_operations.feed_text();

        assert!(feed.contains("from_csv"));
        assert!(feed.contains("Imported CSV"));
        assert!(!feed.trim().is_empty());
    }

    #[test]
    fn dataset_clones_share_undo_snapshots_without_sharing_stack_mutations() {
        let csv = make_csv(8, 812);
        let original = ds_from_csv(&csv).bind_time("time", Unit::Second).unwrap();
        let mut candidate = original.clone();

        assert!(
            original
                .undo_stack
                .shares_storage_with(&candidate.undo_stack)
        );
        let original_depth = original.undo_depth();

        candidate.drop_nulls().unwrap();
        assert_eq!(candidate.undo_depth(), original_depth + 1);
        assert_eq!(original.undo_depth(), original_depth);
        assert!(
            !original
                .undo_stack
                .shares_storage_with(&candidate.undo_stack)
        );

        candidate.undo_last().unwrap();
        assert_eq!(candidate.undo_depth(), original_depth);
        assert_eq!(original.undo_depth(), original_depth);
    }

    #[test]
    fn undo_stack_keeps_the_existing_maximum_depth() {
        let csv = make_csv(8, 813);
        let mut dataset = ds_from_csv(&csv);
        for _ in 0..25 {
            dataset = dataset.scale_column("mass", 1.0);
        }
        assert_eq!(dataset.undo_depth(), 20);
    }

    #[test]
    fn undo_last_restores_dropped_column_and_logs_reverse() {
        let csv = make_csv(60, 781);
        let ds = ds_from_csv(&csv);
        let mut ds = ds.drop_column("temperature").unwrap();

        assert!(!ds.schema.columns.contains_key("temperature"));
        assert!(ds.can_undo());

        ds.undo_last().unwrap();

        assert!(ds.schema.columns.contains_key("temperature"));
        let feed = ds.history_of_operations.feed_text();
        assert!(feed.contains("drop_column"));
        assert!(feed.contains("undo_last"));
    }

    #[test]
    fn sequential_undo_reports_each_original_operation_in_order() {
        let csv = make_csv(60, 782);
        let mut ds = ds_from_csv(&csv)
            .add_column_from_vec(
                "temporary_fit",
                Unit::Milligram,
                ColumnNature::FittedCurve,
                vec![1.0; 60],
            )
            .unwrap()
            .drop_column("temporary_fit")
            .unwrap();

        ds.undo_last().unwrap();
        assert!(ds.schema.columns.contains_key("temporary_fit"));
        assert!(
            ds.history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .description
                .contains("drop_column")
        );

        ds.undo_last().unwrap();
        assert!(!ds.schema.columns.contains_key("temporary_fit"));
        assert!(
            ds.history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .description
                .contains("add_column_from_vec")
        );
    }

    #[test]
    fn calibrate_mass_creates_new_column_and_updates_schema() {
        let csv = make_csv(200, 444);
        let ds = ds_from_csv(&csv);
        let ds_cal = ds.calibrate_mass(2.5, 1.0, "calibrated_mass").unwrap();
        assert_eq!(ds_cal.schema.mass.unwrap(), "calibrated_mass");
        assert!(ds_cal.schema.columns.contains_key("calibrated_mass"));
        assert_eq!(
            ds_cal.schema.columns.get("calibrated_mass").unwrap().unit,
            Unit::Milligram
        );
    }

    #[test]
    fn get_column_by_nature_uses_the_active_schema_binding() {
        let csv = make_csv(8, 445);
        let ds = ds_from_csv(&csv)
            .add_numeric_column(
                "mass_smooth",
                Unit::Milligram,
                std::sync::Arc::new(vec![8.0; 8]),
                ColumnNature::Mass,
            )
            .unwrap();

        assert_eq!(
            ds.get_column_by_nature(ColumnNature::Mass)
                .unwrap()
                .as_deref(),
            Some("mass")
        );

        let ds = ds.bind_mass("mass_smooth", Unit::Milligram).unwrap();
        assert_eq!(
            ds.get_column_by_nature(ColumnNature::Mass)
                .unwrap()
                .as_deref(),
            Some("mass_smooth")
        );

        let ds = ds
            .derive_rate("mass_smooth", "mass_smooth_rate", ColumnNature::MassRate)
            .unwrap();
        assert_eq!(
            ds.get_column_by_nature(ColumnNature::MassRate)
                .unwrap()
                .as_deref(),
            Some("mass_smooth_rate")
        );
    }

    #[test]
    fn get_column_by_unbound_nature_reports_ambiguity() {
        let csv = make_csv(8, 446);
        let ds = ds_from_csv(&csv)
            .add_numeric_column(
                "fit_a",
                Unit::Milligram,
                std::sync::Arc::new(vec![1.0; 8]),
                ColumnNature::FittedCurve,
            )
            .unwrap()
            .add_numeric_column(
                "fit_b",
                Unit::Milligram,
                std::sync::Arc::new(vec![2.0; 8]),
                ColumnNature::FittedCurve,
            )
            .unwrap();

        assert!(matches!(
            ds.get_column_by_nature(ColumnNature::FittedCurve),
            Err(TGADomainError::AmbiguousColumnNature { nature: ColumnNature::FittedCurve, columns })
                if columns.len() == 2 && columns.contains(&"fit_a".to_string()) && columns.contains(&"fit_b".to_string())
        ));
    }

    #[test]
    fn unary_column_op_applies_function() {
        let csv = make_csv(50, 555);
        let ds = ds_from_csv(&csv);
        let op = UnaryOp {
            func: Box::new(|x| x * 2.0),
            output_unit: Unit::Milligram,
            domain_check: None,
        };
        let ds_op = ds.unary_column_op("mass", "double_mass", op).unwrap();
        assert!(ds_op.schema.columns.contains_key("double_mass"));

        let df = ds_op.frame.collect().unwrap();
        let orig: Vec<f64> = df
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let doubled: Vec<f64> = df
            .column("double_mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (a, b) in orig.iter().zip(doubled.iter()) {
            assert!((b - 2.0 * a).abs() < 1e-12);
        }
    }

    #[test]
    fn dimensionless_mass_and_conversion_functions() {
        let csv = make_csv(500, 666);
        let ds = ds_from_csv(&csv);
        let ds_dim = ds.dimensionless_mass(0.0, 2.0, "dim_mass").unwrap();
        assert!(ds_dim.schema.columns.contains_key("dim_mass"));
        assert_eq!(
            ds_dim.schema.columns.get("dim_mass").unwrap().unit,
            Unit::Dimensionless
        );

        let ds_conv = ds_dim.conversion(0.0, 2.0, "conv").unwrap();
        assert!(ds_conv.schema.columns.contains_key("conv"));

        let df = ds_conv.frame.collect().unwrap();
        let dim: Vec<f64> = df
            .column("dim_mass")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let conv: Vec<f64> = df
            .column("conv")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        for (d, c) in dim.iter().zip(conv.iter()) {
            assert!((c - (1.0 - d)).abs() < 1e-12);
        }
    }

    #[test]
    fn explicit_source_column_is_used_for_dimensionless_mass_and_conversion() {
        let csv = make_csv(500, 667);
        let ds = ds_from_csv(&csv);

        let mut shifted_meta = ds.schema.columns.get("mass").unwrap().clone();
        shifted_meta.name = "mass_shifted".to_string();
        shifted_meta.origin = ColumnOrigin::PolarsDerived;
        shifted_meta.nature = ColumnNature::Mass;

        let ds = ds
            .with_column_expr(shifted_meta, col("mass") + lit(1.0))
            .unwrap();

        let alpha_raw = ds
            .clone()
            .dimensionless_mass(0.0, 5.0, "alpha_raw")
            .unwrap();
        let alpha_shifted = ds
            .clone()
            .dimensionless_mass_from_column("mass_shifted", 0.0, 5.0, "alpha_shifted")
            .unwrap();
        let eta_raw = ds.clone().conversion(0.0, 5.0, "eta_raw").unwrap();
        let eta_shifted = ds
            .clone()
            .conversion_from_column("mass_shifted", 0.0, 5.0, "eta_shifted")
            .unwrap();

        let raw_df = alpha_raw.frame.collect().unwrap();
        let shifted_df = alpha_shifted.frame.collect().unwrap();
        let raw_alpha = raw_df.column("alpha_raw").unwrap().f64().unwrap();
        let shifted_alpha = shifted_df.column("alpha_shifted").unwrap().f64().unwrap();
        let sample = 30;
        assert!(
            (raw_alpha.get(sample).unwrap() - shifted_alpha.get(sample).unwrap()).abs() > 1e-6,
            "explicit mass source should change alpha values"
        );

        let raw_eta_df = eta_raw.frame.collect().unwrap();
        let shifted_eta_df = eta_shifted.frame.collect().unwrap();
        let raw_eta = raw_eta_df.column("eta_raw").unwrap().f64().unwrap();
        let shifted_eta = shifted_eta_df.column("eta_shifted").unwrap().f64().unwrap();
        assert!(
            (raw_eta.get(sample).unwrap() - shifted_eta.get(sample).unwrap()).abs() > 1e-6,
            "explicit mass source should change conversion values"
        );
    }

    #[test]
    fn explicit_source_column_is_used_for_mass_and_temperature_rates() {
        let csv = make_csv(500, 668);
        let ds = ds_from_csv(&csv);

        let mut mass_meta = ds.schema.columns.get("mass").unwrap().clone();
        mass_meta.name = "mass_scaled".to_string();
        mass_meta.origin = ColumnOrigin::PolarsDerived;
        mass_meta.nature = ColumnNature::Mass;

        let mut temp_meta = ds.schema.columns.get("temperature").unwrap().clone();
        temp_meta.name = "temperature_scaled".to_string();
        temp_meta.origin = ColumnOrigin::PolarsDerived;
        temp_meta.nature = ColumnNature::Temperature;

        let ds = ds
            .with_column_expr(mass_meta, col("mass") * lit(2.0))
            .unwrap()
            .with_column_expr(temp_meta, col("temperature") * lit(2.0))
            .unwrap();

        let mass_rate_raw = ds.clone().derive_mass_rate("dm_dt_raw").unwrap();
        let mass_rate_scaled = ds
            .clone()
            .derive_mass_rate_from_column("mass_scaled", "dm_dt_scaled")
            .unwrap();
        let temp_rate_raw = ds.clone().derive_temperature_rate("dT_dt_raw").unwrap();
        let temp_rate_scaled = ds
            .clone()
            .derive_temperature_rate_from_column("temperature_scaled", "dT_dt_scaled")
            .unwrap();

        let raw_mass_df = mass_rate_raw.frame.collect().unwrap();
        let scaled_mass_df = mass_rate_scaled.frame.collect().unwrap();
        let raw_mass = raw_mass_df.column("dm_dt_raw").unwrap().f64().unwrap();
        let scaled_mass = scaled_mass_df
            .column("dm_dt_scaled")
            .unwrap()
            .f64()
            .unwrap();

        let sample = 30;
        assert!(
            (scaled_mass.get(sample).unwrap() - raw_mass.get(sample).unwrap() * 2.0).abs() < 1e-6,
            "mass rate should follow the explicit source column"
        );

        let raw_temp_df = temp_rate_raw.frame.collect().unwrap();
        let scaled_temp_df = temp_rate_scaled.frame.collect().unwrap();
        let raw_temp = raw_temp_df.column("dT_dt_raw").unwrap().f64().unwrap();
        let scaled_temp = scaled_temp_df
            .column("dT_dt_scaled")
            .unwrap()
            .f64()
            .unwrap();
        assert!(
            (scaled_temp.get(sample).unwrap() - raw_temp.get(sample).unwrap() * 2.0).abs() < 1e-6,
            "temperature rate should follow the explicit source column"
        );
    }

    #[test]
    fn move_time_to_zero_shifts_time_start() {
        let csv = make_csv(123, 2024);
        let ds = ds_from_csv(&csv);
        let df_before = ds.frame.clone().collect().unwrap();
        let t_before: Vec<f64> = df_before
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        let t0 = t_before[0];
        let ds_zeroed = ds.move_time_to_zero().unwrap();
        let df_after = ds_zeroed.frame.collect().unwrap();
        let t_after: Vec<f64> = df_after
            .column("time")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();
        assert_eq!(t_after.len(), t_before.len());
        // first value becomes zero
        assert!(t_after[0].abs() < 1e-12);
        // all values are shifted by -t0
        for (a, b) in t_before.iter().zip(t_after.iter()) {
            assert!((*b - (a - t0)).abs() < 1e-12);
        }
    }

    #[test]
    fn check_nulls_prints_null_counts() {
        let csv = make_csv(100, 999);
        let ds = ds_from_csv(&csv);

        // Add a column with some nulls by creating a derived column
        let ds_with_nulls = ds
            .with_column_expr(
                ColumnMeta::new(
                    "test_nulls",
                    Unit::Dimensionless,
                    ColumnOrigin::PolarsDerived,
                    ColumnNature::Unknown,
                    ColumnProvenance::manual(
                        "test_nulls",
                        "with_column_expr",
                        Some("null injection test".to_string()),
                    ),
                ),
                when(col("time").lt(lit(5.0)))
                    .then(lit(1.0))
                    .otherwise(lit(NULL)),
            )
            .unwrap();

        // This should print null counts for all columns
        let _ds_checked = ds_with_nulls.check_nulls();

        // Test passes if no panic occurs
        assert!(true);
    }

    #[test]
    fn drop_column_removes_column_and_clears_binding() {
        let csv = make_csv(50, 2025);
        // Drop a non-role column: create a derived column then drop it
        let ds = ds_from_csv(&csv);
        let ds2 = ds
            .with_column_expr(
                ColumnMeta::new(
                    "aux",
                    Unit::Dimensionless,
                    ColumnOrigin::PolarsDerived,
                    ColumnNature::Unknown,
                    ColumnProvenance::manual(
                        "aux",
                        "with_column_expr",
                        Some("auxiliary derived column".to_string()),
                    ),
                ),
                col("time") * lit(0.0),
            )
            .unwrap();
        let df2 = ds2.frame.clone().collect().unwrap();
        assert!(df2.column("aux").is_ok());
        let ds3 = ds2.drop_column("aux").unwrap();
        let df3 = ds3.frame.clone().collect().unwrap();
        assert!(df3.column("aux").is_err());
        assert!(!ds3.schema.columns.contains_key("aux"));

        // Drop a role column: time
        let ds4 = ds3.drop_column("time").unwrap();
        let df4 = ds4.frame.clone().collect().unwrap();
        assert!(df4.column("time").is_err());
        assert!(ds4.schema.time.is_none());

        // Ensure other role bindings remain
        assert!(ds4.schema.temperature.is_some());
        assert!(ds4.schema.mass.is_some());
    }

    #[test]
    fn drop_columns_is_one_undoable_transaction() {
        let csv = make_csv(12, 2026);
        let mut dataset = ds_from_csv(&csv);
        let undo_depth = dataset.undo_depth();
        let selected = vec!["mass".to_string(), "temperature".to_string()];

        dataset.drop_columns_inplace(&selected).unwrap();

        assert_eq!(dataset.undo_depth(), undo_depth + 1);
        assert!(!dataset.schema.columns.contains_key("mass"));
        assert!(!dataset.schema.columns.contains_key("temperature"));
        assert!(dataset.schema.mass.is_none());
        assert!(dataset.schema.temperature.is_none());

        dataset.undo_last().unwrap();
        assert!(dataset.schema.columns.contains_key("mass"));
        assert!(dataset.schema.columns.contains_key("temperature"));
    }

    #[test]
    fn drop_columns_validates_the_whole_batch_before_mutating() {
        let csv = make_csv(12, 2027);
        let mut dataset = ds_from_csv(&csv);
        let before_columns = dataset.schema.columns.keys().cloned().collect::<Vec<_>>();
        let undo_depth = dataset.undo_depth();
        let selected = vec!["mass".to_string(), "not_a_column".to_string()];

        assert!(dataset.drop_columns_inplace(&selected).is_err());

        assert_eq!(
            dataset.schema.columns.keys().cloned().collect::<Vec<_>>(),
            before_columns
        );
        assert_eq!(dataset.undo_depth(), undo_depth);
        assert!(dataset.schema.mass.is_some());
    }

    #[test]
    fn formula_column_evaluates_x_and_preserves_existing_bindings() {
        let csv = make_csv(12, 2028);
        let dataset = ds_from_csv(&csv);
        let mut result = dataset
            .add_formula_column(
                "twice_time",
                "time",
                "2*x + 1",
                Unit::Second,
                ColumnNature::Unknown,
            )
            .unwrap();

        let values = result.materialize("time", &["twice_time"]).unwrap().columns["twice_time"]
            .as_ref()
            .clone();
        assert_eq!(values[0], 1.0);
        assert_eq!(values[1], 1.2);
        assert_eq!(result.schema.time.as_deref(), Some("time"));
        assert_eq!(result.schema.mass.as_deref(), Some("mass"));
        assert_eq!(result.schema.columns["twice_time"].unit, Unit::Second);
        assert_eq!(
            result.schema.columns["twice_time"].nature,
            ColumnNature::Unknown
        );
        assert!(
            result
                .column_provenance_text("twice_time")
                .is_some_and(|text| text.contains("formula(x=time, y=2*x + 1)"))
        );
        assert_eq!(
            result
                .history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .operation_name,
            "formula_column"
        );
        result.undo_last().unwrap();
        assert!(!result.schema.columns.contains_key("twice_time"));
        assert_eq!(result.schema.mass.as_deref(), Some("mass"));
    }

    #[test]
    fn invalid_formula_returns_typed_error_without_mutating_dataset() {
        let csv = make_csv(12, 2029);
        let dataset = ds_from_csv(&csv);
        let undo_depth = dataset.undo_depth();
        let error = match dataset.clone().add_formula_column(
            "bad_formula",
            "time",
            "x + (",
            Unit::Unknown,
            ColumnNature::Unknown,
        ) {
            Ok(_) => panic!("invalid formula unexpectedly succeeded"),
            Err(error) => error,
        };

        assert!(matches!(error, TGADomainError::InvalidFormula { .. }));
        assert_eq!(dataset.undo_depth(), undo_depth);
        assert!(!dataset.schema.columns.contains_key("bad_formula"));
    }

    #[test]
    fn formula_column_rejects_incompatible_role_unit() {
        let csv = make_csv(12, 2031);
        let dataset = ds_from_csv(&csv);
        let error = match dataset.clone().add_formula_column(
            "mislabelled_mass",
            "time",
            "x",
            Unit::Second,
            ColumnNature::Mass,
        ) {
            Ok(_) => panic!("incompatible mass unit unexpectedly succeeded"),
            Err(error) => error,
        };

        assert!(matches!(error, TGADomainError::IncompatibleUnits { .. }));
        assert!(!dataset.schema.columns.contains_key("mislabelled_mass"));
    }

    #[test]
    fn non_finite_formula_result_returns_typed_error_without_mutating_dataset() {
        let csv = make_csv(12, 2030);
        let dataset = ds_from_csv(&csv);
        let error = match dataset.clone().add_formula_column(
            "reciprocal_time",
            "time",
            "1/x",
            Unit::PerSecond,
            ColumnNature::Unknown,
        ) {
            Ok(_) => panic!("non-finite formula unexpectedly succeeded"),
            Err(error) => error,
        };

        assert!(matches!(
            error,
            TGADomainError::FormulaEvaluationFailed {
                row_index: 0,
                x_value: 0.0,
                ..
            }
        ));
        assert!(!dataset.schema.columns.contains_key("reciprocal_time"));
    }

    #[test]
    fn multi_column_formula_evaluates_and_records_every_source() {
        let dataset = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time: vec![0.0, 1.0, 2.0],
            temperature: vec![300.0, 301.0, 302.0],
            mass: vec![10.0, 9.0, 8.0],
        })
        .unwrap();
        let mut result = dataset
            .add_formula_column_from_columns(
                "combined",
                &[("t".into(), "time".into()), ("m".into(), "mass".into())],
                "t + 2*m",
                Unit::Dimensionless,
                ColumnNature::Unknown,
            )
            .unwrap();

        assert_eq!(
            result
                .column_as_array1("combined")
                .unwrap()
                .as_slice()
                .unwrap(),
            &[20.0, 19.0, 18.0]
        );
        let provenance = result.column_provenance_text("combined").unwrap();
        assert!(provenance.contains("formula(inputs=[t=time, m=mass], y=t + 2*m)"));
        assert!(provenance.contains("time"));
        assert!(provenance.contains("mass"));
        assert_eq!(result.schema.mass.as_deref(), Some("mass"));
        assert_eq!(
            result
                .history_of_operations
                .vector_of_operations
                .last()
                .unwrap()
                .description,
            "Created 'combined' from [t=time, m=mass] using t + 2*m"
        );

        result.undo_last().unwrap();
        assert!(!result.schema.columns.contains_key("combined"));
    }

    #[test]
    fn multi_column_formula_rejects_undeclared_and_duplicate_variables_atomically() {
        let dataset = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time: vec![0.0, 1.0],
            temperature: vec![300.0, 301.0],
            mass: vec![10.0, 9.0],
        })
        .unwrap();
        let undo_depth = dataset.undo_depth();

        let mismatch = dataset
            .clone()
            .add_formula_column_from_columns(
                "bad_formula",
                &[("t".into(), "time".into())],
                "t + m",
                Unit::Unknown,
                ColumnNature::Unknown,
            )
            .unwrap_err();
        assert!(matches!(mismatch, TGADomainError::InvalidFormula { .. }));

        let duplicate = dataset
            .clone()
            .add_formula_column_from_columns(
                "bad_formula",
                &[("t".into(), "time".into()), ("t".into(), "mass".into())],
                "t + 1",
                Unit::Unknown,
                ColumnNature::Unknown,
            )
            .unwrap_err();
        assert!(matches!(duplicate, TGADomainError::InvalidFormula { .. }));
        assert_eq!(dataset.undo_depth(), undo_depth);
        assert!(!dataset.schema.columns.contains_key("bad_formula"));
    }

    #[test]
    fn multi_column_formula_rejects_null_inputs_and_non_finite_results_without_mutation() {
        let mut dataset = TGADataset::create_from_synthetic_data(&VirtualTGA {
            time: vec![0.0, 1.0, 2.0],
            temperature: vec![300.0, 301.0, 302.0],
            mass: vec![10.0, 9.0, 8.0],
        })
        .unwrap();
        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [Some(10.0), None, Some(8.0)]
        )
        .unwrap()
        .lazy();
        let inputs = [("t".into(), "time".into()), ("m".into(), "mass".into())];
        let null_error = dataset
            .clone()
            .add_formula_column_from_columns(
                "combined",
                &inputs,
                "t + m",
                Unit::Unknown,
                ColumnNature::Unknown,
            )
            .unwrap_err();
        assert!(matches!(
            null_error,
            TGADomainError::InvalidColumnValues { .. }
        ));

        dataset.frame = df!(
            "time" => [0.0, 1.0, 2.0],
            "temperature" => [300.0, 301.0, 302.0],
            "mass" => [10.0, 9.0, 8.0]
        )
        .unwrap()
        .lazy();
        let non_finite_error = dataset
            .clone()
            .add_formula_column_from_columns(
                "combined",
                &[("t".into(), "time".into())],
                "1/t",
                Unit::Unknown,
                ColumnNature::Unknown,
            )
            .unwrap_err();
        assert!(matches!(
            non_finite_error,
            TGADomainError::FormulaEvaluationFailedForVariables { .. }
        ));
        assert!(!dataset.schema.columns.contains_key("combined"));
    }
}
