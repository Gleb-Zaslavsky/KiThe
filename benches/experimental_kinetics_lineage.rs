//! Large-file timing baseline for row operations with and without row lineage.

use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Duration;

use KiThe::Kinetics::experimental_kinetics::data_lineage::{
    DataContribution, DataSource, RowIdRange,
};
use KiThe::Kinetics::experimental_kinetics::experiment_series_main::{TGAExperiment, TGASeries};
use KiThe::Kinetics::experimental_kinetics::one_experiment_dataset::{TGADataset, Unit};
use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use std::hint::black_box;
use tempfile::TempDir;

const DEFAULT_ROWS: usize = 2_000_000;

fn write_fixture(dir: &TempDir, rows: usize) -> std::path::PathBuf {
    let path = dir.path().join("large_tga.csv");
    let mut writer = BufWriter::with_capacity(1024 * 1024, std::fs::File::create(&path).unwrap());
    writeln!(writer, "time,temperature,mass,signal").unwrap();
    for row in 0..rows {
        let time = row as f64;
        let temperature = 300.0 + row as f64 * 0.0001;
        let mass = if row == 0 || row + 1 == rows {
            String::new()
        } else {
            format!("{:.8}", 100.0 - row as f64 * 0.00001)
        };
        let signal = (row as f64 * 0.001).sin();
        writeln!(writer, "{time:.3},{temperature:.6},{mass},{signal:.8}").unwrap();
    }
    writer.flush().unwrap();
    path
}

fn dataset(path: &Path, rows: usize, with_lineage: bool) -> TGADataset {
    let mut dataset = TGADataset::from_csv_raw(path).unwrap();
    dataset.bind_time_inplace("time", Unit::Second).unwrap();
    if with_lineage {
        let namespace = dataset.data_lineage().row_namespace.clone();
        dataset
            .record_data_contribution(DataContribution {
                source: DataSource::Measured {
                    artifact_id: Some("criterion-large-fixture".into()),
                },
                columns: dataset.list_of_columns(),
                row_ranges: vec![RowIdRange::new(namespace, 0, (rows - 1) as u64).unwrap()],
                input_refs: Vec::new(),
                operation_id: None,
            })
            .unwrap();
    }
    dataset
}

fn benchmark_lineage_operations(c: &mut Criterion) {
    let rows = std::env::var("KITHE_LINEAGE_BENCH_ROWS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(DEFAULT_ROWS);
    assert!(rows > 1);
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir, rows);
    eprintln!(
        "Lineage benchmark fixture: {rows} rows, {} MiB CSV",
        std::fs::metadata(&input).unwrap().len() / (1024 * 1024)
    );
    let mut group = c.benchmark_group("experimental_kinetics_large_csv");
    group
        .sample_size(10)
        .measurement_time(Duration::from_secs(3));
    group.throughput(Throughput::Elements(rows as u64));

    for with_lineage in [false, true] {
        let label = if with_lineage {
            "with_lineage"
        } else {
            "no_lineage"
        };

        let source = dataset(&input, rows, with_lineage);
        group.bench_with_input(BenchmarkId::new("sort_by_time", label), &source, |b, ds| {
            b.iter(|| {
                let sorted = black_box(ds.clone()).sort_by_bound_time().unwrap();
                black_box(sorted.frame().collect().unwrap());
            });
        });

        let source = dataset(&input, rows, with_lineage);
        group.bench_with_input(BenchmarkId::new("filter_rows", label), &source, |b, ds| {
            b.iter(|| {
                let filtered = black_box(ds.clone())
                    .cut_before_time((rows / 2) as f64)
                    .unwrap();
                black_box(filtered.frame().collect().unwrap());
            });
        });

        let source = dataset(&input, rows, with_lineage);
        group.bench_with_input(
            BenchmarkId::new("trim_null_edges", label),
            &source,
            |b, ds| {
                b.iter(|| {
                    let trimmed = black_box(ds.clone())
                        .trim_null_edges_for_columns(&["mass"])
                        .unwrap();
                    black_box(trimmed.frame().collect().unwrap());
                });
            },
        );

        let source = dataset(&input, rows, with_lineage);
        let mut series = TGASeries::new();
        series
            .push(TGAExperiment::new(source).with_id("large_fixture"))
            .unwrap();
        let output = dir.path().join(format!("saved_{label}.csv"));
        group.bench_function(BenchmarkId::new("save_typed_series", label), |b| {
            b.iter(|| {
                series.to_csv_series(&output).unwrap();
                black_box(std::fs::metadata(&output).unwrap().len());
            });
        });
    }

    group.finish();
}

criterion_group!(benches, benchmark_lineage_operations);
criterion_main!(benches);
