use crate::Kinetics::experimental_kinetics::experiment_series_main::{
    ExperimentMeta, ExperimentThermalMode, TGAExperiment, TGASeries,
};
use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{
    AffectedColumns, ColumnMeta, ColumnNature, History, TGADataset, TGADomainError, TGASchema, Unit,
};
use polars::prelude::*;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::{Distribution, Normal, Uniform};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use tempfile::NamedTempFile;

impl TGADataset {
    pub fn create_from_synthetic_data(synthetic: &VirtualTGA) -> Result<Self, TGADomainError> {
        let n = synthetic.time.len();
        if synthetic.temperature.len() != n || synthetic.mass.len() != n {
            return Err(TGADomainError::InvalidOperation(
                "Synthetic vectors must have equal lengths".to_string(),
            ));
        }
        let height = synthetic.time.len();
        let time = Column::new("time".into(), synthetic.time.as_slice());
        let mass = Column::new("mass".into(), synthetic.mass.as_slice());
        let temperature = Column::new("temperature".into(), synthetic.temperature.as_slice());
        let frame =
            DataFrame::new(height, vec![time.into(), mass.into(), temperature.into()])?.lazy();

        let mut columns = HashMap::new();
        columns.insert(
            "time".to_string(),
            ColumnMeta::raw("time".to_string(), Unit::Second, ColumnNature::Time),
        );
        columns.insert(
            "mass".to_string(),
            ColumnMeta::raw("mass".to_string(), Unit::Milligram, ColumnNature::Mass),
        );
        columns.insert(
            "temperature".to_string(),
            ColumnMeta::raw(
                "temperature".to_string(),
                Unit::Kelvin,
                ColumnNature::Temperature,
            ),
        );

        let mut dataset = Self {
            frame,
            schema: TGASchema {
                columns,
                time: Some("time".to_string()),
                temperature: Some("temperature".to_string()),
                mass: Some("mass".to_string()),
                ..TGASchema::default()
            },
            data_lineage: Default::default(),
            oneframeplot: None,
            history_of_operations: History::new(),
            undo_stack: Default::default(),
            undo_snapshot_latch: false,
        };
        dataset.initialize_row_identity()?;
        dataset.initialize_source_lineage(
            crate::Kinetics::experimental_kinetics::data_lineage::DataSource::Synthetic {
                description: "VirtualTGA generated dataset".into(),
            },
            vec!["time".into(), "temperature".into(), "mass".into()],
        );
        dataset.initialize_column_provenance();

        dataset.log_operation(
            "create_from_synthetic_data",
            AffectedColumns::All,
            None,
            "Created dataset from synthetic TGA generator".to_string(),
            false,
        );

        Ok(dataset)
    }
}
//==========================================================================================================
//  COMPLICATED MODEL WITH VARIOUS KINETICS AND NOSES
//==========================================================================================================
#[derive(Clone, Debug)]
pub struct SimulatedTGA {
    pub virtual_tga: VirtualTGA,
    pub meta: ExperimentMeta,
}

#[derive(Clone, Debug)]
pub struct VirtualTGA {
    pub time: Vec<f64>,
    pub temperature: Vec<f64>,
    pub mass: Vec<f64>,
}

// NOISE CONFIGURATION
/// Типы шума для генерации синтетических данных
#[derive(Clone, Debug)]
pub enum NoiseKind {
    Gaussian {
        sigma: f64,
    },
    Uniform {
        amplitude: f64,
    },
    Drift {
        slope: f64,
    },
    /// Sparse impulsive spikes with a fixed probability and amplitude.
    Impulse {
        probability: f64,
        amplitude: f64,
    },
    /// Low-frequency colored noise that behaves like a flicker-like drift.
    Flicker {
        amplitude: f64,
    },
}

#[derive(Clone, Debug)]
pub struct NoiseConfig {
    pub kind: NoiseKind,
}

//==========================================================================================================
// kinetics config
#[derive(Clone, Debug)]
pub enum KineticModel {
    /// Single-step Arrhenius
    ArrheniusSingle { m0: f64, k0: f64, e: f64, r: f64 },

    /// Two parallel Arrhenius reactions
    ArrheniusTwoComponent {
        m01: f64,
        k01: f64,
        e1: f64,

        m02: f64,
        k02: f64,
        e2: f64,

        r: f64,
    },
}
//=============================================================================================

#[derive(Clone, Debug)]
pub enum ExperimentMode {
    Isothermal {
        temperatures: Vec<f64>, // K
    },
    NonIsothermal {
        t0: f64,                 // start temperature
        heating_rates: Vec<f64>, // K/min
    },
}
//================================================================================
/// CONFIG FOR COMPLEX SYNTHETIC DATA
#[derive(Clone, Debug)]

pub struct AdvancedTGAConfig {
    pub n_points: usize,
    pub dt: f64, // seconds

    pub experiment_mode: ExperimentMode,

    pub kinetic_model: KineticModel,

    pub mass_noise: Option<NoiseConfig>,
    pub temp_noise: Option<NoiseConfig>,
    pub spikes: Option<SpikeModel>,

    pub seed: u64,
}
impl VirtualTGA {
    fn normal_distribution(
        parameter: &str,
        sigma: f64,
    ) -> Result<Option<Normal<f64>>, TGADomainError> {
        if !sigma.is_finite() || sigma < 0.0 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synthetic data generator".to_string(),
                details: format!("{parameter} must be finite and non-negative, got {sigma}"),
            });
        }
        if sigma == 0.0 {
            return Ok(None);
        }
        Normal::new(0.0, sigma)
            .map(Some)
            .map_err(|error| TGADomainError::InvalidFilterParameters {
                filter: "synthetic data generator".to_string(),
                details: format!("invalid {parameter}: {error}"),
            })
    }

    fn validate_probability(parameter: &str, probability: f64) -> Result<(), TGADomainError> {
        if !probability.is_finite() || !(0.0..=1.0).contains(&probability) {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synthetic data generator".to_string(),
                details: format!("{parameter} must be between 0 and 1, got {probability}"),
            });
        }
        Ok(())
    }

    fn validate_noise_config(cfg: &NoiseConfig) -> Result<(), TGADomainError> {
        match &cfg.kind {
            NoiseKind::Gaussian { sigma } => {
                Self::normal_distribution("Gaussian sigma", *sigma)?;
            }
            NoiseKind::Uniform { amplitude } => {
                if !amplitude.is_finite() || *amplitude < 0.0 {
                    return Err(TGADomainError::InvalidFilterParameters {
                        filter: "synthetic data generator".to_string(),
                        details: format!(
                            "uniform amplitude must be finite and non-negative, got {amplitude}"
                        ),
                    });
                }
            }
            NoiseKind::Drift { slope } => {
                if !slope.is_finite() {
                    return Err(TGADomainError::InvalidFilterParameters {
                        filter: "synthetic data generator".to_string(),
                        details: format!("drift slope must be finite, got {slope}"),
                    });
                }
            }
            NoiseKind::Impulse {
                probability,
                amplitude,
            } => {
                Self::validate_probability("impulse probability", *probability)?;
                Self::normal_distribution("impulse amplitude", *amplitude)?;
            }
            NoiseKind::Flicker { amplitude } => {
                Self::normal_distribution("flicker amplitude", *amplitude)?;
            }
        }
        Ok(())
    }

    fn validate_spike_model(spike: &SpikeModel) -> Result<(), TGADomainError> {
        Self::validate_probability("spike probability", spike.probability)?;
        Self::normal_distribution("spike amplitude", spike.amplitude)?;
        Ok(())
    }

    fn validate_advanced_config(cfg: &AdvancedTGAConfig) -> Result<(), TGADomainError> {
        if cfg.n_points < 2 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synthetic data generator".to_string(),
                details: format!("at least two points are required, got {}", cfg.n_points),
            });
        }
        for noise in [&cfg.mass_noise, &cfg.temp_noise].into_iter().flatten() {
            Self::validate_noise_config(noise)?;
        }
        if let Some(spike) = &cfg.spikes {
            Self::validate_spike_model(spike)?;
        }
        Ok(())
    }

    fn generate_one_isothermal(
        cfg: &AdvancedTGAConfig,
        temperature: f64,
        index: u64,
    ) -> Result<SimulatedTGA, TGADomainError> {
        let mut rng = StdRng::seed_from_u64(cfg.seed.wrapping_add(index));

        let time: Vec<f64> = (0..cfg.n_points).map(|i| i as f64 * cfg.dt).collect();

        let mut temp_vec = vec![temperature; cfg.n_points];

        if let Some(noise) = &cfg.temp_noise {
            Self::apply_noise(&mut temp_vec, noise, &mut rng)?;
        }

        let mut mass = Self::generate_mass(&time, &temp_vec, &cfg.kinetic_model, cfg.dt);

        if let Some(noise) = &cfg.mass_noise {
            Self::apply_noise(&mut mass, noise, &mut rng)?;
        }

        if let Some(spike) = &cfg.spikes {
            Self::apply_spikes(&mut mass, spike, &mut rng)?;
        }

        Ok(SimulatedTGA {
            virtual_tga: VirtualTGA {
                time,
                temperature: temp_vec,
                mass,
            },
            meta: ExperimentMeta {
                identity: uuid::Uuid::new_v4().to_string(),
                id: format!("T = {:.1} K", temperature),
                heating_rate: None,
                isothermal_temperature: Some(temperature),
                thermal_mode: ExperimentThermalMode::Isothermal,
                comment: None,
                acquisition: Default::default(),
            },
        })
    }

    fn generate_one_ramp(
        cfg: &AdvancedTGAConfig,
        t0: f64,
        beta_min: f64, // K/min
        index: u64,
    ) -> Result<SimulatedTGA, TGADomainError> {
        let mut rng = StdRng::seed_from_u64(cfg.seed.wrapping_add(index));

        let beta = beta_min / 60.0; // convert to K/s

        let time: Vec<f64> = (0..cfg.n_points).map(|i| i as f64 * cfg.dt).collect();

        let mut temperature: Vec<f64> = time.iter().map(|t| t0 + beta * t).collect();

        if let Some(noise) = &cfg.temp_noise {
            Self::apply_noise(&mut temperature, noise, &mut rng)?;
        }

        let mut mass = Self::generate_mass(&time, &temperature, &cfg.kinetic_model, cfg.dt);

        if let Some(noise) = &cfg.mass_noise {
            Self::apply_noise(&mut mass, noise, &mut rng)?;
        }

        if let Some(spike) = &cfg.spikes {
            Self::apply_spikes(&mut mass, spike, &mut rng)?;
        }

        Ok(SimulatedTGA {
            virtual_tga: VirtualTGA {
                time,
                temperature,
                mass,
            },
            meta: ExperimentMeta {
                identity: uuid::Uuid::new_v4().to_string(),
                id: format!("β = {:.1} K/min", beta_min),
                heating_rate: Some(beta_min),
                isothermal_temperature: None,
                thermal_mode: ExperimentThermalMode::NonIsothermal,
                comment: None,
                acquisition: Default::default(),
            },
        })
    }

    fn generate_mass(time: &[f64], temperature: &[f64], model: &KineticModel, dt: f64) -> Vec<f64> {
        match model {
            KineticModel::ArrheniusSingle { m0, k0, e, r } => {
                let mut m = vec![*m0];
                for i in 0..time.len() - 1 {
                    let t = temperature[i];
                    let k = k0 * (-e / (r * t)).exp();
                    let next = m[i] * (-k * dt).exp();
                    m.push(next);
                }
                m
            }

            KineticModel::ArrheniusTwoComponent {
                m01,
                k01,
                e1,
                m02,
                k02,
                e2,
                r,
            } => {
                let mut m1 = *m01;
                let mut m2 = *m02;

                let mut total = vec![m1 + m2];

                for i in 0..time.len() - 1 {
                    let t = temperature[i];

                    let k1 = k01 * (-e1 / (r * t)).exp();
                    let k2 = k02 * (-e2 / (r * t)).exp();

                    m1 *= (-k1 * dt).exp();
                    m2 *= (-k2 * dt).exp();

                    total.push(m1 + m2);
                }

                total
            }
        }
    }
    #[allow(dead_code)]
    fn generate_voltage(
        time: &[f64],
        temperature: &[f64],
        model: &KineticModel,
        dt: f64,
    ) -> Vec<f64> {
        match model {
            KineticModel::ArrheniusSingle { m0, k0, e, r } => {
                let mut m = vec![*m0];
                for i in 0..time.len() - 1 {
                    let t = temperature[i];
                    let k = k0 * (-e / (r * t)).exp();
                    let next = m[i] * (-k * dt).exp();
                    m.push(next);
                }
                m
            }

            KineticModel::ArrheniusTwoComponent {
                m01,
                k01,
                e1,
                m02,
                k02,
                e2,
                r,
            } => {
                let mut m1 = *m01;
                let mut m2 = *m02;

                let mut total = vec![m1 + m2];

                for i in 0..time.len() - 1 {
                    let t = temperature[i];

                    let k1 = k01 * (-e1 / (r * t)).exp();
                    let k2 = k02 * (-e2 / (r * t)).exp();

                    m1 *= (-k1 * dt).exp();
                    m2 *= (-k2 * dt).exp();

                    total.push(m1 + m2);
                }

                total
            }
        }
    }

    fn apply_noise(
        data: &mut [f64],
        cfg: &NoiseConfig,
        rng: &mut StdRng,
    ) -> Result<(), TGADomainError> {
        Self::validate_noise_config(cfg)?;
        match &cfg.kind {
            NoiseKind::Gaussian { sigma } => {
                if let Some(dist) = Self::normal_distribution("Gaussian sigma", *sigma)? {
                    for v in data {
                        *v += dist.sample(rng);
                    }
                }
            }

            NoiseKind::Uniform { amplitude } => {
                if *amplitude > 0.0 {
                    let dist = Uniform::new(-amplitude, *amplitude).map_err(|error| {
                        TGADomainError::InvalidFilterParameters {
                            filter: "synthetic data generator".to_string(),
                            details: format!("invalid uniform amplitude {amplitude}: {error}"),
                        }
                    })?;
                    for v in data {
                        *v += dist.sample(rng);
                    }
                }
            }

            NoiseKind::Drift { slope } => {
                for (i, v) in data.iter_mut().enumerate() {
                    *v += slope * i as f64;
                }
            }

            NoiseKind::Impulse {
                probability,
                amplitude,
            } => {
                if *probability == 0.0 {
                    return Ok(());
                }

                let Some(dist) = Self::normal_distribution("impulse amplitude", *amplitude)? else {
                    return Ok(());
                };
                for v in data {
                    let r: f64 = rng.random();
                    if r < *probability {
                        *v += dist.sample(rng);
                    }
                }
            }

            NoiseKind::Flicker { amplitude } => {
                let Some(dist) = Self::normal_distribution("flicker amplitude", *amplitude)? else {
                    return Ok(());
                };
                let mut state = 0.0;
                for v in data {
                    state = 0.995 * state + dist.sample(rng);
                    *v += state;
                }
            }
        }
        Ok(())
    }

    fn apply_spikes(
        data: &mut [f64],
        spike: &SpikeModel,
        rng: &mut StdRng,
    ) -> Result<(), TGADomainError> {
        Self::validate_spike_model(spike)?;
        if spike.probability == 0.0 || spike.amplitude == 0.0 {
            return Ok(());
        }

        let Some(spike_dist) = Self::normal_distribution("spike amplitude", spike.amplitude)?
        else {
            return Ok(());
        };

        for v in data.iter_mut() {
            let r: f64 = rng.random();
            if r < spike.probability {
                *v += spike_dist.sample(rng);
            }
        }
        Ok(())
    }

    pub fn generate_series(cfg: &AdvancedTGAConfig) -> Result<Vec<SimulatedTGA>, TGADomainError> {
        Self::validate_advanced_config(cfg)?;
        match &cfg.experiment_mode {
            ExperimentMode::Isothermal { temperatures } => temperatures
                .iter()
                .enumerate()
                .map(|(i, &temp)| Self::generate_one_isothermal(cfg, temp, i as u64))
                .collect(),

            ExperimentMode::NonIsothermal { t0, heating_rates } => heating_rates
                .iter()
                .enumerate()
                .map(|(i, &beta_min)| Self::generate_one_ramp(cfg, *t0, beta_min, i as u64))
                .collect(),
        }
    }
}

impl TGASeries {
    pub fn create_series_from_synthetic_data(
        &mut self,
        config: &AdvancedTGAConfig,
    ) -> Result<(), TGADomainError> {
        let simulated = VirtualTGA::generate_series(config)?;
        let pending = simulated
            .into_iter()
            .map(|run| TGAExperiment::create_from_synthetic_data(&run.virtual_tga, run.meta))
            .collect::<Result<Vec<_>, _>>()?;

        let mut ids: HashSet<String> = self.ids().into_iter().collect();
        for experiment in &pending {
            let id = experiment.meta.id.clone();
            if !ids.insert(id.clone()) {
                return Err(TGADomainError::DuplicateExperimentId(id));
            }
        }

        for experiment in pending {
            self.push(experiment)?;
        }
        Ok(())
    }
}
//=======================================================================================================
// EASY EXPONENTIAL DECAY WITH NOISE AND OPTIONAL SPIKES
//=======================================================================================================
#[derive(Clone, Debug)]
pub struct NoiseModel {
    pub sigma: f64, // стандартное отклонение
}

#[derive(Clone, Debug)]
pub struct SpikeModel {
    pub probability: f64, // вероятность выброса на точку
    pub amplitude: f64,   // характерная амплитуда
}

#[derive(Clone, Debug)]
pub struct VirtualTGAConfig {
    pub n_points: usize,
    pub dt: f64,

    pub temperature: f64,
    pub temp_noise: NoiseModel,

    pub m0: f64,
    pub k: f64,
    pub mass_noise: NoiseModel,
    pub spikes: Option<SpikeModel>,

    pub seed: u64,
}
//===========================================================================================
impl VirtualTGA {
    pub fn generate(cfg: &VirtualTGAConfig) -> Result<Self, TGADomainError> {
        if cfg.n_points < 2 {
            return Err(TGADomainError::InvalidFilterParameters {
                filter: "synthetic data generator".to_string(),
                details: format!("at least two points are required, got {}", cfg.n_points),
            });
        }
        let temp_noise =
            Self::normal_distribution("temperature noise sigma", cfg.temp_noise.sigma)?;
        let mass_noise = Self::normal_distribution("mass noise sigma", cfg.mass_noise.sigma)?;
        if let Some(spike) = &cfg.spikes {
            Self::validate_spike_model(spike)?;
        }
        let mut rng = StdRng::seed_from_u64(cfg.seed);

        let time: Vec<f64> = (0..cfg.n_points).map(|i| i as f64 * cfg.dt).collect();

        let temperature: Vec<f64> = time
            .iter()
            .map(|_| cfg.temperature + temp_noise.as_ref().map_or(0.0, |d| d.sample(&mut rng)))
            .collect();

        let mut mass: Vec<f64> = time
            .iter()
            .map(|&t| {
                let clean = cfg.m0 * (-cfg.k * t).exp();
                clean + mass_noise.as_ref().map_or(0.0, |d| d.sample(&mut rng))
            })
            .collect();

        if let Some(spike) = &cfg.spikes {
            let Some(spike_noise) = Self::normal_distribution("spike amplitude", spike.amplitude)?
            else {
                return Ok(Self {
                    time,
                    temperature,
                    mass,
                });
            };
            for m in &mut mass {
                let r: f64 = rng.random();
                if r < spike.probability {
                    *m += spike_noise.sample(&mut rng);
                }
            }
        }

        Ok(Self {
            time,
            temperature,
            mass,
        })
    }

    pub fn write_txt(&self) -> std::io::Result<NamedTempFile> {
        let mut file = NamedTempFile::new()?;

        file.write_all(b"time mass temperature\n")?;

        for i in 0..self.time.len() {
            let line = format!(
                "{} {} {}\n",
                self.time[i], self.mass[i], self.temperature[i],
            );
            file.write_all(line.as_bytes())?;
        }

        Ok(file)
    }
}
//================================================================================================================
/// wrapper builder for VirtualTGA
pub struct VirtualTGABuilder {
    cfg: VirtualTGAConfig,
}

impl VirtualTGABuilder {
    pub fn new(n_points: usize, dt: f64) -> Self {
        Self {
            cfg: VirtualTGAConfig {
                n_points,
                dt,
                temperature: 300.0,
                temp_noise: NoiseModel { sigma: 0.0 },
                m0: 1.0,
                k: 1e-3,
                mass_noise: NoiseModel { sigma: 0.0 },
                spikes: None,
                seed: 42,
            },
        }
    }

    pub fn temperature(mut self, t: f64) -> Self {
        self.cfg.temperature = t;
        self
    }

    pub fn mass_kinetics(mut self, m0: f64, k: f64) -> Self {
        self.cfg.m0 = m0;
        self.cfg.k = k;
        self
    }

    pub fn mass_noise(mut self, sigma: f64) -> Self {
        self.cfg.mass_noise = NoiseModel { sigma };
        self
    }

    pub fn spikes(mut self, probability: f64, amplitude: f64) -> Self {
        self.cfg.spikes = Some(SpikeModel {
            probability,
            amplitude,
        });
        self
    }

    pub fn seed(mut self, seed: u64) -> Self {
        self.cfg.seed = seed;
        self
    }

    pub fn build(self) -> Result<VirtualTGA, TGADomainError> {
        VirtualTGA::generate(&self.cfg)
    }
}
//================================================================================================================
//  PIPELINR INVARIANT TEST
#[cfg(test)]
pub struct PipelineInvariantTest {
    pub df: DataFrame,
}

#[cfg(test)]
impl PipelineInvariantTest {
    pub fn from_lazy(frame: &LazyFrame) -> PolarsResult<Self> {
        Ok(Self {
            df: frame.clone().collect()?,
        })
    }

    pub fn no_nulls(&self, cols: &[&str]) {
        for &c in cols {
            let n = self.df.column(c).unwrap().null_count();
            assert_eq!(n, 0, "Column '{}' has {} nulls", c, n);
        }
    }

    pub fn same_length(&self, cols: &[&str]) {
        let len = self.df.height();
        for &c in cols {
            assert_eq!(
                self.df.column(c).unwrap().len(),
                len,
                "Column '{}' length mismatch",
                c
            );
        }
    }

    pub fn monotonic_increasing(&self, col: &str) {
        let s = self.df.column(col).unwrap().f64().unwrap();
        let mut prev = None;
        for v in s.into_no_null_iter() {
            if let Some(p) = prev {
                assert!(v > p, "Column '{}' not monotonic", col);
            }
            prev = Some(v);
        }
    }

    pub fn all_no_nulls(&self) {
        for s in self.df.columns() {
            let n = s.null_count();
            assert_eq!(n, 0, "Column '{}' has {} nulls", s.name(), n);
        }
    }

    pub fn min_length(&self, min: usize) {
        let h = self.df.height();
        assert!(h >= min, "DataFrame too short: {}, expected >= {}", h, min);
    }

    pub fn same_length_all(&self) {
        let len = self.df.height();
        for s in self.df.columns() {
            assert_eq!(s.len(), len, "Column '{}' length mismatch", s.name());
        }
    }
}

//===================================================================================
#[cfg(test)]
pub mod tests_afvanced_config {
    use super::*;
    use approx::assert_relative_eq;

    const R: f64 = 8.314;
    use crate::Kinetics::experimental_kinetics::kinetic_methods::kinetic_regression::linear_regression;
    use ndarray::Array1;
    fn base_config_single() -> AdvancedTGAConfig {
        AdvancedTGAConfig {
            n_points: 1000,
            dt: 0.1,
            experiment_mode: ExperimentMode::NonIsothermal {
                t0: 300.0,
                heating_rates: vec![5.0],
            },
            kinetic_model: KineticModel::ArrheniusSingle {
                m0: 100.0,
                k0: 1e5,
                e: 80000.0,
                r: R,
            },
            mass_noise: None,
            temp_noise: None,
            spikes: None,

            seed: 42,
        }
    }

    pub fn base_advanced_config_non_isothermal(
        T: f64,
        k0: f64,
        e: f64,
        dt: f64,
        n_points: usize,
        heating_rates: Vec<f64>,
    ) -> AdvancedTGAConfig {
        AdvancedTGAConfig {
            n_points,
            dt,
            experiment_mode: ExperimentMode::NonIsothermal {
                t0: T,
                heating_rates,
            },
            kinetic_model: KineticModel::ArrheniusSingle {
                m0: -1.0,
                k0,
                e,
                r: 8.314,
            },
            mass_noise: None,
            temp_noise: None,
            spikes: None,
            seed: 42,
        }
    }

    pub fn base_advanced_config_isothermal(
        k0: f64,
        e: f64,
        temperatures: Vec<f64>,
        dt: f64,
        n_points: usize,
    ) -> AdvancedTGAConfig {
        AdvancedTGAConfig {
            n_points,
            dt,
            experiment_mode: ExperimentMode::Isothermal { temperatures },
            kinetic_model: KineticModel::ArrheniusSingle {
                m0: -1.0,
                k0,
                e,
                r: 8.314,
            },
            mass_noise: None,
            temp_noise: None,
            spikes: None,
            seed: 7,
        }
    }

    pub fn build_series_from_cfg(
        cfg: &AdvancedTGAConfig,
        k: f64,
        b: f64,
        cutoff: f64,
    ) -> Result<TGASeries, TGADomainError> {
        let mut series = TGASeries::new();
        series.create_series_from_synthetic_data(cfg)?;

        for id in series.ids() {
            series.try_transform_by_id(&id, |exp| {
                let e = exp
                    .celsius_to_kelvin()?
                    .seconds_to_hours()?
                    .calibrate_mass_from_voltage(k, b)?
                    .conversion(0.0, cutoff, "eta")
                    .unwrap()
                    .derive_deta_dt("deta_dt")
                    .unwrap()
                    .derive_temperature_rate("dT_dt")?;
                let b = e.dataset.get_mass()?;
                let mass = b[0..10].as_ref();
                println!("mass {:?}", mass);
                let b = e.dataset.get_time()?;
                let time = b[0..10].as_ref();
                println!("\n time {:?}", time);
                let conversion = e.dataset.get_eta()?;
                println!(
                    "\n conversion: from {:?} to {:?}",
                    conversion.first(),
                    conversion.last()
                );
                let rates = e
                    .dataset
                    .materialize("time", &["deta_dt"])
                    .map_err(TGADomainError::PolarsError)?;
                if let Some(deta_dt) = rates.columns.get("deta_dt") {
                    println!(
                        "\n deta_dt: from {:?} to {:?}",
                        deta_dt.first(),
                        deta_dt.last()
                    );
                }
                Ok(e)
            })?;
        }
        Ok(series)
    }

    pub fn build_series_from_cfg_with_m0(
        cfg: &AdvancedTGAConfig,
        k: f64,
        b: f64,
        m0: f64,
    ) -> Result<TGASeries, TGADomainError> {
        let mut series = TGASeries::new();
        series.create_series_from_synthetic_data(cfg)?;

        for id in series.ids() {
            series.try_transform_by_id(&id, |exp| {
                let e = exp
                    .celsius_to_kelvin()?
                    .seconds_to_hours()?
                    .calibrate_mass_from_voltage(k, b)?
                    .conversion_with_m0(m0, "eta")?
                    .derive_deta_dt("deta_dt")?
                    .derive_temperature_rate("dT_dt")?;
                Ok(e)
            })?;
        }

        Ok(series)
    }
    #[test]
    pub fn test_dm_dt_eq_k_m_isothermal() {
        let T = vec![520.0, 540.0, 560.0, 580.0, 600.0, 620.0];
        let cfg = base_advanced_config_isothermal(1e5, 80_000.0, T.clone(), 0.1, 10_000);
        let series = build_series_from_cfg(&cfg, -1.0, 0.0, 1e-4).unwrap();
        let mut k_vec = vec![];
        for i in series.experiments().iter() {
            let aligned = i.dataset.materialize("time", &["eta", "deta_dt"]).unwrap();
            let conversion = Array1::from(aligned.columns["eta"].as_ref().clone());
            let deta_dt = Array1::from(aligned.columns["deta_dt"].as_ref().clone());
            let res = linear_regression(&conversion, &deta_dt).unwrap();
            let k = res.slope;
            let b = res.intercept;
            let r2 = res.r2;
            println!("\n k: {:?} b: {:?} r2: {:?}", k, b, r2);
            // deta/dt = K*(1-eta) => deta/dt=y, eta=x, y = kx+b, k must be -b
            k_vec.push(b);
            //      .("\n conversion: from {:?} to {:?}", conversion.first(), conversion.last());
            //  println!("\n deta_dt: from {:?} to {:?}", deta_dt.first(), deta_dt.last());
        }
        let T_inv = T.iter().map(|&t| -1.0 / t).collect::<Vec<f64>>();
        let ln_k = k_vec.iter().map(|&k| k.abs().ln()).collect::<Vec<f64>>();
        let T_inv = Array1::from(T_inv);
        let ln_k = Array1::from(ln_k);

        let res = linear_regression(&T_inv, &ln_k).unwrap();

        let k = res.slope * 8.314;
        let b = res.intercept;
        let r2 = res.r2;
        println!("\n k: {:?} b: {:?} r2: {:?}", k, b, r2);
        assert!(r2 > 0.99);
        assert_relative_eq!(k, 80000.0, epsilon = 1000.0);
    }

    #[test]
    pub fn test_dm_dt_eq_k_m_nonisothermal() {
        let heating_rates = vec![0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5];
        let cfg =
            base_advanced_config_non_isothermal(520.0, 1e5, 77_500.0, 0.1, 10_000, heating_rates);
        let series = build_series_from_cfg(&cfg, -1.0, 0.0, 1e-4).unwrap();

        let mut all_T_inv = vec![];
        let mut all_complex = vec![];

        for i in series.experiments().iter() {
            let aligned = i
                .dataset
                .materialize("time", &["eta", "deta_dt", "temperature"])
                .unwrap();
            let conversion = &aligned.columns["eta"];
            let deta_dt = &aligned.columns["deta_dt"];
            let temp = &aligned.columns["temperature"];

            // deta/dt = K(T(t))*(1-eta) => (deta/dt)/(1-eta) = K(T(t)) => ln((deta/dt)/(1-eta)) = ln(K(T(t)))= ln k0 - (E/R)*1/T
            for j in 0..conversion.len() {
                let eta = conversion[j];
                let deta = deta_dt[j];
                let t = temp[j];

                if eta.abs() < 0.99 && deta.abs() > 1e-10 {
                    let complex_val = (deta.abs() / (1.0 - eta.abs())).ln();
                    let t_inv = -1.0 / t;

                    if complex_val.is_finite() && t_inv.is_finite() {
                        all_complex.push(complex_val);
                        all_T_inv.push(t_inv);
                    }
                }
            }
        }

        let T_inv = Array1::from(all_T_inv);
        let complex = Array1::from(all_complex);
        let res = linear_regression(&T_inv, &complex).unwrap();
        let k = res.slope * 8.314;
        let b = res.intercept;
        let r2 = res.r2;
        println!("\n E: {:?} ln(k0): {:?} r2: {:?}", k, b, r2);
        println!("k0: {:?}", b.exp());

        assert!(r2 > 0.95);
        assert_relative_eq!(k, 77_500.0, epsilon = 5000.0);
    }
    #[test]
    fn mass_monotonic_without_noise() {
        let cfg = base_config_single();
        let series = VirtualTGA::generate_series(&cfg).unwrap();
        let exp = &series[0];

        for i in 1..exp.virtual_tga.mass.len() {
            assert!(
                exp.virtual_tga.mass[i] <= exp.virtual_tga.mass[i - 1],
                "Mass is not monotonically decreasing"
            );
        }
    }

    #[test]
    fn temperature_linear_ramp() {
        let cfg = base_config_single();
        let series = VirtualTGA::generate_series(&cfg).unwrap();
        let exp = &series[0];

        for i in 1..exp.virtual_tga.temperature.len() {
            assert!(
                exp.virtual_tga.temperature[i] > exp.virtual_tga.temperature[i - 1],
                "Temperature is not increasing"
            );
        }
    }
    #[test]
    fn reproducible_by_seed() {
        let mut cfg = base_config_single();
        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Gaussian { sigma: 0.01 },
        });
        cfg.temp_noise = Some(NoiseConfig {
            kind: NoiseKind::Gaussian { sigma: 0.1 },
        });

        let s1 = VirtualTGA::generate_series(&cfg).unwrap();
        let s2 = VirtualTGA::generate_series(&cfg).unwrap();

        assert_eq!(s1[0].virtual_tga.mass, s2[0].virtual_tga.mass);
        assert_eq!(s1[0].virtual_tga.temperature, s2[0].virtual_tga.temperature);

        cfg.seed += 1;
        let s3 = VirtualTGA::generate_series(&cfg).unwrap();
        assert_ne!(s1[0].virtual_tga.mass, s3[0].virtual_tga.mass);
        assert_ne!(s1[0].virtual_tga.temperature, s3[0].virtual_tga.temperature);
    }

    #[test]
    fn spikes_modify_signal() {
        let mut cfg = base_config_single();
        cfg.spikes = Some(SpikeModel {
            probability: 0.5,
            amplitude: 50.0,
        });

        let series = VirtualTGA::generate_series(&cfg).unwrap();
        let exp = &series[0];

        let mut spike_detected = false;

        for i in 1..exp.virtual_tga.mass.len() {
            if (exp.virtual_tga.mass[i] - exp.virtual_tga.mass[i - 1]).abs() > 10.0 {
                spike_detected = true;
                break;
            }
        }

        assert!(spike_detected, "No spikes detected");
    }

    #[test]
    fn two_component_decay_shape() {
        let cfg = AdvancedTGAConfig {
            n_points: 1000,
            dt: 0.1,
            experiment_mode: ExperimentMode::NonIsothermal {
                t0: 300.0,
                heating_rates: vec![5.0],
            },
            kinetic_model: KineticModel::ArrheniusTwoComponent {
                m01: 50.0,
                // Fast component gives the early drop; the slower component
                // remains measurable as a tail over this short test ramp.
                k01: 1e5,
                e1: 30000.0,
                m02: 50.0,
                k02: 7e4,
                e2: 45000.0,
                r: R,
            },
            mass_noise: None,
            temp_noise: None,
            spikes: None,

            seed: 7,
        };

        let series = VirtualTGA::generate_series(&cfg).unwrap();
        let exp = &series[0];

        let initial_drop = exp.virtual_tga.mass[10] - exp.virtual_tga.mass[0];
        let later_drop = exp.virtual_tga.mass[900] - exp.virtual_tga.mass[890];

        assert!(
            initial_drop.abs() > 10.0 * later_drop.abs(),
            "Expected a fast initial decay followed by a slower tail; early drop={:.6}, late drop={:.6}",
            initial_drop.abs(),
            later_drop.abs()
        );
        assert!(
            later_drop.abs() > 0.01,
            "The slow component should produce a measurable tail; late drop={:.6}",
            later_drop.abs()
        );
    }

    #[test]
    fn gaussian_noise_changes_variance() {
        let mut cfg = base_config_single();
        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Gaussian { sigma: 5.0 },
        });

        let noisy = VirtualTGA::generate_series(&cfg).unwrap();

        cfg.mass_noise = None;
        let clean = VirtualTGA::generate_series(&cfg).unwrap();

        let var_noisy: f64 = variance(&noisy[0].virtual_tga.mass);
        let var_clean: f64 = variance(&clean[0].virtual_tga.mass);

        assert!(var_noisy > var_clean);
    }

    #[test]
    fn invalid_noise_parameters_return_errors_before_series_mutation() {
        let mut cfg = base_config_single();
        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Gaussian { sigma: f64::NAN },
        });
        let mut series = TGASeries::new();

        assert!(matches!(
            series.create_series_from_synthetic_data(&cfg),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));
        assert!(series.ids().is_empty());

        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Uniform { amplitude: -1.0 },
        });
        assert!(matches!(
            VirtualTGA::generate_series(&cfg),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));

        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Impulse {
                probability: 1.1,
                amplitude: 1.0,
            },
        });
        assert!(matches!(
            VirtualTGA::generate_series(&cfg),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));
    }

    #[test]
    fn zero_noise_and_too_short_generator_input_are_handled_without_panics() {
        let mut cfg = base_config_single();
        cfg.mass_noise = Some(NoiseConfig {
            kind: NoiseKind::Gaussian { sigma: 0.0 },
        });
        assert!(VirtualTGA::generate_series(&cfg).is_ok());

        cfg.n_points = 1;
        assert!(matches!(
            VirtualTGA::generate_series(&cfg),
            Err(TGADomainError::InvalidFilterParameters { .. })
        ));

        cfg.n_points = 10;
        cfg.seed = u64::MAX;
        cfg.experiment_mode = ExperimentMode::Isothermal {
            temperatures: vec![500.0, 510.0],
        };
        assert_eq!(VirtualTGA::generate_series(&cfg).unwrap().len(), 2);
    }

    #[test]
    fn synthetic_series_id_conflicts_do_not_partially_append_runs() {
        let mut cfg = base_config_single();
        cfg.experiment_mode = ExperimentMode::Isothermal {
            temperatures: vec![600.01, 600.02],
        };
        let mut series = TGASeries::new();
        let error = series.create_series_from_synthetic_data(&cfg).unwrap_err();

        assert!(matches!(error, TGADomainError::DuplicateExperimentId(_)));
        assert!(series.ids().is_empty());

        cfg.experiment_mode = ExperimentMode::Isothermal {
            temperatures: vec![600.0],
        };
        let seed_experiment = VirtualTGA::generate_series(&cfg).unwrap().remove(0);
        series
            .create_from_synthetic_data(&seed_experiment.virtual_tga, seed_experiment.meta)
            .unwrap();

        let before = series.ids();
        assert!(matches!(
            series.create_series_from_synthetic_data(&cfg),
            Err(TGADomainError::DuplicateExperimentId(_))
        ));
        assert_eq!(series.ids(), before);
    }

    fn variance(data: &[f64]) -> f64 {
        let mean = data.iter().sum::<f64>() / data.len() as f64;
        data.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / data.len() as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cut_interval_keeps_column_lengths_equal() {
        let _cfg = VirtualTGAConfig {
            n_points: 10_000,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.2 },
            m0: 10.0,
            k: 1e-4,
            mass_noise: NoiseModel { sigma: 1e-3 },
            spikes: Some(SpikeModel {
                probability: 1e-4,
                amplitude: 0.1,
            }),
            seed: 42,
        };
    }

    #[test]
    fn virtual_tga_generate_creates_correct_number_of_points() {
        let cfg = VirtualTGAConfig {
            n_points: 100,
            dt: 0.1,
            temperature: 500.0,
            temp_noise: NoiseModel { sigma: 0.1 },
            m0: 5.0,
            k: 1e-3,
            mass_noise: NoiseModel { sigma: 1e-4 },
            spikes: None,
            seed: 123,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        println!("time {:?}", virtual_tga.time);

        assert_eq!(virtual_tga.time.len(), cfg.n_points);
        assert_eq!(virtual_tga.temperature.len(), cfg.n_points);
        assert_eq!(virtual_tga.mass.len(), cfg.n_points);
    }

    #[test]
    fn virtual_tga_write_txt_creates_file_with_data() {
        let cfg = VirtualTGAConfig {
            n_points: 50,
            dt: 0.2,
            temperature: 400.0,
            temp_noise: NoiseModel { sigma: 0.05 },
            m0: 2.0,
            k: 2e-3,
            mass_noise: NoiseModel { sigma: 5e-5 },
            spikes: Some(SpikeModel {
                probability: 0.01,
                amplitude: 0.02,
            }),
            seed: 456,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let file = virtual_tga.write_txt().unwrap();

        // Check that the file exists
        assert!(file.path().exists());

        // Read the content
        let content = std::fs::read_to_string(file.path()).unwrap();

        // Check header
        assert!(content.starts_with("time mass temperature\n"));

        // Check number of lines (header + data lines)
        let lines: Vec<&str> = content.lines().collect();
        assert_eq!(lines.len(), cfg.n_points + 1);

        // Check that data lines have three values each
        for line in &lines[1..] {
            let parts: Vec<&str> = line.split_whitespace().collect();
            assert_eq!(parts.len(), 3);
            // Optionally, check that they are parseable as f64
            for part in parts {
                assert!(part.parse::<f64>().is_ok());
            }
        }
    }

    #[test]
    fn virtual_tga_write_txt_data_matches_struct() {
        let cfg = VirtualTGAConfig {
            n_points: 10,
            dt: 1.0,
            temperature: 300.0,
            temp_noise: NoiseModel { sigma: 0.0 }, // No noise for exact match
            m0: 1.0,
            k: 0.1,
            mass_noise: NoiseModel { sigma: 0.0 },
            spikes: None,
            seed: 789,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();
        let file = virtual_tga.write_txt().unwrap();

        let content = std::fs::read_to_string(file.path()).unwrap();
        let lines: Vec<&str> = content.lines().collect();

        for (i, line) in lines.iter().skip(1).enumerate() {
            let parts: Vec<f64> = line
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(parts[0], virtual_tga.time[i]);
            assert_eq!(parts[1], virtual_tga.mass[i]);
            assert_eq!(parts[2], virtual_tga.temperature[i]);
        }
    }

    #[test]
    fn virtual_tga_generate_with_spikes_includes_spikes() {
        let cfg = VirtualTGAConfig {
            n_points: 1000,
            dt: 0.1,
            temperature: 600.0,
            temp_noise: NoiseModel { sigma: 0.0 },
            m0: 10.0,
            k: 1e-4,
            mass_noise: NoiseModel { sigma: 0.0 },
            spikes: Some(SpikeModel {
                probability: 0.1,
                amplitude: 1.0,
            }),
            seed: 999,
        };

        let virtual_tga = VirtualTGA::generate(&cfg).unwrap();

        // Since spikes are added, mass should not be exactly the exponential decay
        let expected_mass: Vec<f64> = virtual_tga
            .time
            .iter()
            .map(|&t| cfg.m0 * (-cfg.k * t).exp())
            .collect();

        let mut has_spike = false;
        for (actual, expected) in virtual_tga.mass.iter().zip(expected_mass.iter()) {
            if (actual - expected).abs() > 1e-6 {
                // Allow small floating point differences
                has_spike = true;
                break;
            }
        }
        assert!(has_spike, "Expected at least one spike in the data");
    }
}

#[cfg(test)]
mod tests2 {

    use crate::Kinetics::experimental_kinetics::exp_engine_api::ViewRange;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::Unit;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset_test::tests::{
        ds_from_csv, make_csv,
    };
    use polars::prelude::{IntoLazy, NamedFrom, Series};

    #[test]
    fn sample_columns_preserves_breaks_at_nulls_instead_of_bridging_them() {
        let csv = make_csv(10, 42);
        let mut ds = ds_from_csv(&csv);
        let mut frame = ds.frame.clone().collect().unwrap();
        let mut mass = frame
            .column("mass")
            .unwrap()
            .f64()
            .unwrap()
            .iter()
            .collect::<Vec<_>>();
        mass[3..5].fill(None);
        mass[7] = None;
        frame
            .with_column(Series::new("mass".into(), mass).into())
            .unwrap();
        ds.frame = frame.lazy();

        let series = ds.sample_columns("time", &["mass"], None, 20).unwrap();

        assert_eq!(series.len(), 1);
        assert_eq!(series[0].segment_starts, [0, 3, 5]);
        assert_eq!(series[0].x.len(), series[0].y.len());
        let expected_x = [0.0, 0.1, 0.2, 0.5, 0.6, 0.8, 0.9];
        assert!(
            series[0]
                .x
                .iter()
                .zip(expected_x)
                .all(|(actual, expected)| (actual - expected).abs() < 1e-12)
        );
        assert_eq!(series[0].y.len(), 7);
    }

    #[test]
    fn sample_columns_respects_max_points() {
        let csv = make_csv(100_000, 42);
        let ds = ds_from_csv(&csv);

        let series = ds.sample_columns("time", &["mass"], None, 2000).unwrap();

        assert_eq!(series.len(), 1);
        assert!(series[0].x.len() <= 2000);
        assert_eq!(series[0].x.len(), series[0].y.len());
        assert_eq!(series[0].segment_starts, [0]);
    }
    #[test]
    fn sample_columns_respects_max_points2() {
        let csv = make_csv(100_000, 123);
        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap();

        let out = ds.sample_columns("time", &["mass"], None, 2000).unwrap();

        assert_eq!(out.len(), 1);

        let s = &out[0];
        assert!(s.x.len() <= 2000);
        assert_eq!(s.x.len(), s.y.len());
    }
    #[test]
    fn sample_columns_respects_range() {
        let csv = make_csv(10_000, 7);
        let ds = ds_from_csv(&csv);

        let series = ds
            .sample_columns(
                "time",
                &["mass"],
                Some(ViewRange {
                    t_min: 10.0,
                    t_max: 20.0,
                }),
                500,
            )
            .unwrap();

        let s = &series[0];
        assert!(!s.x.is_empty());

        assert!(s.x.iter().all(|&t| t >= 10.0 && t <= 20.0));
    }

    #[test]
    fn sample_columns_respects_view_range2() {
        let csv = make_csv(50_000, 999);
        let ds = ds_from_csv(&csv)
            .bind_time("time", Unit::Second)
            .unwrap()
            .bind_mass("mass", Unit::Milligram)
            .unwrap();

        let out = ds
            .sample_columns(
                "time",
                &["mass"],
                Some(ViewRange {
                    t_min: 100.0,
                    t_max: 200.0,
                }),
                1000,
            )
            .unwrap();

        let s = &out[0];
        assert!(!s.x.is_empty());

        for &t in &s.x {
            assert!(t >= 100.0 && t <= 200.0);
        }
    }
}

#[cfg(test)]
mod synthetic_dataset_tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::one_experiment_dataset::{ColumnOrigin, Unit};
    #[test]
    fn create_from_synthetic_data_sets_schema_fields() {
        let virtual_tga = VirtualTGA {
            time: vec![0.0, 1.0, 2.0],
            mass: vec![10.0, 9.5, 9.0],
            temperature: vec![300.0, 301.0, 302.0],
        };

        let ds = TGADataset::create_from_synthetic_data(&virtual_tga).unwrap();

        assert_eq!(ds.schema.time.as_deref(), Some("time"));
        assert_eq!(ds.schema.mass.as_deref(), Some("mass"));
        assert_eq!(ds.schema.temperature.as_deref(), Some("temperature"));
        assert_eq!(ds.schema.columns.get("time").unwrap().unit, Unit::Second);
        assert_eq!(ds.schema.columns.get("mass").unwrap().unit, Unit::Milligram);
        assert_eq!(
            ds.schema.columns.get("temperature").unwrap().unit,
            Unit::Kelvin
        );
        assert_eq!(
            ds.schema.columns.get("time").unwrap().origin,
            ColumnOrigin::Raw
        );
        assert_eq!(
            ds.schema.columns.get("mass").unwrap().origin,
            ColumnOrigin::Raw
        );
        assert_eq!(
            ds.schema.columns.get("temperature").unwrap().origin,
            ColumnOrigin::Raw
        );
    }

    #[test]
    fn create_from_synthetic_data_puts_time_mass_temperature_in_correct_columns() {
        let virtual_tga = VirtualTGA {
            time: vec![0.0, 0.5, 1.0, 1.5],
            mass: vec![5.0, 4.8, 4.6, 4.5],
            temperature: vec![295.0, 300.0, 305.0, 310.0],
        };

        let ds = TGADataset::create_from_synthetic_data(&virtual_tga).unwrap();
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
        let temperature: Vec<f64> = df
            .column("temperature")
            .unwrap()
            .f64()
            .unwrap()
            .into_no_null_iter()
            .collect();

        assert_eq!(time, virtual_tga.time);
        assert_eq!(mass, virtual_tga.mass);
        assert_eq!(temperature, virtual_tga.temperature);
    }

    #[test]
    fn create_from_synthetic_data_rejects_mismatched_lengths() {
        let virtual_tga = VirtualTGA {
            time: vec![0.0, 1.0, 2.0],
            mass: vec![10.0, 9.0],
            temperature: vec![300.0, 301.0, 302.0],
        };

        let err = TGADataset::create_from_synthetic_data(&virtual_tga).unwrap_err();
        match err {
            TGADomainError::InvalidOperation(msg) => {
                assert!(msg.contains("equal lengths"));
            }
            _ => panic!("Unexpected error variant"),
        }
    }
}
