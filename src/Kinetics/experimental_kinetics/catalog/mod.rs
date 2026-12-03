//! Typed metadata contracts for the experimental-kinetics catalog.
//!
//! The catalog indexes experiments, series, immutable processing publications,
//! and external files. It does not own numeric frames or replace typed KiThe
//! documents. Persistence and synchronization are implemented by adapters.

pub mod client;
mod store;
pub use store::{
    ArtifactHashProgress, CatalogStore, CatalogStoreError, LocalArtifactIntegrity,
    LocalArtifactResolution, source_kind_from_lineage,
};

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct CatalogId(String);

impl CatalogId {
    pub fn new() -> Self {
        Self(uuid::Uuid::new_v4().to_string())
    }

    pub fn parse(value: impl Into<String>) -> Result<Self, CatalogValidationError> {
        let value = value.into();
        if uuid::Uuid::parse_str(&value).is_err() {
            return Err(CatalogValidationError::InvalidId(value));
        }
        Ok(Self(value))
    }

    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl Default for CatalogId {
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Display for CatalogId {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(self.as_str())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SourceKind {
    Measured,
    Synthetic,
    Reconstructed,
    Mixed,
    Unknown,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogObjectKind {
    Experiment,
    Series,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogArtifactPurpose {
    RawInstrumentData,
    TypedKiTheDocument,
    ProcessedResults,
    PlotImage,
    EditableKiThePlot,
    Other,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CatalogArtifactFile {
    pub path: std::path::PathBuf,
    pub purpose: CatalogArtifactPurpose,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArtifactLocation {
    Local {
        root_id: String,
        relative_path: String,
    },
    Server {
        storage_key: String,
    },
}

/// An immutable reference to one observed file version; file bytes remain outside the catalog DB.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogArtifact {
    pub id: CatalogId,
    pub purpose: CatalogArtifactPurpose,
    pub format: String,
    pub file_name: String,
    pub size_bytes: u64,
    pub sha256: String,
    pub locations: Vec<ArtifactLocation>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogExperiment {
    pub id: CatalogId,
    /// KiThe's immutable experiment identity, not its editable display name.
    pub source_identity: String,
    pub display_name: String,
    pub source_kind: SourceKind,
    #[serde(default)]
    pub date: Option<String>,
    /// Optional free-text label only; structured sample identity is linked by `experiment_samples`.
    pub sample: Option<String>,
    pub instrument: Option<String>,
    pub operator: Option<String>,
    pub thermal_mode: Option<CatalogThermalMode>,
    pub temperature_k: Option<f64>,
    pub heating_rate_k_per_min: Option<f64>,
    pub comment: Option<String>,
    #[serde(default)]
    pub tags: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogThermalMode {
    Isothermal,
    NonIsothermal,
    Unspecified,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogSeries {
    pub id: CatalogId,
    pub display_name: String,
    pub description: Option<String>,
}

/// A research campaign grouping related substances and their experimental series.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogStudy {
    pub id: CatalogId,
    pub display_name: String,
    pub description: Option<String>,
}

/// Chemical identity. Preparation-specific information belongs to `CatalogSample`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogSubstance {
    pub id: CatalogId,
    pub display_name: String,
    pub formula: Option<String>,
    pub cas_number: Option<String>,
    pub inchi_key: Option<String>,
    pub description: Option<String>,
}

/// A prepared material or batch measured in one or more experiments.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogSample {
    pub id: CatalogId,
    pub substance_id: CatalogId,
    pub display_name: String,
    pub batch_label: Option<String>,
    pub preparation_note: Option<String>,
}

/// Portable metadata-only view of a study and its independent kinetic series.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogStudyManifest {
    pub schema_version: u32,
    pub study: CatalogStudy,
    pub substances: Vec<CatalogSubstance>,
    pub samples: Vec<CatalogSample>,
    pub series: Vec<CatalogStudySeriesManifest>,
}

/// A series stays a distinct kinetic input; publications are referenced, not copied.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogStudySeriesManifest {
    pub series: CatalogSeries,
    pub substance_id: Option<CatalogId>,
    pub current_members: Vec<PublishedSeriesMember>,
    pub experiment_samples: Vec<CatalogExperimentSample>,
    pub publications: Vec<CatalogPublication>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogExperimentSample {
    pub experiment_id: CatalogId,
    pub sample_id: CatalogId,
}

#[derive(Debug, thiserror::Error)]
pub enum CatalogStudyManifestError {
    #[error("study manifest JSON is invalid: {0}")]
    Serialization(#[from] serde_json::Error),
    #[error("study manifest validation failed: {0}")]
    Validation(#[from] CatalogValidationError),
}

/// Ordered membership is captured by a publication, so later edits do not
/// rewrite the historical scope of a published analysis.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PublishedSeriesMember {
    pub experiment_id: CatalogId,
    pub ordinal: u32,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogPublication {
    pub id: CatalogId,
    pub object_kind: CatalogObjectKind,
    pub object_id: CatalogId,
    pub parent_publication_id: Option<CatalogId>,
    pub created_at_rfc3339: String,
    pub author: Option<String>,
    pub description: Option<String>,
    pub series_members: Vec<PublishedSeriesMember>,
    pub artifact_ids: Vec<CatalogId>,
    /// Metadata as it was published, independent of later edits to catalog search cards.
    #[serde(default)]
    pub snapshot: Option<CatalogPublicationSnapshot>,
    /// Compact scientific summary extracted from attached typed documents.
    #[serde(default)]
    pub typed_documents: Vec<CatalogTypedDocumentSummary>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogTypedDocumentSummary {
    pub file_name: String,
    #[serde(default)]
    pub analysis_results:
        Vec<crate::Kinetics::experimental_kinetics::analysis_results::AnalysisResultRecord>,
    #[serde(default)]
    pub kinetic_method_outputs: Vec<CatalogKineticMethodOutput>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogKineticMethodOutput {
    pub experiment_identity: String,
    pub experiment_id_snapshot: String,
    pub output_column: String,
    pub method: String,
    pub model: Option<String>,
    pub solver: Option<String>,
    pub output_unit: String,
    pub parameters: Vec<(String, f64)>,
    pub sources: Vec<crate::Kinetics::experimental_kinetics::column_provenance::KineticSourceRef>,
    pub value_range: Option<(String, f64, f64)>,
    pub diagnostics: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogPublicationSnapshot {
    Experiment(CatalogExperiment),
    Series {
        series: CatalogSeries,
        experiments: Vec<CatalogExperiment>,
    },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CatalogValidationError {
    InvalidId(String),
    EmptySourceIdentity,
    EmptyDisplayName,
    EmptySubstanceName,
    EmptySampleName,
    InvalidDate(String),
    DuplicateSeriesMember(CatalogId),
    DuplicateMemberOrder(u32),
    InvalidMemberOrder { expected: u32, actual: u32 },
    DuplicateArtifact(CatalogId),
    PublicationSnapshotMismatch,
    UnsupportedStudyManifestVersion(u32),
    DuplicateStudyManifestSubstance(CatalogId),
    DuplicateStudyManifestSample(CatalogId),
    DuplicateStudyManifestExperimentSample(CatalogId),
    DuplicateStudyManifestSeries(CatalogId),
    DuplicateStudyManifestPublication(CatalogId),
    UnknownStudyManifestSubstance(CatalogId),
    UnknownStudyManifestSample(CatalogId),
    StudyManifestSampleSubstanceMismatch(CatalogId),
    StudyManifestSampleNotInSeries(CatalogId),
    InvalidSha256(String),
    InvalidRelativePath(String),
}

impl std::fmt::Display for CatalogValidationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidId(value) => write!(f, "invalid catalog UUID '{value}'"),
            Self::EmptySourceIdentity => write!(f, "source experiment identity is empty"),
            Self::EmptyDisplayName => write!(f, "catalog display name is empty"),
            Self::EmptySubstanceName => write!(f, "substance name is empty"),
            Self::EmptySampleName => write!(f, "sample name is empty"),
            Self::InvalidDate(value) => {
                write!(f, "invalid date '{value}'; expected ISO format YYYY-MM-DD")
            }
            Self::DuplicateSeriesMember(id) => write!(f, "duplicate series member {id:?}"),
            Self::DuplicateMemberOrder(order) => write!(f, "duplicate series member order {order}"),
            Self::InvalidMemberOrder { expected, actual } => {
                write!(f, "series member order is {actual}, expected {expected}")
            }
            Self::DuplicateArtifact(id) => write!(f, "duplicate artifact reference {id:?}"),
            Self::PublicationSnapshotMismatch => {
                write!(
                    f,
                    "publication metadata snapshot does not match its target and membership"
                )
            }
            Self::UnsupportedStudyManifestVersion(version) => {
                write!(f, "unsupported study manifest version {version}")
            }
            Self::DuplicateStudyManifestSubstance(id) => {
                write!(f, "duplicate substance {id} in study manifest")
            }
            Self::DuplicateStudyManifestSample(id) => {
                write!(f, "duplicate sample {id} in study manifest")
            }
            Self::DuplicateStudyManifestExperimentSample(id) => {
                write!(
                    f,
                    "experiment {id} has more than one sample link in study manifest"
                )
            }
            Self::DuplicateStudyManifestSeries(id) => {
                write!(f, "duplicate series {id} in study manifest")
            }
            Self::DuplicateStudyManifestPublication(id) => {
                write!(f, "duplicate publication {id} in study manifest")
            }
            Self::UnknownStudyManifestSubstance(id) => {
                write!(
                    f,
                    "series refers to substance {id} absent from study manifest"
                )
            }
            Self::UnknownStudyManifestSample(id) => {
                write!(f, "series refers to sample {id} absent from study manifest")
            }
            Self::StudyManifestSampleSubstanceMismatch(id) => {
                write!(
                    f,
                    "sample {id} belongs to a different substance than its series"
                )
            }
            Self::StudyManifestSampleNotInSeries(id) => {
                write!(
                    f,
                    "sample link refers to experiment {id} outside its series"
                )
            }
            Self::InvalidSha256(value) => write!(f, "invalid SHA-256 digest '{value}'"),
            Self::InvalidRelativePath(value) => {
                write!(f, "invalid relative artifact path '{value}'")
            }
        }
    }
}

impl CatalogStudy {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.display_name.trim().is_empty() {
            return Err(CatalogValidationError::EmptyDisplayName);
        }
        Ok(())
    }
}

impl CatalogSubstance {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.display_name.trim().is_empty() {
            return Err(CatalogValidationError::EmptySubstanceName);
        }
        Ok(())
    }
}

impl CatalogSample {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.display_name.trim().is_empty() {
            return Err(CatalogValidationError::EmptySampleName);
        }
        Ok(())
    }
}

impl CatalogStudyManifest {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.schema_version != 1 {
            return Err(CatalogValidationError::UnsupportedStudyManifestVersion(
                self.schema_version,
            ));
        }
        self.study.validate()?;
        let mut substance_ids = std::collections::HashSet::new();
        for substance in &self.substances {
            substance.validate()?;
            if !substance_ids.insert(substance.id.clone()) {
                return Err(CatalogValidationError::DuplicateStudyManifestSubstance(
                    substance.id.clone(),
                ));
            }
        }
        let mut sample_ids = std::collections::HashSet::new();
        for sample in &self.samples {
            sample.validate()?;
            if !substance_ids.contains(&sample.substance_id) {
                return Err(CatalogValidationError::UnknownStudyManifestSubstance(
                    sample.substance_id.clone(),
                ));
            }
            if !sample_ids.insert(sample.id.clone()) {
                return Err(CatalogValidationError::DuplicateStudyManifestSample(
                    sample.id.clone(),
                ));
            }
        }
        let mut series_ids = std::collections::HashSet::new();
        let mut publication_ids = std::collections::HashSet::new();
        for entry in &self.series {
            if entry.series.display_name.trim().is_empty() {
                return Err(CatalogValidationError::EmptyDisplayName);
            }
            if !series_ids.insert(entry.series.id.clone()) {
                return Err(CatalogValidationError::DuplicateStudyManifestSeries(
                    entry.series.id.clone(),
                ));
            }
            if let Some(substance_id) = &entry.substance_id
                && !substance_ids.contains(substance_id)
            {
                return Err(CatalogValidationError::UnknownStudyManifestSubstance(
                    substance_id.clone(),
                ));
            }
            validate_manifest_members(&entry.current_members)?;
            let member_ids = entry
                .current_members
                .iter()
                .map(|member| member.experiment_id.clone())
                .collect::<std::collections::HashSet<_>>();
            let mut linked_experiments = std::collections::HashSet::new();
            for link in &entry.experiment_samples {
                if !member_ids.contains(&link.experiment_id) {
                    return Err(CatalogValidationError::StudyManifestSampleNotInSeries(
                        link.experiment_id.clone(),
                    ));
                }
                if !linked_experiments.insert(link.experiment_id.clone()) {
                    return Err(
                        CatalogValidationError::DuplicateStudyManifestExperimentSample(
                            link.experiment_id.clone(),
                        ),
                    );
                }
                let sample = self
                    .samples
                    .iter()
                    .find(|sample| sample.id == link.sample_id)
                    .ok_or_else(|| {
                        CatalogValidationError::UnknownStudyManifestSample(link.sample_id.clone())
                    })?;
                if entry
                    .substance_id
                    .as_ref()
                    .is_some_and(|substance_id| substance_id != &sample.substance_id)
                {
                    return Err(
                        CatalogValidationError::StudyManifestSampleSubstanceMismatch(
                            sample.id.clone(),
                        ),
                    );
                }
            }
            for publication in &entry.publications {
                publication.validate()?;
                if publication.object_kind != CatalogObjectKind::Series
                    || publication.object_id != entry.series.id
                {
                    return Err(CatalogValidationError::PublicationSnapshotMismatch);
                }
                if !publication_ids.insert(publication.id.clone()) {
                    return Err(CatalogValidationError::DuplicateStudyManifestPublication(
                        publication.id.clone(),
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn to_json(&self) -> Result<String, CatalogStudyManifestError> {
        self.validate()?;
        Ok(serde_json::to_string_pretty(self)?)
    }

    pub fn from_json(json: &str) -> Result<Self, CatalogStudyManifestError> {
        let manifest: Self = serde_json::from_str(json)?;
        manifest.validate()?;
        Ok(manifest)
    }
}

fn validate_manifest_members(
    members: &[PublishedSeriesMember],
) -> Result<(), CatalogValidationError> {
    let mut ids = std::collections::HashSet::new();
    for (index, member) in members.iter().enumerate() {
        if !ids.insert(member.experiment_id.clone()) {
            return Err(CatalogValidationError::DuplicateSeriesMember(
                member.experiment_id.clone(),
            ));
        }
        let expected = u32::try_from(index).unwrap_or(u32::MAX);
        if member.ordinal != expected {
            return Err(CatalogValidationError::InvalidMemberOrder {
                expected,
                actual: member.ordinal,
            });
        }
    }
    Ok(())
}

impl std::error::Error for CatalogValidationError {}

impl CatalogExperiment {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.source_identity.trim().is_empty() {
            return Err(CatalogValidationError::EmptySourceIdentity);
        }
        if self.display_name.trim().is_empty() {
            return Err(CatalogValidationError::EmptyDisplayName);
        }
        if let Some(date) = &self.date
            && chrono::NaiveDate::parse_from_str(date, "%Y-%m-%d").is_err()
        {
            return Err(CatalogValidationError::InvalidDate(date.clone()));
        }
        Ok(())
    }
}

impl CatalogPublication {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        match (&self.snapshot, self.object_kind) {
            (
                Some(CatalogPublicationSnapshot::Experiment(experiment)),
                CatalogObjectKind::Experiment,
            ) if experiment.id == self.object_id
                && experiment.source_identity == self.object_id.as_str() =>
            {
                experiment.validate()?;
            }
            (
                Some(CatalogPublicationSnapshot::Series {
                    series,
                    experiments,
                }),
                CatalogObjectKind::Series,
            ) if series.id == self.object_id => {
                if series.display_name.trim().is_empty() {
                    return Err(CatalogValidationError::EmptyDisplayName);
                }
                if experiments.len() != self.series_members.len() {
                    return Err(CatalogValidationError::PublicationSnapshotMismatch);
                }
                for (experiment, member) in experiments.iter().zip(&self.series_members) {
                    experiment.validate()?;
                    if experiment.id != member.experiment_id
                        || experiment.source_identity != member.experiment_id.as_str()
                    {
                        return Err(CatalogValidationError::PublicationSnapshotMismatch);
                    }
                }
            }
            (Some(_), _) => return Err(CatalogValidationError::PublicationSnapshotMismatch),
            (None, _) => {}
        }
        if self
            .series_members
            .iter()
            .any(|member| member.experiment_id == self.object_id)
        {
            return Err(CatalogValidationError::DuplicateSeriesMember(
                self.object_id.clone(),
            ));
        }
        let mut member_ids = std::collections::HashSet::new();
        let mut ordinals = std::collections::HashSet::new();
        for (index, member) in self.series_members.iter().enumerate() {
            if !member_ids.insert(member.experiment_id.clone()) {
                return Err(CatalogValidationError::DuplicateSeriesMember(
                    member.experiment_id.clone(),
                ));
            }
            if !ordinals.insert(member.ordinal) {
                return Err(CatalogValidationError::DuplicateMemberOrder(member.ordinal));
            }
            if u32::try_from(index).ok() != Some(member.ordinal) {
                return Err(CatalogValidationError::InvalidMemberOrder {
                    expected: u32::try_from(index).unwrap_or(u32::MAX),
                    actual: member.ordinal,
                });
            }
        }
        let mut artifact_ids = std::collections::HashSet::new();
        for artifact_id in &self.artifact_ids {
            if !artifact_ids.insert(artifact_id) {
                return Err(CatalogValidationError::DuplicateArtifact(
                    artifact_id.clone(),
                ));
            }
        }
        Ok(())
    }
}

impl CatalogArtifact {
    pub fn validate(&self) -> Result<(), CatalogValidationError> {
        if self.sha256.len() != 64 || !self.sha256.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            return Err(CatalogValidationError::InvalidSha256(self.sha256.clone()));
        }
        for location in &self.locations {
            if let ArtifactLocation::Local { relative_path, .. } = location {
                let path = std::path::Path::new(relative_path);
                if path.is_absolute()
                    || path.components().any(|part| {
                        matches!(
                            part,
                            std::path::Component::ParentDir
                                | std::path::Component::RootDir
                                | std::path::Component::Prefix(_)
                        )
                    })
                {
                    return Err(CatalogValidationError::InvalidRelativePath(
                        relative_path.clone(),
                    ));
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalog_ids_round_trip_and_reject_non_uuids() {
        let id = CatalogId::new();
        let json = serde_json::to_string(&id).unwrap();
        assert_eq!(serde_json::from_str::<CatalogId>(&json).unwrap(), id);
        assert!(CatalogId::parse("not-an-id").is_err());
    }

    #[test]
    fn experiment_metadata_defaults_new_fields_and_validates_iso_date() {
        let id = CatalogId::new();
        let legacy = serde_json::json!({
            "id": id.as_str(),
            "source_identity": id.as_str(),
            "display_name": "legacy run",
            "source_kind": "unknown",
            "sample": null,
            "instrument": null,
            "operator": null,
            "thermal_mode": null,
            "temperature_k": null,
            "heating_rate_k_per_min": null,
            "comment": null
        });
        let mut experiment: CatalogExperiment = serde_json::from_value(legacy).unwrap();
        assert_eq!(experiment.date, None);
        assert!(experiment.tags.is_empty());
        assert!(experiment.validate().is_ok());

        experiment.date = Some("2026-12-01".into());
        assert!(experiment.validate().is_ok());
        experiment.date = Some("01/12/2026".into());
        assert!(matches!(
            experiment.validate(),
            Err(CatalogValidationError::InvalidDate(_))
        ));
    }

    #[test]
    fn artifact_validation_rejects_path_escape_and_bad_digest() {
        let mut artifact = CatalogArtifact {
            id: CatalogId::new(),
            purpose: CatalogArtifactPurpose::RawInstrumentData,
            format: "txt".into(),
            file_name: "run.txt".into(),
            size_bytes: 10,
            sha256: "a".repeat(64),
            locations: vec![ArtifactLocation::Local {
                root_id: "lab".into(),
                relative_path: "runs/run.txt".into(),
            }],
        };
        assert!(artifact.validate().is_ok());
        artifact.locations[0] = ArtifactLocation::Local {
            root_id: "lab".into(),
            relative_path: "../../outside.txt".into(),
        };
        assert!(matches!(
            artifact.validate(),
            Err(CatalogValidationError::InvalidRelativePath(_))
        ));
    }

    #[test]
    fn publication_rejects_duplicate_members_and_artifacts() {
        let experiment = CatalogId::new();
        let artifact = CatalogId::new();
        let publication = CatalogPublication {
            id: CatalogId::new(),
            object_kind: CatalogObjectKind::Series,
            object_id: CatalogId::new(),
            parent_publication_id: None,
            created_at_rfc3339: "2026-12-01T12:00:00Z".into(),
            author: None,
            description: None,
            series_members: vec![
                PublishedSeriesMember {
                    experiment_id: experiment.clone(),
                    ordinal: 0,
                },
                PublishedSeriesMember {
                    experiment_id: experiment,
                    ordinal: 1,
                },
            ],
            artifact_ids: vec![artifact.clone(), artifact],
            snapshot: None,
            typed_documents: vec![],
        };
        assert!(matches!(
            publication.validate(),
            Err(CatalogValidationError::DuplicateSeriesMember(_))
        ));
    }

    #[test]
    fn legacy_publications_load_without_metadata_snapshot() {
        let json = serde_json::json!({
            "id": CatalogId::new(),
            "object_kind": "experiment",
            "object_id": CatalogId::new(),
            "parent_publication_id": null,
            "created_at_rfc3339": "2026-12-01T10:00:00Z",
            "author": null,
            "description": null,
            "series_members": [],
            "artifact_ids": []
        });
        let publication: CatalogPublication = serde_json::from_value(json).unwrap();
        assert!(publication.snapshot.is_none());
    }

    #[test]
    fn publication_rejects_snapshot_for_another_target() {
        let target_id = CatalogId::new();
        let other_id = CatalogId::new();
        let publication = CatalogPublication {
            id: CatalogId::new(),
            object_kind: CatalogObjectKind::Experiment,
            object_id: target_id,
            parent_publication_id: None,
            created_at_rfc3339: "2026-12-01T10:00:00Z".into(),
            author: None,
            description: None,
            series_members: Vec::new(),
            artifact_ids: Vec::new(),
            snapshot: Some(CatalogPublicationSnapshot::Experiment(CatalogExperiment {
                id: other_id.clone(),
                source_identity: other_id.as_str().into(),
                display_name: "wrong target".into(),
                source_kind: SourceKind::Unknown,
                date: None,
                sample: None,
                instrument: None,
                operator: None,
                thermal_mode: None,
                temperature_k: None,
                heating_rate_k_per_min: None,
                comment: None,
                tags: Vec::new(),
            })),
            typed_documents: vec![],
        };
        assert_eq!(
            publication.validate(),
            Err(CatalogValidationError::PublicationSnapshotMismatch)
        );
    }

    #[test]
    fn study_manifest_validates_sample_links_and_preserves_them_in_json() {
        let substance_id = CatalogId::new();
        let sample_id = CatalogId::new();
        let series_id = CatalogId::new();
        let experiment_id = CatalogId::new();
        let manifest = CatalogStudyManifest {
            schema_version: 1,
            study: CatalogStudy {
                id: CatalogId::new(),
                display_name: "Campaign".into(),
                description: None,
            },
            substances: vec![CatalogSubstance {
                id: substance_id.clone(),
                display_name: "Material A".into(),
                formula: None,
                cas_number: None,
                inchi_key: None,
                description: None,
            }],
            samples: vec![CatalogSample {
                id: sample_id.clone(),
                substance_id: substance_id.clone(),
                display_name: "Batch 1".into(),
                batch_label: None,
                preparation_note: None,
            }],
            series: vec![CatalogStudySeriesManifest {
                series: CatalogSeries {
                    id: series_id,
                    display_name: "Isothermal series".into(),
                    description: None,
                },
                substance_id: Some(substance_id),
                current_members: vec![PublishedSeriesMember {
                    experiment_id: experiment_id.clone(),
                    ordinal: 0,
                }],
                experiment_samples: vec![CatalogExperimentSample {
                    experiment_id: experiment_id.clone(),
                    sample_id: sample_id.clone(),
                }],
                publications: Vec::new(),
            }],
        };
        let encoded = manifest.to_json().unwrap();
        assert_eq!(CatalogStudyManifest::from_json(&encoded).unwrap(), manifest);

        let mut invalid = manifest.clone();
        invalid.series[0].experiment_samples[0].experiment_id = CatalogId::new();
        assert_eq!(
            invalid.validate(),
            Err(CatalogValidationError::StudyManifestSampleNotInSeries(
                invalid.series[0].experiment_samples[0]
                    .experiment_id
                    .clone()
            ))
        );

        let mut invalid = manifest;
        invalid.samples[0].substance_id = CatalogId::new();
        assert!(matches!(
            invalid.validate(),
            Err(CatalogValidationError::UnknownStudyManifestSubstance(_))
        ));

        let mut invalid = CatalogStudyManifest::from_json(&encoded).unwrap();
        let other_substance = CatalogId::new();
        invalid.substances.push(CatalogSubstance {
            id: other_substance.clone(),
            display_name: "Material B".into(),
            formula: None,
            cas_number: None,
            inchi_key: None,
            description: None,
        });
        invalid.samples[0].substance_id = other_substance;
        assert!(matches!(
            invalid.validate(),
            Err(CatalogValidationError::StudyManifestSampleSubstanceMismatch(_))
        ));

        let mut invalid = CatalogStudyManifest::from_json(&encoded).unwrap();
        let duplicate_link = invalid.series[0].experiment_samples[0].clone();
        invalid.series[0].experiment_samples.push(duplicate_link);
        assert!(matches!(
            invalid.validate(),
            Err(CatalogValidationError::DuplicateStudyManifestExperimentSample(_))
        ));
    }
}
