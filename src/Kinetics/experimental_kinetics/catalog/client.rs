//! Versioned, transport-neutral contract for catalog card and file transfers.
//!
//! The virtual service exercises the same manifest, chunk, checksum and commit
//! contract as a future HTTP implementation. It is an explicit test endpoint,
//! never an automatic fallback for the local SQLite catalog.

use super::{
    ArtifactLocation, CatalogArtifact, CatalogArtifactPurpose, CatalogExperiment, CatalogId,
    CatalogObjectKind, CatalogPublication, CatalogSeries, CatalogValidationError,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, RwLock};

const MAX_PAGE_SIZE: usize = 500;
pub const CATALOG_WIRE_SCHEMA_VERSION: u32 = 1;
pub const CATALOG_TRANSFER_CHUNK_SIZE: usize = 1024 * 1024;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogServiceInfo {
    pub service_id: String,
    pub display_name: String,
    pub read_only: bool,
    pub wire_schema_version: u32,
    pub max_chunk_size: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogObjectRef {
    pub kind: CatalogObjectKind,
    pub id: CatalogId,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogSearchRequest {
    pub text: String,
    pub kind: Option<CatalogObjectKind>,
    pub page_size: usize,
    /// Opaque continuation token returned by the previous page.
    pub cursor: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogPublicationSearchRequest {
    pub text: String,
    pub page_size: usize,
    pub cursor: Option<String>,
}

impl Default for CatalogPublicationSearchRequest {
    fn default() -> Self {
        Self {
            text: String::new(),
            page_size: 50,
            cursor: None,
        }
    }
}

impl Default for CatalogSearchRequest {
    fn default() -> Self {
        Self {
            text: String::new(),
            kind: None,
            page_size: 50,
            cursor: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum CatalogSearchEntry {
    Experiment(CatalogExperiment),
    Series(CatalogSeries),
}

impl CatalogSearchEntry {
    pub fn object_ref(&self) -> CatalogObjectRef {
        match self {
            Self::Experiment(experiment) => CatalogObjectRef {
                kind: CatalogObjectKind::Experiment,
                id: experiment.id.clone(),
            },
            Self::Series(series) => CatalogObjectRef {
                kind: CatalogObjectKind::Series,
                id: series.id.clone(),
            },
        }
    }

    fn sort_key(&self) -> (u8, &str) {
        match self {
            Self::Experiment(experiment) => (0, experiment.id.as_str()),
            Self::Series(series) => (1, series.id.as_str()),
        }
    }

    fn matches(&self, needle: &str) -> bool {
        if needle.is_empty() {
            return true;
        }
        let contains = |value: &str| value.to_lowercase().contains(needle);
        match self {
            Self::Experiment(experiment) => {
                contains(experiment.id.as_str())
                    || contains(&experiment.source_identity)
                    || contains(&experiment.display_name)
                    || experiment.sample.as_deref().is_some_and(contains)
                    || experiment.instrument.as_deref().is_some_and(contains)
                    || experiment.operator.as_deref().is_some_and(contains)
                    || experiment.comment.as_deref().is_some_and(contains)
                    || experiment.tags.iter().any(|tag| contains(tag))
            }
            Self::Series(series) => {
                contains(series.id.as_str())
                    || contains(&series.display_name)
                    || series.description.as_deref().is_some_and(contains)
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogPage<T> {
    pub items: Vec<T>,
    pub next_cursor: Option<String>,
}

/// Wire metadata for one file. Local paths are deliberately excluded.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogTransferArtifact {
    pub id: CatalogId,
    pub purpose: CatalogArtifactPurpose,
    pub format: String,
    pub file_name: String,
    pub size_bytes: u64,
    pub sha256: String,
}

/// Immutable card/publication snapshot plus the exact files referenced by it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CatalogTransferManifest {
    pub wire_schema_version: u32,
    pub publication: CatalogPublication,
    pub cards: Vec<CatalogSearchEntry>,
    pub artifacts: Vec<CatalogTransferArtifact>,
}

impl CatalogTransferManifest {
    pub fn validate(&self) -> Result<(), CatalogTransferValidationError> {
        if self.wire_schema_version != CATALOG_WIRE_SCHEMA_VERSION {
            return Err(CatalogTransferValidationError::UnsupportedSchemaVersion(
                self.wire_schema_version,
            ));
        }
        self.publication
            .validate()
            .map_err(CatalogTransferValidationError::InvalidPublication)?;

        let mut card_ids = std::collections::HashSet::with_capacity(self.cards.len());
        for card in &self.cards {
            let object_ref = card.object_ref();
            if !card_ids.insert((object_ref.kind, object_ref.id.clone())) {
                return Err(CatalogTransferValidationError::DuplicateCard(
                    object_ref.id.as_str().to_owned(),
                ));
            }
            match card {
                CatalogSearchEntry::Experiment(experiment) => experiment
                    .validate()
                    .map_err(CatalogTransferValidationError::InvalidCard)?,
                CatalogSearchEntry::Series(series) if series.display_name.trim().is_empty() => {
                    return Err(CatalogTransferValidationError::InvalidCard(
                        CatalogValidationError::EmptyDisplayName,
                    ));
                }
                CatalogSearchEntry::Series(_) => {}
            }
        }
        if !card_ids.contains(&(
            self.publication.object_kind,
            self.publication.object_id.clone(),
        )) {
            return Err(CatalogTransferValidationError::MissingPublicationTarget);
        }
        match &self.publication.snapshot {
            Some(super::CatalogPublicationSnapshot::Experiment(snapshot)) => {
                if !self.cards.iter().any(
                    |card| matches!(card, CatalogSearchEntry::Experiment(card) if card == snapshot),
                ) {
                    return Err(CatalogTransferValidationError::CardSnapshotMismatch);
                }
            }
            Some(super::CatalogPublicationSnapshot::Series {
                series,
                experiments,
            }) => {
                if !self
                    .cards
                    .iter()
                    .any(|card| matches!(card, CatalogSearchEntry::Series(card) if card == series))
                    || experiments.iter().any(|snapshot| {
                        !self.cards.iter().any(|card| {
                        matches!(card, CatalogSearchEntry::Experiment(card) if card == snapshot)
                    })
                    })
                {
                    return Err(CatalogTransferValidationError::CardSnapshotMismatch);
                }
            }
            None => return Err(CatalogTransferValidationError::MissingImmutableSnapshot),
        }
        if self.publication.object_kind == CatalogObjectKind::Series {
            for member in &self.publication.series_members {
                if !card_ids
                    .contains(&(CatalogObjectKind::Experiment, member.experiment_id.clone()))
                {
                    return Err(CatalogTransferValidationError::MissingSeriesMemberCard(
                        member.experiment_id.as_str().to_owned(),
                    ));
                }
            }
        }

        let mut artifact_ids = std::collections::HashSet::with_capacity(self.artifacts.len());
        let mut file_names = std::collections::HashSet::with_capacity(self.artifacts.len());
        for artifact in &self.artifacts {
            if !artifact_ids.insert(artifact.id.clone()) {
                return Err(CatalogTransferValidationError::DuplicateArtifact(
                    artifact.id.as_str().to_owned(),
                ));
            }
            if artifact.file_name.trim().is_empty()
                || artifact.file_name.contains('/')
                || artifact.file_name.contains('\\')
                || artifact.file_name.contains(':')
                || artifact.file_name == "."
                || artifact.file_name == ".."
            {
                return Err(CatalogTransferValidationError::UnsafeFileName(
                    artifact.file_name.clone(),
                ));
            }
            if !file_names.insert(artifact.file_name.to_lowercase())
                || artifact
                    .file_name
                    .eq_ignore_ascii_case("catalog-transfer.json")
            {
                return Err(CatalogTransferValidationError::DuplicateFileName(
                    artifact.file_name.clone(),
                ));
            }
            if artifact.format.trim().is_empty()
                || artifact.sha256.len() != 64
                || !artifact.sha256.bytes().all(|byte| byte.is_ascii_hexdigit())
            {
                return Err(CatalogTransferValidationError::InvalidArtifactMetadata(
                    artifact.id.as_str().to_owned(),
                ));
            }
        }
        let publication_artifact_ids = self
            .publication
            .artifact_ids
            .iter()
            .cloned()
            .collect::<std::collections::HashSet<_>>();
        if artifact_ids != publication_artifact_ids {
            return Err(CatalogTransferValidationError::ArtifactSetMismatch);
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum CatalogTransferValidationError {
    #[error("wire schema version {0} is not supported")]
    UnsupportedSchemaVersion(u32),
    #[error("publication is invalid: {0}")]
    InvalidPublication(CatalogValidationError),
    #[error("card is invalid: {0}")]
    InvalidCard(CatalogValidationError),
    #[error("transfer is missing the publication target card")]
    MissingPublicationTarget,
    #[error("publication has no immutable card snapshot")]
    MissingImmutableSnapshot,
    #[error("transfer card metadata does not match the immutable publication snapshot")]
    CardSnapshotMismatch,
    #[error("transfer is missing series-member card '{0}'")]
    MissingSeriesMemberCard(String),
    #[error("transfer contains duplicate card '{0}'")]
    DuplicateCard(String),
    #[error("transfer contains duplicate artifact '{0}'")]
    DuplicateArtifact(String),
    #[error("artifact filename '{0}' must be a plain filename")]
    UnsafeFileName(String),
    #[error("transfer contains a duplicate or reserved filename '{0}'")]
    DuplicateFileName(String),
    #[error("artifact '{0}' has invalid format or SHA-256 metadata")]
    InvalidArtifactMetadata(String),
    #[error("publication artifact IDs do not match the transfer manifest")]
    ArtifactSetMismatch,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogUploadTicket {
    pub upload_id: String,
    pub publication_id: CatalogId,
    pub missing_artifacts: Vec<CatalogId>,
    pub next_offsets: HashMap<CatalogId, u64>,
    pub already_committed: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogTransferReceipt {
    pub publication_id: CatalogId,
    pub artifact_count: usize,
    pub total_bytes: u64,
    pub already_committed: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogFileChunk {
    pub offset: u64,
    pub bytes: Vec<u8>,
    pub is_last: bool,
}

#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum CatalogClientError {
    #[error("catalog service is unavailable")]
    Unavailable,
    #[error("catalog client state was poisoned by a previous panic")]
    StatePoisoned,
    #[error("page size {requested} is invalid; expected a value from 1 to {maximum}")]
    InvalidPageSize { requested: usize, maximum: usize },
    #[error("invalid or expired catalog continuation token")]
    InvalidCursor,
    #[error("catalog record is invalid: {0}")]
    InvalidRecord(CatalogValidationError),
    #[error("catalog object was not found")]
    NotFound,
    #[error("catalog record '{0}' already exists in the virtual service")]
    DuplicateRecord(String),
    #[error("catalog object conflicts with an existing remote record: {0}")]
    Conflict(String),
    #[error("transfer manifest is invalid: {0}")]
    InvalidTransfer(CatalogTransferValidationError),
    #[error("upload session was not found or is no longer active")]
    UploadNotFound,
    #[error("upload checksum state is missing for artifact '{0}'")]
    UploadChecksumStateMissing(String),
    #[error("artifact '{0}' is not part of this upload")]
    UnexpectedArtifact(String),
    #[error("chunk offset {actual} does not match the next expected byte {expected}")]
    InvalidChunkOffset { expected: u64, actual: u64 },
    #[error("chunk exceeds the service limit of {maximum} bytes")]
    ChunkTooLarge { maximum: usize },
    #[error("requested download chunk size must be from 1 to {maximum} bytes")]
    InvalidDownloadChunkSize { maximum: usize },
    #[error("artifact '{0}' ended at an unexpected size")]
    IncompleteArtifact(String),
    #[error("artifact '{0}' failed size or SHA-256 verification")]
    ArtifactIntegrity(String),
}

/// Transport-neutral remote API. Implementations should stream files in bounded chunks.
///
/// Implementations must not perform blocking network work on the egui render
/// thread. Call them from a worker until an async transport is introduced.
pub trait CatalogRemoteClient: Send + Sync {
    fn service_info(&self) -> Result<CatalogServiceInfo, CatalogClientError>;

    fn search(
        &self,
        request: &CatalogSearchRequest,
    ) -> Result<CatalogPage<CatalogSearchEntry>, CatalogClientError>;

    fn get_publication(&self, id: &CatalogId) -> Result<CatalogPublication, CatalogClientError>;

    fn list_publications(
        &self,
        target: &CatalogObjectRef,
    ) -> Result<Vec<CatalogPublication>, CatalogClientError>;

    fn search_publications(
        &self,
        request: &CatalogPublicationSearchRequest,
    ) -> Result<CatalogPage<CatalogPublication>, CatalogClientError>;

    fn begin_upload(
        &self,
        manifest: CatalogTransferManifest,
    ) -> Result<CatalogUploadTicket, CatalogClientError>;

    fn upload_chunk(
        &self,
        upload_id: &str,
        artifact_id: &CatalogId,
        offset: u64,
        bytes: &[u8],
        is_last: bool,
    ) -> Result<(), CatalogClientError>;

    fn commit_upload(&self, upload_id: &str) -> Result<CatalogTransferReceipt, CatalogClientError>;

    fn abort_upload(&self, upload_id: &str) -> Result<(), CatalogClientError>;

    fn get_transfer_manifest(
        &self,
        publication_id: &CatalogId,
    ) -> Result<CatalogTransferManifest, CatalogClientError>;

    fn download_chunk(
        &self,
        publication_id: &CatalogId,
        artifact_id: &CatalogId,
        offset: u64,
        max_bytes: usize,
    ) -> Result<CatalogFileChunk, CatalogClientError>;
}

fn cursor_fingerprint(request: &CatalogSearchRequest) -> u64 {
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    request.text.trim().to_lowercase().hash(&mut hasher);
    request.kind.hash(&mut hasher);
    request.page_size.hash(&mut hasher);
    hasher.finish()
}

#[derive(Default)]
struct VirtualCatalogData {
    experiments: HashMap<CatalogId, CatalogExperiment>,
    series: HashMap<CatalogId, CatalogSeries>,
    publications: HashMap<CatalogId, CatalogPublication>,
    artifacts: HashMap<CatalogId, CatalogArtifact>,
    bundles: HashMap<CatalogId, CatalogTransferManifest>,
    artifact_bytes: HashMap<CatalogId, Vec<u8>>,
    pending_uploads: HashMap<String, PendingRemoteUpload>,
}

#[derive(Clone)]
struct PendingRemoteUpload {
    manifest: CatalogTransferManifest,
    staged_artifacts: HashMap<CatalogId, Vec<u8>>,
    staged_hashers: HashMap<CatalogId, Sha256>,
    verified_artifacts: std::collections::HashSet<CatalogId>,
}

/// Explicit in-memory stand-in for exercising full remote transfer workflows.
/// It starts empty, stores uploaded test bytes in memory, and never touches the
/// SQLite catalog or local files.
#[derive(Clone)]
pub struct VirtualCatalogServer {
    info: CatalogServiceInfo,
    available: Arc<AtomicBool>,
    data: Arc<RwLock<VirtualCatalogData>>,
}

impl Default for VirtualCatalogServer {
    fn default() -> Self {
        Self::new("virtual-catalog", "Virtual catalog")
    }
}

impl VirtualCatalogServer {
    pub fn new(service_id: impl Into<String>, display_name: impl Into<String>) -> Self {
        Self {
            info: CatalogServiceInfo {
                service_id: service_id.into(),
                display_name: display_name.into(),
                read_only: false,
                wire_schema_version: CATALOG_WIRE_SCHEMA_VERSION,
                max_chunk_size: CATALOG_TRANSFER_CHUNK_SIZE,
            },
            available: Arc::new(AtomicBool::new(true)),
            data: Arc::new(RwLock::new(VirtualCatalogData::default())),
        }
    }

    /// Simulates an unavailable service so callers can exercise visible failure paths.
    pub fn set_available(&self, available: bool) {
        self.available.store(available, Ordering::Release);
    }

    pub fn insert_experiment(
        &self,
        experiment: CatalogExperiment,
    ) -> Result<(), CatalogClientError> {
        experiment
            .validate()
            .map_err(CatalogClientError::InvalidRecord)?;
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let id = experiment.id.clone();
        match data.experiments.entry(id.clone()) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(experiment);
            }
            std::collections::hash_map::Entry::Occupied(_) => {
                return Err(CatalogClientError::DuplicateRecord(id.as_str().to_owned()));
            }
        }
        Ok(())
    }

    pub fn insert_series(&self, series: CatalogSeries) -> Result<(), CatalogClientError> {
        if series.display_name.trim().is_empty() {
            return Err(CatalogClientError::InvalidRecord(
                CatalogValidationError::EmptyDisplayName,
            ));
        }
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let id = series.id.clone();
        match data.series.entry(id.clone()) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(series);
            }
            std::collections::hash_map::Entry::Occupied(_) => {
                return Err(CatalogClientError::DuplicateRecord(id.as_str().to_owned()));
            }
        }
        Ok(())
    }

    pub fn insert_publication(
        &self,
        publication: CatalogPublication,
    ) -> Result<(), CatalogClientError> {
        publication
            .validate()
            .map_err(CatalogClientError::InvalidRecord)?;
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let id = publication.id.clone();
        match data.publications.entry(id.clone()) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(publication);
            }
            std::collections::hash_map::Entry::Occupied(_) => {
                return Err(CatalogClientError::DuplicateRecord(id.as_str().to_owned()));
            }
        }
        Ok(())
    }

    fn ensure_available(&self) -> Result<(), CatalogClientError> {
        self.available
            .load(Ordering::Acquire)
            .then_some(())
            .ok_or(CatalogClientError::Unavailable)
    }
}

impl CatalogRemoteClient for VirtualCatalogServer {
    fn service_info(&self) -> Result<CatalogServiceInfo, CatalogClientError> {
        self.ensure_available()?;
        Ok(self.info.clone())
    }

    fn search(
        &self,
        request: &CatalogSearchRequest,
    ) -> Result<CatalogPage<CatalogSearchEntry>, CatalogClientError> {
        self.ensure_available()?;
        if request.page_size == 0 || request.page_size > MAX_PAGE_SIZE {
            return Err(CatalogClientError::InvalidPageSize {
                requested: request.page_size,
                maximum: MAX_PAGE_SIZE,
            });
        }
        let fingerprint = cursor_fingerprint(request);
        let offset = match request.cursor.as_deref() {
            None => 0,
            Some(cursor) => {
                let (cursor_fingerprint, offset) = cursor
                    .split_once(':')
                    .ok_or(CatalogClientError::InvalidCursor)?;
                let cursor_fingerprint = u64::from_str_radix(cursor_fingerprint, 16)
                    .map_err(|_| CatalogClientError::InvalidCursor)?;
                if cursor_fingerprint != fingerprint {
                    return Err(CatalogClientError::InvalidCursor);
                }
                offset
                    .parse::<usize>()
                    .map_err(|_| CatalogClientError::InvalidCursor)?
            }
        };
        let needle = request.text.trim().to_lowercase();
        let data = self
            .data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let mut entries = Vec::with_capacity(data.experiments.len() + data.series.len());
        if request.kind != Some(CatalogObjectKind::Series) {
            entries.extend(
                data.experiments
                    .values()
                    .cloned()
                    .map(CatalogSearchEntry::Experiment),
            );
        }
        if request.kind != Some(CatalogObjectKind::Experiment) {
            entries.extend(
                data.series
                    .values()
                    .cloned()
                    .map(CatalogSearchEntry::Series),
            );
        }
        entries.retain(|entry| entry.matches(&needle));
        entries.sort_by(|left, right| left.sort_key().cmp(&right.sort_key()));
        if offset > entries.len() {
            return Err(CatalogClientError::InvalidCursor);
        }
        let end = offset.saturating_add(request.page_size).min(entries.len());
        let next_cursor = (end < entries.len()).then(|| format!("{fingerprint:016x}:{end}"));
        Ok(CatalogPage {
            items: entries
                .into_iter()
                .skip(offset)
                .take(end - offset)
                .collect(),
            next_cursor,
        })
    }

    fn get_publication(&self, id: &CatalogId) -> Result<CatalogPublication, CatalogClientError> {
        self.ensure_available()?;
        self.data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?
            .publications
            .get(id)
            .cloned()
            .ok_or(CatalogClientError::NotFound)
    }

    fn list_publications(
        &self,
        target: &CatalogObjectRef,
    ) -> Result<Vec<CatalogPublication>, CatalogClientError> {
        self.ensure_available()?;
        let data = self
            .data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let mut publications = data
            .publications
            .values()
            .filter(|publication| {
                publication.object_kind == target.kind && publication.object_id == target.id
            })
            .cloned()
            .collect::<Vec<_>>();
        publications.sort_by(|left, right| {
            left.created_at_rfc3339
                .cmp(&right.created_at_rfc3339)
                .then_with(|| left.id.as_str().cmp(right.id.as_str()))
        });
        Ok(publications)
    }

    fn search_publications(
        &self,
        request: &CatalogPublicationSearchRequest,
    ) -> Result<CatalogPage<CatalogPublication>, CatalogClientError> {
        self.ensure_available()?;
        if request.page_size == 0 || request.page_size > MAX_PAGE_SIZE {
            return Err(CatalogClientError::InvalidPageSize {
                requested: request.page_size,
                maximum: MAX_PAGE_SIZE,
            });
        }
        let fingerprint_request = CatalogSearchRequest {
            text: request.text.clone(),
            kind: None,
            page_size: request.page_size,
            cursor: None,
        };
        let fingerprint = cursor_fingerprint(&fingerprint_request);
        let offset = match request.cursor.as_deref() {
            None => 0,
            Some(cursor) => {
                let (cursor_fingerprint, offset) = cursor
                    .split_once(':')
                    .ok_or(CatalogClientError::InvalidCursor)?;
                let cursor_fingerprint = u64::from_str_radix(cursor_fingerprint, 16)
                    .map_err(|_| CatalogClientError::InvalidCursor)?;
                if cursor_fingerprint != fingerprint {
                    return Err(CatalogClientError::InvalidCursor);
                }
                offset
                    .parse::<usize>()
                    .map_err(|_| CatalogClientError::InvalidCursor)?
            }
        };
        let needle = request.text.trim().to_lowercase();
        let data = self
            .data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let mut publications = data
            .publications
            .values()
            .filter(|publication| {
                needle.is_empty()
                    || publication
                        .object_id
                        .as_str()
                        .to_lowercase()
                        .contains(&needle)
                    || publication
                        .description
                        .as_deref()
                        .is_some_and(|text| text.to_lowercase().contains(&needle))
                    || publication
                        .author
                        .as_deref()
                        .is_some_and(|text| text.to_lowercase().contains(&needle))
            })
            .cloned()
            .collect::<Vec<_>>();
        publications.sort_by(|left, right| {
            right
                .created_at_rfc3339
                .cmp(&left.created_at_rfc3339)
                .then_with(|| right.id.as_str().cmp(left.id.as_str()))
        });
        if offset > publications.len() {
            return Err(CatalogClientError::InvalidCursor);
        }
        let end = offset
            .saturating_add(request.page_size)
            .min(publications.len());
        let next_cursor = (end < publications.len()).then(|| format!("{fingerprint:016x}:{end}"));
        Ok(CatalogPage {
            items: publications
                .into_iter()
                .skip(offset)
                .take(end - offset)
                .collect(),
            next_cursor,
        })
    }

    fn begin_upload(
        &self,
        manifest: CatalogTransferManifest,
    ) -> Result<CatalogUploadTicket, CatalogClientError> {
        self.ensure_available()?;
        manifest
            .validate()
            .map_err(CatalogClientError::InvalidTransfer)?;
        let publication_id = manifest.publication.id.clone();
        let upload_id = publication_id.as_str().to_owned();
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;

        if let Some(committed) = data.bundles.get(&publication_id) {
            if committed == &manifest {
                return Ok(CatalogUploadTicket {
                    upload_id,
                    publication_id,
                    missing_artifacts: Vec::new(),
                    next_offsets: HashMap::new(),
                    already_committed: true,
                });
            }
            return Err(CatalogClientError::Conflict(format!(
                "publication {} already exists with different content",
                publication_id
            )));
        }
        if data.publications.contains_key(&publication_id) {
            return Err(CatalogClientError::Conflict(format!(
                "publication {} already exists without a transfer manifest",
                publication_id
            )));
        }

        for card in &manifest.cards {
            let conflict = match card {
                CatalogSearchEntry::Experiment(experiment) => data
                    .experiments
                    .get(&experiment.id)
                    .is_some_and(|existing| existing != experiment),
                CatalogSearchEntry::Series(series) => data
                    .series
                    .get(&series.id)
                    .is_some_and(|existing| existing != series),
            };
            if conflict {
                return Err(CatalogClientError::Conflict(format!(
                    "card {} already exists with different metadata",
                    card.object_ref().id
                )));
            }
        }
        for artifact in &manifest.artifacts {
            if data
                .artifacts
                .get(&artifact.id)
                .is_some_and(|stored| !stored_artifact_matches(stored, artifact))
            {
                return Err(CatalogClientError::Conflict(format!(
                    "artifact {} already exists with different metadata",
                    artifact.id
                )));
            }
        }

        if let Some(pending) = data.pending_uploads.get(&upload_id) {
            if pending.manifest != manifest {
                return Err(CatalogClientError::Conflict(format!(
                    "upload {} is already active with a different manifest",
                    publication_id
                )));
            }
        } else {
            data.pending_uploads.insert(
                upload_id.clone(),
                PendingRemoteUpload {
                    manifest: manifest.clone(),
                    staged_artifacts: HashMap::new(),
                    staged_hashers: HashMap::new(),
                    verified_artifacts: std::collections::HashSet::new(),
                },
            );
        }

        let pending = data
            .pending_uploads
            .get(&upload_id)
            .ok_or(CatalogClientError::UploadNotFound)?;
        let missing_artifacts: Vec<CatalogId> = manifest
            .artifacts
            .iter()
            .filter(|artifact| {
                let already_stored = data.artifacts.get(&artifact.id).is_some_and(|stored| {
                    stored_artifact_matches(stored, artifact)
                        && data.artifact_bytes.contains_key(&artifact.id)
                });
                !already_stored && !pending.verified_artifacts.contains(&artifact.id)
            })
            .map(|artifact| artifact.id.clone())
            .collect();
        let next_offsets = missing_artifacts
            .iter()
            .map(|id| {
                let offset = pending
                    .staged_artifacts
                    .get(id)
                    .map_or(0, |staged| staged.len() as u64);
                (id.clone(), offset)
            })
            .collect();
        Ok(CatalogUploadTicket {
            upload_id,
            publication_id,
            missing_artifacts,
            next_offsets,
            already_committed: false,
        })
    }

    fn upload_chunk(
        &self,
        upload_id: &str,
        artifact_id: &CatalogId,
        offset: u64,
        bytes: &[u8],
        is_last: bool,
    ) -> Result<(), CatalogClientError> {
        self.ensure_available()?;
        if bytes.len() > CATALOG_TRANSFER_CHUNK_SIZE {
            return Err(CatalogClientError::ChunkTooLarge {
                maximum: CATALOG_TRANSFER_CHUNK_SIZE,
            });
        }
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let pending = data
            .pending_uploads
            .get_mut(upload_id)
            .ok_or(CatalogClientError::UploadNotFound)?;
        let artifact = pending
            .manifest
            .artifacts
            .iter()
            .find(|artifact| &artifact.id == artifact_id)
            .ok_or_else(|| CatalogClientError::UnexpectedArtifact(artifact_id.to_string()))?;
        if pending.verified_artifacts.contains(artifact_id) {
            return Err(CatalogClientError::Conflict(format!(
                "artifact {} is already complete in this upload",
                artifact.file_name
            )));
        }
        let expected_offset = pending
            .staged_artifacts
            .get(artifact_id)
            .map_or(0, |staged| staged.len() as u64);
        if offset != expected_offset {
            return Err(CatalogClientError::InvalidChunkOffset {
                expected: expected_offset,
                actual: offset,
            });
        }
        let next_size = expected_offset.saturating_add(bytes.len() as u64);
        if next_size > artifact.size_bytes
            || (is_last && next_size != artifact.size_bytes)
            || (!is_last && next_size == artifact.size_bytes)
        {
            return Err(CatalogClientError::IncompleteArtifact(
                artifact.file_name.clone(),
            ));
        }
        let staged = pending
            .staged_artifacts
            .entry(artifact_id.clone())
            .or_default();
        staged.extend_from_slice(bytes);
        pending
            .staged_hashers
            .entry(artifact_id.clone())
            .or_insert_with(Sha256::new)
            .update(bytes);
        if is_last {
            let hasher = pending.staged_hashers.get(artifact_id).ok_or_else(|| {
                CatalogClientError::UploadChecksumStateMissing(artifact.file_name.clone())
            })?;
            let actual_checksum = digest_hex(&hasher.clone().finalize());
            if !actual_checksum.eq_ignore_ascii_case(&artifact.sha256) {
                pending.staged_artifacts.remove(artifact_id);
                pending.staged_hashers.remove(artifact_id);
                return Err(CatalogClientError::ArtifactIntegrity(
                    artifact.file_name.clone(),
                ));
            }
            pending.verified_artifacts.insert(artifact_id.clone());
        }
        Ok(())
    }

    fn commit_upload(&self, upload_id: &str) -> Result<CatalogTransferReceipt, CatalogClientError> {
        self.ensure_available()?;
        let mut data = self
            .data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        if let Some(publication_id) = CatalogId::parse(upload_id.to_owned()).ok()
            && let Some(manifest) = data.bundles.get(&publication_id)
        {
            return Ok(receipt_for_manifest(manifest, true));
        }
        let pending = data
            .pending_uploads
            .get(upload_id)
            .ok_or(CatalogClientError::UploadNotFound)?;
        for artifact in &pending.manifest.artifacts {
            let stored_matches = data.artifacts.get(&artifact.id).is_some_and(|stored| {
                stored_artifact_matches(stored, artifact)
                    && data.artifact_bytes.contains_key(&artifact.id)
            });
            let staged = pending.staged_artifacts.get(&artifact.id);
            if !stored_matches && !pending.verified_artifacts.contains(&artifact.id) {
                return Err(CatalogClientError::IncompleteArtifact(
                    artifact.file_name.clone(),
                ));
            }
            if !stored_matches
                && staged.is_none_or(|bytes| bytes.len() as u64 != artifact.size_bytes)
            {
                return Err(CatalogClientError::IncompleteArtifact(
                    artifact.file_name.clone(),
                ));
            }
        }

        for card in &pending.manifest.cards {
            match card {
                CatalogSearchEntry::Experiment(experiment) => {
                    if let Some(existing) = data.experiments.get(&experiment.id)
                        && existing != experiment
                    {
                        return Err(CatalogClientError::Conflict(format!(
                            "experiment card {} already exists with different metadata",
                            experiment.id
                        )));
                    }
                }
                CatalogSearchEntry::Series(series) => {
                    if let Some(existing) = data.series.get(&series.id)
                        && existing != series
                    {
                        return Err(CatalogClientError::Conflict(format!(
                            "series card {} already exists with different metadata",
                            series.id
                        )));
                    }
                }
            }
        }
        for artifact in &pending.manifest.artifacts {
            if let Some(existing) = data.artifacts.get(&artifact.id)
                && !stored_artifact_matches(existing, artifact)
            {
                return Err(CatalogClientError::Conflict(format!(
                    "artifact {} already exists with different metadata",
                    artifact.id
                )));
            }
        }
        if data
            .publications
            .contains_key(&pending.manifest.publication.id)
        {
            return Err(CatalogClientError::Conflict(format!(
                "publication {} was created while upload was in progress",
                pending.manifest.publication.id
            )));
        }

        let pending = data
            .pending_uploads
            .remove(upload_id)
            .ok_or(CatalogClientError::UploadNotFound)?;
        for (artifact_id, bytes) in pending.staged_artifacts {
            data.artifact_bytes.entry(artifact_id).or_insert(bytes);
        }
        for card in &pending.manifest.cards {
            match card {
                CatalogSearchEntry::Experiment(experiment) => {
                    data.experiments
                        .entry(experiment.id.clone())
                        .or_insert_with(|| experiment.clone());
                }
                CatalogSearchEntry::Series(series) => {
                    data.series
                        .entry(series.id.clone())
                        .or_insert_with(|| series.clone());
                }
            }
        }
        for artifact in &pending.manifest.artifacts {
            data.artifacts
                .entry(artifact.id.clone())
                .or_insert_with(|| CatalogArtifact {
                    id: artifact.id.clone(),
                    purpose: artifact.purpose.clone(),
                    format: artifact.format.clone(),
                    file_name: artifact.file_name.clone(),
                    size_bytes: artifact.size_bytes,
                    sha256: artifact.sha256.to_ascii_lowercase(),
                    locations: vec![ArtifactLocation::Server {
                        storage_key: format!("blobs/{}/{}", artifact.sha256, artifact.file_name),
                    }],
                });
        }
        let publication = pending.manifest.publication.clone();
        data.publications
            .insert(publication.id.clone(), publication.clone());
        data.bundles
            .insert(publication.id.clone(), pending.manifest.clone());
        Ok(receipt_for_manifest(&pending.manifest, false))
    }

    fn abort_upload(&self, upload_id: &str) -> Result<(), CatalogClientError> {
        self.ensure_available()?;
        self.data
            .write()
            .map_err(|_| CatalogClientError::StatePoisoned)?
            .pending_uploads
            .remove(upload_id);
        Ok(())
    }

    fn get_transfer_manifest(
        &self,
        publication_id: &CatalogId,
    ) -> Result<CatalogTransferManifest, CatalogClientError> {
        self.ensure_available()?;
        self.data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?
            .bundles
            .get(publication_id)
            .cloned()
            .ok_or(CatalogClientError::NotFound)
    }

    fn download_chunk(
        &self,
        publication_id: &CatalogId,
        artifact_id: &CatalogId,
        offset: u64,
        max_bytes: usize,
    ) -> Result<CatalogFileChunk, CatalogClientError> {
        self.ensure_available()?;
        if max_bytes == 0 || max_bytes > CATALOG_TRANSFER_CHUNK_SIZE {
            return Err(CatalogClientError::InvalidDownloadChunkSize {
                maximum: CATALOG_TRANSFER_CHUNK_SIZE,
            });
        }
        let data = self
            .data
            .read()
            .map_err(|_| CatalogClientError::StatePoisoned)?;
        let manifest = data
            .bundles
            .get(publication_id)
            .ok_or(CatalogClientError::NotFound)?;
        let artifact = manifest
            .artifacts
            .iter()
            .find(|artifact| &artifact.id == artifact_id)
            .ok_or_else(|| CatalogClientError::UnexpectedArtifact(artifact_id.to_string()))?;
        let bytes = data
            .artifact_bytes
            .get(artifact_id)
            .ok_or_else(|| CatalogClientError::UnexpectedArtifact(artifact_id.to_string()))?;
        if bytes.len() as u64 != artifact.size_bytes {
            return Err(CatalogClientError::ArtifactIntegrity(
                artifact.file_name.clone(),
            ));
        }
        let start = usize::try_from(offset).map_err(|_| CatalogClientError::InvalidCursor)?;
        if start > bytes.len() {
            return Err(CatalogClientError::InvalidCursor);
        }
        let end = start.saturating_add(max_bytes).min(bytes.len());
        Ok(CatalogFileChunk {
            offset,
            bytes: bytes[start..end].to_vec(),
            is_last: end == bytes.len(),
        })
    }
}

#[cfg(test)]
fn sha256_hex(bytes: &[u8]) -> String {
    digest_hex(&Sha256::digest(bytes))
}

fn digest_hex(digest: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut encoded = String::with_capacity(digest.len() * 2);
    for byte in digest {
        encoded.push(HEX[(byte >> 4) as usize] as char);
        encoded.push(HEX[(byte & 0x0f) as usize] as char);
    }
    encoded
}

fn stored_artifact_matches(stored: &CatalogArtifact, transfer: &CatalogTransferArtifact) -> bool {
    stored.id == transfer.id
        && stored.purpose == transfer.purpose
        && stored.format == transfer.format
        && stored.file_name == transfer.file_name
        && stored.size_bytes == transfer.size_bytes
        && stored.sha256.eq_ignore_ascii_case(&transfer.sha256)
}

fn receipt_for_manifest(
    manifest: &CatalogTransferManifest,
    already_committed: bool,
) -> CatalogTransferReceipt {
    CatalogTransferReceipt {
        publication_id: manifest.publication.id.clone(),
        artifact_count: manifest.artifacts.len(),
        total_bytes: manifest
            .artifacts
            .iter()
            .map(|artifact| artifact.size_bytes)
            .fold(0_u64, u64::saturating_add),
        already_committed,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Kinetics::experimental_kinetics::catalog::{CatalogPublicationSnapshot, SourceKind};

    fn experiment(name: &str) -> CatalogExperiment {
        let id = CatalogId::new();
        CatalogExperiment {
            id: id.clone(),
            source_identity: id.as_str().to_owned(),
            display_name: name.to_owned(),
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
        }
    }

    fn publication(experiment: &CatalogExperiment, timestamp: &str) -> CatalogPublication {
        CatalogPublication {
            id: CatalogId::new(),
            object_kind: CatalogObjectKind::Experiment,
            object_id: experiment.id.clone(),
            parent_publication_id: None,
            created_at_rfc3339: timestamp.to_owned(),
            author: None,
            description: None,
            series_members: Vec::new(),
            artifact_ids: Vec::new(),
            snapshot: Some(CatalogPublicationSnapshot::Experiment(experiment.clone())),
            typed_documents: Vec::new(),
        }
    }

    fn transfer_manifest(bytes: &[u8]) -> CatalogTransferManifest {
        let experiment = experiment("transfer test");
        let artifact_id = CatalogId::new();
        let artifact = CatalogTransferArtifact {
            id: artifact_id.clone(),
            purpose: CatalogArtifactPurpose::TypedKiTheDocument,
            format: "csv".into(),
            file_name: "typed.csv".into(),
            size_bytes: bytes.len() as u64,
            sha256: sha256_hex(bytes),
        };
        let mut publication = publication(&experiment, "2026-01-03T10:00:00Z");
        publication.artifact_ids.push(artifact_id);
        CatalogTransferManifest {
            wire_schema_version: CATALOG_WIRE_SCHEMA_VERSION,
            publication,
            cards: vec![CatalogSearchEntry::Experiment(experiment)],
            artifacts: vec![artifact],
        }
    }

    #[test]
    fn virtual_search_is_case_insensitive_filtered_and_paginated() {
        let server = VirtualCatalogServer::default();
        let first = experiment("Alpha run");
        let second = experiment("Beta run");
        server.insert_experiment(first.clone()).unwrap();
        server.insert_experiment(second).unwrap();
        server
            .insert_series(CatalogSeries {
                id: CatalogId::new(),
                display_name: "Alpha series".into(),
                description: None,
            })
            .unwrap();

        let request = CatalogSearchRequest {
            text: "ALPHA".into(),
            kind: Some(CatalogObjectKind::Experiment),
            page_size: 1,
            cursor: None,
        };
        let page = server.search(&request).unwrap();
        assert_eq!(page.items, vec![CatalogSearchEntry::Experiment(first)]);
        assert!(page.next_cursor.is_none());

        let first_page = server
            .search(&CatalogSearchRequest {
                text: String::new(),
                kind: None,
                page_size: 1,
                cursor: None,
            })
            .unwrap();
        let cursor = first_page.next_cursor.clone().unwrap();
        let second_page = server
            .search(&CatalogSearchRequest {
                text: String::new(),
                kind: None,
                page_size: 1,
                cursor: Some(cursor.clone()),
            })
            .unwrap();
        assert_eq!(first_page.items.len() + second_page.items.len(), 2);
        assert!(second_page.next_cursor.is_some());
        assert_eq!(
            server.search(&CatalogSearchRequest {
                text: "changed query".into(),
                page_size: 1,
                cursor: first_page.next_cursor,
                ..CatalogSearchRequest::default()
            }),
            Err(CatalogClientError::InvalidCursor)
        );
    }

    #[test]
    fn virtual_client_reads_publications_by_target_in_deterministic_order() {
        let server = VirtualCatalogServer::default();
        let experiment = experiment("sample");
        let first = publication(&experiment, "2026-01-01T10:00:00Z");
        let second = publication(&experiment, "2026-01-02T10:00:00Z");
        server.insert_publication(second.clone()).unwrap();
        server.insert_publication(first.clone()).unwrap();

        let target = CatalogObjectRef {
            kind: CatalogObjectKind::Experiment,
            id: experiment.id,
        };
        assert_eq!(
            server.list_publications(&target).unwrap(),
            vec![first, second]
        );
        assert_eq!(
            server.get_publication(&target.id),
            Err(CatalogClientError::NotFound)
        );
    }

    #[test]
    fn virtual_client_reports_unavailable_service_and_invalid_paging() {
        let server = VirtualCatalogServer::default();
        let client: &dyn CatalogRemoteClient = &server;
        assert_eq!(
            client.search(&CatalogSearchRequest {
                page_size: 0,
                ..CatalogSearchRequest::default()
            }),
            Err(CatalogClientError::InvalidPageSize {
                requested: 0,
                maximum: MAX_PAGE_SIZE
            })
        );
        assert_eq!(
            client.search(&CatalogSearchRequest {
                cursor: Some("not-a-cursor".into()),
                ..CatalogSearchRequest::default()
            }),
            Err(CatalogClientError::InvalidCursor)
        );
        server.set_available(false);
        assert_eq!(client.service_info(), Err(CatalogClientError::Unavailable));
        assert_eq!(
            client.search(&CatalogSearchRequest::default()),
            Err(CatalogClientError::Unavailable)
        );
    }

    #[test]
    fn virtual_client_rejects_invalid_seed_records() {
        let server = VirtualCatalogServer::default();
        let mut experiment = experiment(" ");
        assert_eq!(
            server.insert_experiment(experiment.clone()),
            Err(CatalogClientError::InvalidRecord(
                CatalogValidationError::EmptyDisplayName
            ))
        );
        experiment.display_name = "valid".into();
        server.insert_experiment(experiment.clone()).unwrap();
        let mut duplicate = experiment.clone();
        duplicate.display_name = "replacement must not be stored".into();
        assert_eq!(
            server.insert_experiment(duplicate),
            Err(CatalogClientError::DuplicateRecord(
                experiment.id.as_str().to_owned()
            ))
        );
        let stored = server
            .search(&CatalogSearchRequest {
                kind: Some(CatalogObjectKind::Experiment),
                ..CatalogSearchRequest::default()
            })
            .unwrap();
        assert_eq!(
            stored.items,
            vec![CatalogSearchEntry::Experiment(experiment)]
        );
        assert!(!server.service_info().unwrap().read_only);
        assert_eq!(
            server.service_info().unwrap().wire_schema_version,
            CATALOG_WIRE_SCHEMA_VERSION
        );
    }

    #[test]
    fn transfer_is_chunked_verified_and_visible_only_after_atomic_commit() {
        let server = VirtualCatalogServer::default();
        let client: &dyn CatalogRemoteClient = &server;
        let bytes = b"typed scientific data";
        let manifest = transfer_manifest(bytes);
        let publication_id = manifest.publication.id.clone();
        let artifact_id = manifest.artifacts[0].id.clone();
        let ticket = client.begin_upload(manifest.clone()).unwrap();
        assert_eq!(ticket.next_offsets[&artifact_id], 0);

        let split = 7;
        client
            .upload_chunk(&ticket.upload_id, &artifact_id, 0, &bytes[..split], false)
            .unwrap();
        assert!(
            client
                .list_publications(&CatalogObjectRef {
                    kind: CatalogObjectKind::Experiment,
                    id: manifest.publication.object_id.clone(),
                })
                .unwrap()
                .is_empty()
        );

        let resumed = client.begin_upload(manifest.clone()).unwrap();
        assert_eq!(resumed.next_offsets[&artifact_id], split as u64);
        assert_eq!(resumed.missing_artifacts, vec![artifact_id.clone()]);
        client
            .upload_chunk(
                &resumed.upload_id,
                &artifact_id,
                split as u64,
                &bytes[split..],
                true,
            )
            .unwrap();
        let receipt = client.commit_upload(&ticket.upload_id).unwrap();
        assert_eq!(receipt.publication_id, publication_id);
        assert_eq!(receipt.artifact_count, 1);
        assert_eq!(receipt.total_bytes, bytes.len() as u64);
        assert!(!receipt.already_committed);

        let retry = client.begin_upload(manifest).unwrap();
        assert!(retry.already_committed);
        assert!(
            client
                .commit_upload(&retry.upload_id)
                .unwrap()
                .already_committed
        );

        let remote_manifest = client.get_transfer_manifest(&publication_id).unwrap();
        remote_manifest.validate().unwrap();
        let first = client
            .download_chunk(&publication_id, &artifact_id, 0, 8)
            .unwrap();
        let second = client
            .download_chunk(
                &publication_id,
                &artifact_id,
                first.bytes.len() as u64,
                CATALOG_TRANSFER_CHUNK_SIZE,
            )
            .unwrap();
        assert!(!first.is_last);
        assert!(second.is_last);
        assert_eq!([first.bytes, second.bytes].concat(), bytes);
    }

    #[test]
    fn failed_chunk_checksum_and_manifest_validation_do_not_publish_partial_data() {
        let server = VirtualCatalogServer::default();
        let client: &dyn CatalogRemoteClient = &server;
        let expected = b"trusted bytes";
        let wrong = b"tampered data";
        let manifest = transfer_manifest(expected);
        let publication_id = manifest.publication.id.clone();
        let artifact_id = manifest.artifacts[0].id.clone();
        let ticket = client.begin_upload(manifest.clone()).unwrap();
        assert!(matches!(
            client.upload_chunk(&ticket.upload_id, &artifact_id, 0, wrong, true),
            Err(CatalogClientError::ArtifactIntegrity(_))
        ));
        assert!(
            client
                .list_publications(&CatalogObjectRef {
                    kind: CatalogObjectKind::Experiment,
                    id: manifest.publication.object_id.clone(),
                })
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            client.commit_upload(&ticket.upload_id),
            Err(CatalogClientError::IncompleteArtifact("typed.csv".into()))
        );

        let mut unsafe_manifest = manifest;
        unsafe_manifest.artifacts[0].file_name = "../typed.csv".into();
        assert!(matches!(
            client.begin_upload(unsafe_manifest),
            Err(CatalogClientError::InvalidTransfer(
                CatalogTransferValidationError::UnsafeFileName(_)
            ))
        ));
        assert_eq!(
            client.get_transfer_manifest(&publication_id),
            Err(CatalogClientError::NotFound)
        );
    }

    #[test]
    fn transfer_conflicts_never_replace_existing_cards_or_publications() {
        let server = VirtualCatalogServer::default();
        let manifest = transfer_manifest(b"verified");
        let mut conflicting_card = match &manifest.cards[0] {
            CatalogSearchEntry::Experiment(experiment) => experiment.clone(),
            CatalogSearchEntry::Series(_) => unreachable!(),
        };
        conflicting_card.display_name = "independent remote card".into();
        server.insert_experiment(conflicting_card.clone()).unwrap();
        assert!(matches!(
            server.begin_upload(manifest.clone()),
            Err(CatalogClientError::Conflict(_))
        ));

        let original_card = match &manifest.cards[0] {
            CatalogSearchEntry::Experiment(experiment) => experiment.clone(),
            CatalogSearchEntry::Series(_) => unreachable!(),
        };
        server.insert_experiment(original_card).unwrap_err();
        let target_id = manifest.publication.object_id.clone();
        let mut preexisting_publication = manifest.publication.clone();
        preexisting_publication.description = Some("already registered".into());
        server.insert_publication(preexisting_publication).unwrap();
        assert!(matches!(
            server.begin_upload(manifest),
            Err(CatalogClientError::Conflict(_))
        ));
        assert_eq!(
            server
                .search(&CatalogSearchRequest {
                    kind: Some(CatalogObjectKind::Experiment),
                    ..CatalogSearchRequest::default()
                })
                .unwrap()
                .items,
            vec![CatalogSearchEntry::Experiment(conflicting_card)]
        );
        assert_eq!(
            server
                .list_publications(&CatalogObjectRef {
                    kind: CatalogObjectKind::Experiment,
                    id: target_id,
                })
                .unwrap()
                .len(),
            1
        );
    }
}
