use thiserror::Error;

#[derive(Debug, Error)]
#[non_exhaustive]
pub enum VFVChemError {
    #[error(transparent)]
    Io(#[from] std::io::Error),

    #[error("Group is already converted")]
    AlreadyConverted {},

    #[error("Group is not converted")]
    NotConverted {},

    #[error("No regions are staged for conversion")]
    NoRegions {},

    #[error("Region id {rid} is already staged")]
    RegionAlreadyStaged { rid: usize },

    #[error("Invalid region id {rid}")]
    InvalidRegion { rid: usize },

    #[error("Ambiguous topology while assembling shells")]
    AmbiguousTopology {},

    #[error("Boolean operation produced no region")]
    EmptyResult {},

    #[error("Boolean operation produced {count} regions; expected 1")]
    MultipleRegions { count: usize },

    #[error("Face triangulation failed")]
    TriangulationFailed {},

    #[error("Degenerate polygon in OBJ export")]
    DegeneratePolygon {},

    #[error("Invalid box bounds")]
    InvalidBox {},

    #[error("Invalid cylinder parameters")]
    InvalidCylinder {},

    #[error("Invalid extrusion parameters")]
    InvalidExtrude {},

    #[error("Name \"{name}\" already exists and is not overwritten")]
    NameConflict { name: String },

    #[error("Name \"{name}\" does not exist")]
    NameMissing { name: String },
}
