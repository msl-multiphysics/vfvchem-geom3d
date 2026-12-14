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

    #[error("No solids are staged for conversion")]
    NoSolids {},

    #[error("Solid id {sid} is already staged")]
    SolidAlreadyStaged { sid: usize },

    #[error("Invalid solid id {sid}")]
    InvalidSolid { sid: usize },

    #[error("Ambiguous topology while assembling shells")]
    AmbiguousTopology {},

    #[error("Boolean operation produced no solid")]
    EmptyResult {},

    #[error("Boolean operation produced {count} solids; expected 1")]
    MultipleSolids { count: usize },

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
