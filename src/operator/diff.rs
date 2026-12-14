use crate::base::prelude::*;
use crate::operator::core::{boolean_op, OpKind};

pub fn diff(geom: &mut Geometry, sid0: usize, sid1: usize) -> Result<usize, VFVChemError> {
    // outline:
    // corefine faces at intersections
    // classify with difference truth table
    // assemble shells into one solid
    boolean_op(geom, sid0, sid1, OpKind::Diff)
}
