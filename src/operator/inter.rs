use crate::base::prelude::*;
use crate::operator::core::{boolean_op, OpKind};

pub fn inter(geom: &mut Geometry, rid0: usize, rid1: usize) -> Result<usize, VFVChemError> {
    // outline:
    // corefine faces at intersections
    // classify with intersection truth table
    // assemble shells into one region
    boolean_op(geom, rid0, rid1, OpKind::Inter)
}
