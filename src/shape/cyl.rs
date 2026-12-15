use crate::base::prelude::*;
use crate::shape::extrude::{extrude_prism, Axis};
use std::f64::consts::PI;

// create cylinder as extruded regular n-gon
pub fn new_cyl(
    origin: (f64, f64, f64),
    radius: f64,
    length: f64,
    axis: Axis,
    n_seg: usize,
) -> Result<FacePatchList, VFVChemError> {
    // input checking
    if ![origin.0, origin.1, origin.2, radius, length].iter().all(|v| v.is_finite())
        || radius <= 0.0 || length <= 0.0 || n_seg < 3
    {
        return Err(VFVChemError::InvalidCylinder {});
    }

    // sample regular n-gon in (u, v)
    let mut ring_uv = Vec::with_capacity(n_seg);
    for i in 0..n_seg {
        let ang = 2.0 * PI * (i as f64) / (n_seg as f64);
        ring_uv.push((radius * ang.cos(), radius * ang.sin()));
    }

    Ok(extrude_prism(origin, &ring_uv, length, axis, true))
}
