use crate::base::prelude::*;

// create axis-aligned box with one patch per face
pub fn new_box(
    x0: f64, y0: f64, z0: f64,
    x1: f64, y1: f64, z1: f64,
) -> Result<FacePatchList, VFVChemError> {
    // input checking
    if ![x0, y0, z0, x1, y1, z1].iter().all(|v| v.is_finite())
        || x0 >= x1 || y0 >= y1 || z0 >= z1
    {
        return Err(VFVChemError::InvalidBox {});
    }

    // eight corners
    let v = [
        (x0, y0, z0), // 0
        (x1, y0, z0), // 1
        (x1, y1, z0), // 2
        (x0, y1, z0), // 3
        (x0, y0, z1), // 4
        (x1, y0, z1), // 5
        (x1, y1, z1), // 6
        (x0, y1, z1), // 7
    ];

    // six outward quads: -x +x -y +y -z +z
    // one patch per face
    let faces = vec![
        vec![vec![v[0], v[4], v[7], v[3]]], // -x
        vec![vec![v[1], v[2], v[6], v[5]]], // +x
        vec![vec![v[0], v[1], v[5], v[4]]], // -y
        vec![vec![v[3], v[7], v[6], v[2]]], // +y
        vec![vec![v[0], v[3], v[2], v[1]]], // -z
        vec![vec![v[4], v[5], v[6], v[7]]], // +z
    ];

    Ok(faces)
}
