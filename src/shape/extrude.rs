use crate::base::prelude::*;

pub enum Axis {
    XAxis,
    YAxis,
    ZAxis,
}

// create right prism by extruding a 2D ring in the plane orthogonal to axis
pub fn new_extrude(
    origin: (f64, f64, f64),
    ring_uv: Vec<(f64, f64)>,
    length: f64,
    axis: Axis,
) -> Result<FacePatchList, VFVChemError> {
    // input checking
    if ![origin.0, origin.1, origin.2, length].iter().all(|v| v.is_finite())
        || length <= 0.0
        || ring_uv.len() < 3
        || !ring_uv.iter().all(|(u, v)| u.is_finite() && v.is_finite())
    {
        return Err(VFVChemError::InvalidExtrude {});
    }

    Ok(extrude_prism(origin, &ring_uv, length, axis, false))
}

pub(crate) fn axis_frame(axis: Axis) -> ((f64, f64, f64), (f64, f64, f64), (f64, f64, f64)) {
    // (ax, u, v)
    match axis {
        Axis::XAxis => ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
        Axis::YAxis => ((0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)),
        Axis::ZAxis => ((0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
    }
}

pub(crate) fn extrude_prism(
    origin: (f64, f64, f64),
    ring_uv: &[(f64, f64)],
    length: f64,
    axis: Axis,
    merge_walls: bool,
) -> FacePatchList {
    let n = ring_uv.len();
    let (ax, u, v) = axis_frame(axis);

    // bottom ring from (u, v) coords
    let mut bottom = Vec::with_capacity(n);
    for &(cu, cv) in ring_uv.iter() {
        bottom.push((
            origin.0 + cu * u.0 + cv * v.0,
            origin.1 + cu * u.1 + cv * v.1,
            origin.2 + cu * u.2 + cv * v.2,
        ));
    }

    // top ring
    let mut top = Vec::with_capacity(n);
    for p in bottom.iter() {
        top.push((
            p.0 + length * ax.0,
            p.1 + length * ax.1,
            p.2 + length * ax.2,
        ));
    }

    let mut faces = Vec::with_capacity(if merge_walls { 3 } else { n + 2 });

    // bottom cap: reverse ring so outward is -axis
    let mut bot_face = Vec::with_capacity(n);
    bot_face.push(bottom[0]);
    for i in (1..n).rev() {
        bot_face.push(bottom[i]);
    }
    faces.push(vec![bot_face]);

    // top cap: same angular order so outward is +axis
    faces.push(vec![top.clone()]);

    // wall quads
    if merge_walls {
        // one patch for all side rectangles
        let mut walls = Vec::with_capacity(n);
        for i in 0..n {
            let j = (i + 1) % n;
            walls.push(vec![bottom[i], bottom[j], top[j], top[i]]);
        }
        faces.push(walls);
    } else {
        // one patch per side
        for i in 0..n {
            let j = (i + 1) % n;
            faces.push(vec![vec![bottom[i], bottom[j], top[j], top[i]]]);
        }
    }

    faces
}
