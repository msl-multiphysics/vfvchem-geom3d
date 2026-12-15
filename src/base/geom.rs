use crate::base::prelude::*;
use crate::operator::prelude::*;
use crate::shape::prelude::*;
use std::collections::HashMap;

const RESOLUTION: f64 = 1.0e-9;
pub const EPS_PLANE: f64 = 4.0;  // coplanarity tolerance in grid units

// vertex - 3D quantized point
// plane - geometric source of truth for a face
// face - planar polygon with holes and patch id
// region - outer shell plus cavity shells
pub type Point = (i64, i64, i64);  // quantized (x, y, z)

#[derive(Clone, Copy, Default)]
pub struct Plane {
    pub n: (f64, f64, f64),  // unit normal
    pub d: f64,              // n · p = d (grid units)
    pub u: (f64, f64, f64),  // orthonormal basis
    pub v: (f64, f64, f64),
}

#[derive(Clone, Default)]
pub struct Face {
    pub plane: Plane,
    pub vid_outer: Vec<usize>,       // outer ring, CCW about normal
    pub vid_inner: Vec<Vec<usize>>,  // hole rings, CW about normal
    pub pid: usize,                  // patch id
}

#[derive(Default)]
pub struct Region {
    pub fid_outer: Vec<usize>,       // outer shell face ids
    pub fid_inner: Vec<Vec<usize>>,  // cavity shells
}

// geometry - collection of vertices, faces, and regions
#[derive(Default)]
pub struct Geometry {
    // resolution
    pub res: f64,

    // points
    // points have unique values; do not repeat if existing
    pub vid_pos: Vec<Point>,  // vid -> (x, y, z)
    pub pos_vid: HashMap<Point, usize>,  // (x, y, z) -> vid

    // geometry
    // faces can be duplicated; may repeat if existing
    pub num_patch: usize,      // next patch id
    pub fid_list: Vec<Face>,   // fid -> face
    pub rid_list: Vec<Region>,  // rid -> region
}

impl Geometry {
    // constructor
    pub fn new() -> Result<Geometry, VFVChemError> {
        let geom = Geometry::new_options(RESOLUTION)?;
        Ok(geom)
    }

    pub fn new_options(res: f64) -> Result<Geometry, VFVChemError> {
        let mut geom = Geometry::default();
        geom.res = res;
        Ok(geom)
    }

    // shapes
    pub fn add_box(&mut self, x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Result<usize, VFVChemError> {
        let faces = new_box(x0, y0, z0, x1, y1, z1)?;
        add_region(self, faces)?;
        Ok(self.rid_list.len() - 1)
    }

    pub fn add_cyl(
        &mut self,
        origin: (f64, f64, f64),
        radius: f64,
        length: f64,
        axis: Axis,
        n_seg: usize,
    ) -> Result<usize, VFVChemError> {
        let faces = new_cyl(origin, radius, length, axis, n_seg)?;
        add_region(self, faces)?;
        Ok(self.rid_list.len() - 1)
    }

    pub fn add_extrude(
        &mut self,
        origin: (f64, f64, f64),
        ring_uv: Vec<(f64, f64)>,
        length: f64,
        axis: Axis,
    ) -> Result<usize, VFVChemError> {
        let faces = new_extrude(origin, ring_uv, length, axis)?;
        add_region(self, faces)?;
        Ok(self.rid_list.len() - 1)
    }

    // operators
    pub fn oper_diff(&mut self, rid0: usize, rid1: usize) -> Result<usize, VFVChemError> {
        let rid = diff(self, rid0, rid1)?;
        Ok(rid)
    }
    pub fn oper_inter(&mut self, rid0: usize, rid1: usize) -> Result<usize, VFVChemError> {
        let rid = inter(self, rid0, rid1)?;
        Ok(rid)
    }
    pub fn oper_union(&mut self, rid0: usize, rid1: usize) -> Result<usize, VFVChemError> {
        let rid = union(self, rid0, rid1)?;
        Ok(rid)
    }

    // get or insert vertex id for quantized point
    pub fn get_vid(&mut self, qnt: Point) -> usize {
        *self.pos_vid.entry(qnt).or_insert_with(|| {
            let vid = self.vid_pos.len();
            self.vid_pos.push(qnt);
            vid
        })
    }
}

// build a plane from quantized outer ring (CCW about outward normal)
pub fn plane_from_vids(vid_pos: &[Point], vids: &[usize]) -> Plane {
    // Newell normal in grid units
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    let n = vids.len();
    for i in 0..n {
        let a = vid_pos[vids[i]];
        let b = vid_pos[vids[(i + 1) % n]];
        let (ax, ay, az) = (a.0 as f64, a.1 as f64, a.2 as f64);
        let (bx, by, bz) = (b.0 as f64, b.1 as f64, b.2 as f64);
        nx += (ay - by) * (az + bz);
        ny += (az - bz) * (ax + bx);
        nz += (ax - bx) * (ay + by);
    }
    let len = (nx * nx + ny * ny + nz * nz).sqrt();
    let nvec = if len > 0.0 {
        (nx / len, ny / len, nz / len)
    } else {
        (0.0, 0.0, 1.0)
    };

    // origin at first vertex
    let p0 = vid_pos[vids[0]];
    let origin = (p0.0 as f64, p0.1 as f64, p0.2 as f64);
    let d = nvec.0 * origin.0 + nvec.1 * origin.1 + nvec.2 * origin.2;

    // orthonormal (u, v) basis
    let helper = if nvec.0.abs() < 0.9 {
        (1.0, 0.0, 0.0)
    } else {
        (0.0, 1.0, 0.0)
    };
    let u = normalize(cross(helper, nvec));
    let v = cross(nvec, u);

    Plane { n: nvec, d, u, v }
}

pub fn project_point(plane: &Plane, p: Point) -> (f64, f64) {
    let dx = p.0 as f64;
    let dy = p.1 as f64;
    let dz = p.2 as f64;
    // project relative to a point on the plane: n·p0 = d
    let p0 = (
        plane.n.0 * plane.d,
        plane.n.1 * plane.d,
        plane.n.2 * plane.d,
    );
    let r = (dx - p0.0, dy - p0.1, dz - p0.2);
    (
        r.0 * plane.u.0 + r.1 * plane.u.1 + r.2 * plane.u.2,
        r.0 * plane.v.0 + r.1 * plane.v.1 + r.2 * plane.v.2,
    )
}

pub fn lift_uv(plane: &Plane, uv: (f64, f64)) -> Point {
    let p0 = (
        plane.n.0 * plane.d,
        plane.n.1 * plane.d,
        plane.n.2 * plane.d,
    );
    let x = p0.0 + plane.u.0 * uv.0 + plane.v.0 * uv.1;
    let y = p0.1 + plane.u.1 * uv.0 + plane.v.1 * uv.1;
    let z = p0.2 + plane.u.2 * uv.0 + plane.v.2 * uv.1;
    (x.round() as i64, y.round() as i64, z.round() as i64)
}

pub fn point_to_f64(p: Point) -> (f64, f64, f64) {
    (p.0 as f64, p.1 as f64, p.2 as f64)
}

pub fn cross(a: (f64, f64, f64), b: (f64, f64, f64)) -> (f64, f64, f64) {
    (
        a.1 * b.2 - a.2 * b.1,
        a.2 * b.0 - a.0 * b.2,
        a.0 * b.1 - a.1 * b.0,
    )
}

pub fn dot(a: (f64, f64, f64), b: (f64, f64, f64)) -> f64 {
    a.0 * b.0 + a.1 * b.1 + a.2 * b.2
}

pub fn normalize(a: (f64, f64, f64)) -> (f64, f64, f64) {
    let len = (a.0 * a.0 + a.1 * a.1 + a.2 * a.2).sqrt();
    if len == 0.0 {
        (0.0, 0.0, 0.0)
    } else {
        (a.0 / len, a.1 / len, a.2 / len)
    }
}

pub fn sub(a: (f64, f64, f64), b: (f64, f64, f64)) -> (f64, f64, f64) {
    (a.0 - b.0, a.1 - b.1, a.2 - b.2)
}

pub fn add(a: (f64, f64, f64), b: (f64, f64, f64)) -> (f64, f64, f64) {
    (a.0 + b.0, a.1 + b.1, a.2 + b.2)
}

pub fn scale(a: (f64, f64, f64), s: f64) -> (f64, f64, f64) {
    (a.0 * s, a.1 * s, a.2 * s)
}
