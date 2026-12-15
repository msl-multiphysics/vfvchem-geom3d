use vfvchem_geom3d::*;

/// Cube split by a diagonal prism interface
/// Run with: `cargo run --release --example diag`
///
/// Domains:
/// dom_br - bottom-right triangular prism
/// dom_tl - top-left triangular prism
///
/// Boundaries:
/// bnd_l - left boundary
/// bnd_r - right boundary
/// bnd_b - bottom boundary
/// bnd_t - top boundary
/// bnd_f - front boundary
/// bnd_k - back boundary
///
/// Interfaces:
/// itf_d - diagonal interface

fn main() -> Result<(), VFVChemError> {
    // create geometry
    // extruded triangles in (u,v)=(z,x), extruded along y
    let mut geom = Geometry::new()?;
    let ring_br = vec![(0.0, 0.0), (0.1, 0.1), (0.0, 0.1)];
    let ring_tl = vec![(0.0, 0.0), (0.1, 0.0), (0.1, 0.1)];
    let rid_br = geom.add_extrude((0.0, 0.0, 0.0), ring_br, 0.1, Axis::YAxis)?;
    let rid_tl = geom.add_extrude((0.0, 0.0, 0.0), ring_tl, 0.1, Axis::YAxis)?;

    // create group, register regions, then convert
    let mut grp = Group::new()?;
    grp.add_reg(rid_br)?;
    grp.add_reg(rid_tl)?;
    grp.convert(&geom)?;

    // plot default domain, boundary, and interface groups
    // grp.plot()?;

    // IMPORTANT: only one plot() call is allowed at a time
    // when creating a geometry, use plot() to view the default groups
    // after merging groups, remove the first plot() call

    // merge and relabel groups
    grp.merge_dom("br", &["0"])?;
    grp.merge_dom("tl", &["1"])?;

    // plot to confirm the merged groups
    grp.plot()?;

    // export to obj file
    grp.write("examples/diag.obj")?;

    Ok(())
}
