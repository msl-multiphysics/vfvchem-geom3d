use vfvchem_geom3d::*;

/// Cube split by a diagonal prism interface
/// Run with: `cargo run --release --example diag`
///
/// Domains:
/// dom_br - bottom-right triangular prism
/// dom_tl - top-left triangular prism
///
/// Interfaces:
/// itf_d - diagonal interface

fn main() -> Result<(), VFVChemError> {
    // create geometry as two extruded triangles
    let mut geom = Geometry::new()?;
    let ring_br = vec![(0.0, 0.0), (0.1, 0.0), (0.1, 0.1)];
    let ring_tl = vec![(0.0, 0.0), (0.1, 0.1), (0.0, 0.1)];
    let sid_br = geom.add_extrude((0.0, 0.0, 0.0), ring_br, 0.1, Axis::YAxis)?;
    let sid_tl = geom.add_extrude((0.0, 0.0, 0.0), ring_tl, 0.1, Axis::YAxis)?;

    // create group, register solids, then convert
    let mut grp = Group::new()?;
    grp.add_sol(sid_br)?;
    grp.add_sol(sid_tl)?;
    grp.convert(&geom)?;

    // merge and relabel groups
    grp.merge_dom("br", &["0"])?;
    grp.merge_dom("tl", &["1"])?;

    // export to obj file
    grp.write("examples/diag.obj")?;

    Ok(())
}
