use vfvchem_geom3d::*;

/// Cube with cylindrical hole
/// Run with: `cargo run --release --example quickstart`
///
/// Domains:
/// dom_m - domain
///
/// Boundaries:
/// bnd_o - outer box faces
/// bnd_c - cylinder wall and caps

fn main() -> Result<(), VFVChemError> {
    // create geometry
    let mut geom = Geometry::new()?;
    let box_id = geom.add_box(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0)?;
    let cyl_id = geom.add_cyl((0.0, 0.0, -1.0), 0.4, 2.0, Axis::ZAxis, 24)?;
    let rid = geom.oper_diff(box_id, cyl_id)?;  // cube with cylindrical hole

    // create group, register region, then convert
    let mut grp = Group::new()?;
    grp.add_reg(rid)?;
    grp.convert(&geom)?;

    // plot default domain, boundary, and interface groups
    // grp.plot()?;

    // IMPORTANT: only one plot() call is allowed at a time
    // when creating a geometry, use plot() to view the default groups
    // after merging groups, remove the first plot() call

    // merge and relabel groups
    // dom_m <- dom_0
    grp.merge_dom("m", &["0"])?;

    // plot to confirm the merged groups
    grp.plot()?;

    // export to obj file
    grp.write("examples/quickstart.obj")?;

    Ok(())
}
