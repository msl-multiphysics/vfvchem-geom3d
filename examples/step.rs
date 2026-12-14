use vfvchem_geom3d::*;

/// Backward-facing step channel (extruded)
/// Run with: `cargo run --release --example step`
///
/// Domains:
/// dom_f - flow channel
///
/// Boundaries:
/// bnd_i - inlet
/// bnd_o - outlet
/// bnd_t - top
/// bnd_b - bottom
/// bnd_f - front
/// bnd_k - back

fn main() -> Result<(), VFVChemError> {
    // create geometry as union of two boxes
    let mut geom = Geometry::new()?;
    let box_i = geom.add_box(0.00, 0.00, 0.05, 0.10, 0.10, 0.10)?;  // inlet block
    let box_o = geom.add_box(0.10, 0.00, 0.00, 0.60, 0.10, 0.10)?;  // outlet block
    let sid = geom.oper_union(box_i, box_o)?;  // flow channel

    // create group, register solid, then convert
    let mut grp = Group::new()?;
    grp.add_sol(sid)?;
    grp.convert(&geom)?;

    // merge and relabel groups
    grp.merge_dom("f", &["0"])?;

    // export to obj file
    grp.write("examples/step.obj")?;

    Ok(())
}
