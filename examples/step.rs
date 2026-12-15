use vfvchem_geom3d::*;

/// Backward-facing step channel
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
    // create geometry
    let mut geom = Geometry::new()?;
    let box_i = geom.add_box(0.00, 0.00, 0.05, 0.10, 0.10, 0.10)?;  // inlet block
    let box_o = geom.add_box(0.10, 0.00, 0.00, 0.60, 0.10, 0.10)?;  // outlet block
    let rid = geom.oper_union(box_i, box_o)?;  // flow channel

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
    grp.merge_dom("f", &["0"])?;

    // plot to confirm the merged groups
    grp.plot()?;

    // export to obj file
    grp.write("examples/step.obj")?;

    Ok(())
}
