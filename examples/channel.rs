use vfvchem_geom3d::*;

/// Heat transfer channel with solid regions
/// Run with: `cargo run --release --example channel`
///
/// Notes:
/// - Fluid flows through the channel only (dom_f)
/// - Heat can transfer through any region (dom_l, dom_r, dom_f)
/// - Solid-fluid interfaces are boundaries for momentum transfer (bnd_lc, bnd_rc)
/// - But solid-fluid interfaces are interfaces for heat transfer (itf_lc, itf_rc)
///
/// Domains:
/// dom_f - flow channel
/// dom_l - left block
/// dom_r - right block
///
/// Boundaries:
/// bnd_i - inlet
/// bnd_o - outlet
/// bnd_bl - bottom left boundary
/// bnd_br - bottom right boundary
/// bnd_tl - top left boundary
/// bnd_tr - top right boundary
/// bnd_lc - left block to channel boundary
/// bnd_rc - right block to channel boundary
/// bnd_fl - front of left block
/// bnd_fm - front of main channel
/// bnd_fr - front of right block
/// bnd_kl - back of left block
/// bnd_km - back of main channel
/// bnd_kr - back of right block
///
/// Interfaces:
/// itf_lc - left block to channel interface
/// itf_rc - right block to channel interface

fn main() -> Result<(), VFVChemError> {
    // create geometry
    let mut geom = Geometry::new()?;
    let box_f = geom.add_box(0.00, 0.00, 0.00, 0.45, 0.10, 0.10)?;  // full channel
    let box_l = geom.add_box(0.00, 0.00, 0.00, 0.20, 0.10, 0.05)?;  // left block
    let box_r = geom.add_box(0.25, 0.00, 0.05, 0.45, 0.10, 0.10)?;  // right block
    let tmp = geom.oper_diff(box_f, box_l)?;
    let rid_f = geom.oper_diff(tmp, box_r)?;  // flow channel

    // create group, register regions, then convert
    let mut grp = Group::new()?;
    grp.add_reg(rid_f)?;  // flow channel
    grp.add_reg(box_l)?;  // left block
    grp.add_reg(box_r)?;  // right block
    grp.convert(&geom)?;

    // plot default domain, boundary, and interface groups
    // grp.plot()?;

    // IMPORTANT: only one plot() call is allowed at a time
    // when creating a geometry, use plot() to view the default groups
    // after merging groups, remove the first plot() call

    // merge and relabel groups
    grp.merge_dom("f", &["0"])?;
    grp.merge_dom("l", &["1"])?;
    grp.merge_dom("r", &["2"])?;

    // plot to confirm the merged groups
    grp.plot()?;

    // export to obj file
    grp.write("examples/channel.obj")?;

    Ok(())
}
