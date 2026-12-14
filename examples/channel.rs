use vfvchem_geom3d::*;

/// Heat transfer channel with solid regions (extruded profiles)
/// Run with: `cargo run --release --example channel`
///
/// Domains:
/// dom_f - flow channel
/// dom_l - left block
/// dom_r - right block
///
/// Boundaries / interfaces labeled after convert

fn main() -> Result<(), VFVChemError> {
    // create geometry: extruded rectangles in x-z, extruded along y
    let mut geom = Geometry::new()?;

    // full channel profile and solid blocks in (u,v)=(x,z), extruded along y
    let ring_f = vec![(0.00, 0.00), (0.45, 0.00), (0.45, 0.10), (0.00, 0.10)];
    let ring_l = vec![(0.00, 0.00), (0.20, 0.00), (0.20, 0.05), (0.00, 0.05)];
    let ring_r = vec![(0.25, 0.05), (0.45, 0.05), (0.45, 0.10), (0.25, 0.10)];

    let box_f = geom.add_extrude((0.0, 0.0, 0.0), ring_f, 0.10, Axis::YAxis)?;
    let box_l = geom.add_extrude((0.0, 0.0, 0.0), ring_l, 0.10, Axis::YAxis)?;
    let box_r = geom.add_extrude((0.0, 0.0, 0.0), ring_r, 0.10, Axis::YAxis)?;
    let tmp = geom.oper_diff(box_f, box_l)?;
    let rid_f = geom.oper_diff(tmp, box_r)?;  // flow channel

    // create group, register solids, then convert
    let mut grp = Group::new()?;
    grp.add_sol(rid_f)?;  // flow channel
    grp.add_sol(box_l)?;  // left block
    grp.add_sol(box_r)?;  // right block
    grp.convert(&geom)?;

    // merge and relabel domains
    grp.merge_dom("f", &["0"])?;
    grp.merge_dom("l", &["1"])?;
    grp.merge_dom("r", &["2"])?;

    // export to obj file
    grp.write("examples/channel.obj")?;

    Ok(())
}
