use std::collections::HashSet;
use vfvchem_geom3d::*;

fn region_pids(geom: &Geometry, rid: usize) -> Vec<usize> {
    let region = &geom.rid_list[rid];
    region
        .fid_outer
        .iter()
        .map(|&fid| geom.fid_list[fid].pid)
        .collect()
}

fn distinct_pids(pids: &[usize]) -> HashSet<usize> {
    pids.iter().copied().collect()
}

#[test]
fn cylinder_walls_share_one_patch() {
    let n_seg = 12;
    let mut geom = Geometry::new().unwrap();
    let rid = geom
        .add_cyl((0.0, 0.0, 0.0), 1.0, 2.0, Axis::ZAxis, n_seg)
        .unwrap();

    // n_seg wall faces + 2 caps
    let region = &geom.rid_list[rid];
    assert_eq!(region.fid_outer.len(), n_seg + 2);

    let pids = region_pids(&geom, rid);
    let unique = distinct_pids(&pids);
    assert_eq!(unique.len(), 3, "expected bottom, top, and wall patches");

    // all wall faces (after the two caps) share one pid
    let wall_pid = pids[2];
    assert!(pids[2..].iter().all(|&p| p == wall_pid));
    assert_ne!(pids[0], wall_pid);
    assert_ne!(pids[1], wall_pid);
    assert_ne!(pids[0], pids[1]);

    // convert: 3 boundary groups (2 caps + 1 curved wall)
    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();
    assert_eq!(grp.bnd_list.len(), 3);

    let wall_group = grp
        .bnd_list
        .values()
        .find(|fids| fids.len() == n_seg)
        .expect("expected one boundary group with n_seg wall faces");
    assert_eq!(wall_group.len(), n_seg);
}

#[test]
fn box_minus_cylinder_keeps_wall_patch() {
    let n_seg = 24;
    let mut geom = Geometry::new().unwrap();
    let box_id = geom.add_box(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0).unwrap();
    let cyl_id = geom
        .add_cyl((0.0, 0.0, -1.0), 0.4, 2.0, Axis::ZAxis, n_seg)
        .unwrap();
    let rid = geom.oper_diff(box_id, cyl_id).unwrap();

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();

    // cylindrical hole wall remains one connected boundary group of n_seg faces
    let wall_group = grp
        .bnd_list
        .values()
        .find(|fids| fids.len() == n_seg)
        .expect("expected cylindrical wall boundary with n_seg faces");
    assert_eq!(wall_group.len(), n_seg);

    // all faces in that group share the same patch id
    let wall_pids: HashSet<usize> = wall_group
        .iter()
        .map(|&fid| grp.fid_list[fid].pid)
        .collect();
    assert_eq!(wall_pids.len(), 1);
}

#[test]
fn box_keeps_one_patch_per_face() {
    let mut geom = Geometry::new().unwrap();
    let rid = geom.add_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap();

    let region = &geom.rid_list[rid];
    assert_eq!(region.fid_outer.len(), 6);

    let pids = region_pids(&geom, rid);
    assert_eq!(distinct_pids(&pids).len(), 6);

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();
    assert_eq!(grp.bnd_list.len(), 6);
}

#[test]
fn extrude_keeps_one_patch_per_side() {
    let ring = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let n = ring.len();
    let mut geom = Geometry::new().unwrap();
    let rid = geom
        .add_extrude((0.0, 0.0, 0.0), ring, 1.0, Axis::ZAxis)
        .unwrap();

    // n walls + 2 caps
    let region = &geom.rid_list[rid];
    assert_eq!(region.fid_outer.len(), n + 2);

    let pids = region_pids(&geom, rid);
    assert_eq!(distinct_pids(&pids).len(), n + 2);

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();
    assert_eq!(grp.bnd_list.len(), n + 2);
}
