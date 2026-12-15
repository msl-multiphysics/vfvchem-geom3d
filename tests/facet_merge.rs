use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use vfvchem_geom3d::*;

fn ngonal_area(r: f64, n: usize) -> f64 {
    0.5 * (n as f64) * r * r * (2.0 * PI / (n as f64)).sin()
}

fn face_area_xy(grp: &Group, fid: usize) -> f64 {
    // signed area of a face projected onto its dominant plane axes
    let face = &grp.fid_list[fid];
    let h = grp.res;
    let n = face.vid_outer.len();
    if n < 3 {
        return 0.0;
    }
    // Newell area magnitude in world units
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..n {
        let a = grp.vid_pos[face.vid_outer[i]];
        let b = grp.vid_pos[face.vid_outer[(i + 1) % n]];
        let (ax, ay, az) = (a.0 as f64 * h, a.1 as f64 * h, a.2 as f64 * h);
        let (bx, by, bz) = (b.0 as f64 * h, b.1 as f64 * h, b.2 as f64 * h);
        nx += (ay - by) * (az + bz);
        ny += (az - bz) * (ax + bx);
        nz += (ax - bx) * (ay + by);
    }
    0.5 * (nx * nx + ny * ny + nz * nz).sqrt()
}

fn is_watertight(grp: &Group, fids: &[usize]) -> bool {
    let mut half: HashMap<(usize, usize), i32> = HashMap::new();
    for &fid in fids.iter() {
        let ring = &grp.fid_list[fid].vid_outer;
        let n = ring.len();
        for i in 0..n {
            let a = ring[i];
            let b = ring[(i + 1) % n];
            *half.entry((a, b)).or_insert(0) += 1;
            *half.entry((b, a)).or_insert(0) -= 1;
        }
    }
    half.values().all(|&c| c == 0)
}

fn unique_verts(ring: &[usize]) -> bool {
    let mut s = ring.to_vec();
    s.sort_unstable();
    s.dedup();
    s.len() == ring.len() && ring.len() >= 3
}

#[test]
fn box_minus_cylinder_merges_caps() {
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

    // 8 box corners + 2 * n_seg cylinder verts
    assert_eq!(grp.vid_pos.len(), 8 + 2 * n_seg);
    // 4 box walls + 2*2 cap halves + n_seg cylinder walls
    assert_eq!(grp.dom_list["0"].len(), 4 + 4 + n_seg);
    assert_eq!(grp.fid_list.len(), 4 + 4 + n_seg);

    // each cap plane has exactly 2 faces
    let mut z_pos = Vec::new();
    let mut z_neg = Vec::new();
    let h = grp.res;
    for &fid in grp.dom_list["0"].iter() {
        let face = &grp.fid_list[fid];
        let zs: Vec<i64> = face.vid_outer.iter().map(|&v| grp.vid_pos[v].2).collect();
        let z0 = zs[0];
        if !zs.iter().all(|&z| z == z0) {
            continue;
        }
        let zw = z0 as f64 * h;
        if (zw - 1.0).abs() < 1e-9 {
            z_pos.push(fid);
        } else if (zw + 1.0).abs() < 1e-9 {
            z_neg.push(fid);
        }
    }
    assert_eq!(z_pos.len(), 2);
    assert_eq!(z_neg.len(), 2);

    // no tiny triangles; unique verts; balanced areas
    let expected_cap = 4.0 - ngonal_area(0.4, n_seg);
    for fids in [&z_pos, &z_neg] {
        let mut areas = Vec::new();
        for &fid in fids.iter() {
            assert!(unique_verts(&grp.fid_list[fid].vid_outer));
            assert!(grp.fid_list[fid].vid_outer.len() > 3);
            areas.push(face_area_xy(&grp, fid));
        }
        let total: f64 = areas.iter().sum();
        assert!((total - expected_cap).abs() < 1e-6, "cap area {total} vs {expected_cap}");
        // balanced: neither half much smaller than the other
        let ratio = areas[0].min(areas[1]) / areas[0].max(areas[1]);
        assert!(ratio > 0.5, "unbalanced cap halves {:?}", areas);
    }

    assert!(is_watertight(&grp, &grp.dom_list["0"]));

    // cylinder wall preserved
    let wall = grp
        .bnd_list
        .values()
        .find(|fids| fids.len() == n_seg)
        .expect("cylinder wall boundary");
    assert_eq!(wall.len(), n_seg);

    // OBJ export succeeds
    let path = std::env::temp_dir().join("facet_merge_quickstart.obj");
    grp.write(path.to_str().unwrap()).unwrap();
}

#[test]
fn channel_merges_nonconvex_and_keeps_interfaces() {
    let mut geom = Geometry::new().unwrap();
    let box_f = geom.add_box(0.00, 0.00, 0.00, 0.45, 0.10, 0.10).unwrap();
    let box_l = geom.add_box(0.00, 0.00, 0.00, 0.20, 0.10, 0.05).unwrap();
    let box_r = geom.add_box(0.25, 0.00, 0.05, 0.45, 0.10, 0.10).unwrap();
    let tmp = geom.oper_diff(box_f, box_l).unwrap();
    let rid_f = geom.oper_diff(tmp, box_r).unwrap();

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid_f).unwrap();
    grp.add_reg(box_l).unwrap();
    grp.add_reg(box_r).unwrap();
    grp.convert(&geom).unwrap();

    // long side along x (0.45), depth along y (0.10), height along z (0.10)
    let h = grp.res;
    let xmax = grp.vid_pos.iter().map(|p| p.0 as f64 * h).fold(f64::NEG_INFINITY, f64::max);
    let ymax = grp.vid_pos.iter().map(|p| p.1 as f64 * h).fold(f64::NEG_INFINITY, f64::max);
    let zmax = grp.vid_pos.iter().map(|p| p.2 as f64 * h).fold(f64::NEG_INFINITY, f64::max);
    assert!((xmax - 0.45).abs() < 1e-9);
    assert!((ymax - 0.10).abs() < 1e-9);
    assert!((zmax - 0.10).abs() < 1e-9);

    // S-shaped front/back of the channel: one octagon each
    let octagons: Vec<_> = grp.dom_list["0"]
        .iter()
        .copied()
        .filter(|&fid| grp.fid_list[fid].vid_outer.len() == 8)
        .collect();
    assert_eq!(octagons.len(), 2, "expected two S-shaped faces");
    for &fid in octagons.iter() {
        assert!(unique_verts(&grp.fid_list[fid].vid_outer));
    }

    assert!(is_watertight(&grp, &grp.dom_list["0"]));
    assert!(is_watertight(&grp, &grp.dom_list["1"]));
    assert!(is_watertight(&grp, &grp.dom_list["2"]));

    // interfaces between solids and channel remain
    assert!(!grp.itf_list.is_empty());
    for fids in grp.itf_list.values() {
        for &fid in fids.iter() {
            assert!(unique_verts(&grp.fid_list[fid].vid_outer));
        }
    }
}

#[test]
fn box_minus_two_cylinders_merges_multi_hole() {
    let n_seg = 12;
    let mut geom = Geometry::new().unwrap();
    let box_id = geom.add_box(-2.0, -1.0, -1.0, 2.0, 1.0, 1.0).unwrap();
    let c0 = geom
        .add_cyl((-0.8, 0.0, -1.0), 0.35, 2.0, Axis::ZAxis, n_seg)
        .unwrap();
    let c1 = geom
        .add_cyl((0.8, 0.0, -1.0), 0.35, 2.0, Axis::ZAxis, n_seg)
        .unwrap();
    let tmp = geom.oper_diff(box_id, c0).unwrap();
    let rid = geom.oper_diff(tmp, c1).unwrap();

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();

    let fids = &grp.dom_list["0"];
    assert!(is_watertight(&grp, fids));
    for &fid in fids.iter() {
        assert!(unique_verts(&grp.fid_list[fid].vid_outer));
        assert!(grp.fid_list[fid].vid_outer.len() >= 3);
    }

    // cap area: box top 4x2 minus two n-gons
    let expected = 4.0 * 2.0 - 2.0 * ngonal_area(0.35, n_seg);
    let h = grp.res;
    let mut cap_area = 0.0;
    let mut cap_faces = 0usize;
    for &fid in fids.iter() {
        let face = &grp.fid_list[fid];
        let zs: Vec<i64> = face.vid_outer.iter().map(|&v| grp.vid_pos[v].2).collect();
        let z0 = zs[0];
        if zs.iter().all(|&z| z == z0) && (z0 as f64 * h - 1.0).abs() < 1e-9 {
            cap_area += face_area_xy(&grp, fid);
            cap_faces += 1;
        }
    }
    assert!(cap_faces >= 2 && cap_faces <= 6, "unexpected cap face count {cap_faces}");
    assert!(
        (cap_area - expected).abs() < 1e-5,
        "cap area {cap_area} vs {expected}"
    );

    // two cylinder walls preserved as connected boundary groups of n_seg
    let walls: Vec<_> = grp
        .bnd_list
        .values()
        .filter(|fids| fids.len() == n_seg)
        .collect();
    assert_eq!(walls.len(), 2);
}

#[test]
fn cylinder_curvature_and_box_patches_preserved() {
    let n_seg = 16;
    let mut geom = Geometry::new().unwrap();
    let rid = geom
        .add_cyl((0.0, 0.0, 0.0), 1.0, 2.0, Axis::ZAxis, n_seg)
        .unwrap();

    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();

    // 3 boundaries: 2 caps + 1 wall of n_seg faces
    assert_eq!(grp.bnd_list.len(), 3);
    let wall = grp
        .bnd_list
        .values()
        .find(|fids| fids.len() == n_seg)
        .expect("wall group");
    let pids: HashSet<usize> = wall
        .iter()
        .map(|&fid| grp.fid_list[fid].pid)
        .collect();
    assert_eq!(pids.len(), 1);

    // plain box: 6 faces, 6 patches, no merge needed
    let mut geom = Geometry::new().unwrap();
    let rid = geom.add_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0).unwrap();
    let mut grp = Group::new().unwrap();
    grp.add_reg(rid).unwrap();
    grp.convert(&geom).unwrap();
    assert_eq!(grp.dom_list["0"].len(), 6);
    assert_eq!(grp.bnd_list.len(), 6);
    assert_eq!(grp.vid_pos.len(), 8);
}
