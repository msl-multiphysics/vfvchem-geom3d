use crate::base::prelude::*;
use crate::operator::arrange::*;
use std::collections::{HashMap, HashSet};

const EPS: f64 = 1e-9;

#[derive(Copy, Clone)]
pub enum OpKind {
    Inter,
    Union,
    Diff,
}

struct TaggedPoly {
    pid: usize,
    poly: Poly3,
    from_a: bool,
}

pub fn boolean_op(geom: &mut Geometry, rid0: usize, rid1: usize, kind: OpKind) -> Result<usize, VFVChemError> {
    // input checking
    if rid0 >= geom.rid_list.len() || rid1 >= geom.rid_list.len() {
        return Err(VFVChemError::InvalidRegion { rid: rid0.max(rid1) });
    }

    // collect faces from both regions
    let faces_a = collect_faces(geom, rid0, true);
    let faces_b = collect_faces(geom, rid1, false);
    if faces_a.is_empty() && faces_b.is_empty() {
        return Err(VFVChemError::EmptyResult {});
    }

    let raw_a: Vec<Poly3> = faces_a.iter().map(|f| f.poly.clone()).collect();
    let raw_b: Vec<Poly3> = faces_b.iter().map(|f| f.poly.clone()).collect();

    // step 1: corefine — split each operand's faces against the other
    let mut fragments = Vec::new();
    for tf in &faces_a {
        for piece in split_face_by_cutters(&tf.poly, &raw_b) {
            if piece.area() > EPS {
                fragments.push(TaggedPoly { pid: tf.pid, poly: piece, from_a: true });
            }
        }
    }
    for tf in &faces_b {
        for piece in split_face_by_cutters(&tf.poly, &raw_a) {
            if piece.area() > EPS {
                fragments.push(TaggedPoly { pid: tf.pid, poly: piece, from_a: false });
            }
        }
    }

    // step 2: classify
    let mut kept: Vec<TaggedPoly> = Vec::new();
    let mut seen = HashSet::new();
    for frag in fragments {
        let center = frag.poly.center();
        let n = frag.poly.normal();
        let scale_a = frag.poly.area().sqrt().max(1.0);
        let eps = (scale_a * 1e-5).max(1e-7);
        let pout = add(center, scale(n, eps));
        let pin = sub(center, scale(n, eps));

        let out_r = in_result(geom, rid0, rid1, kind, pout);
        let in_r = in_result(geom, rid0, rid1, kind, pin);
        if out_r == in_r {
            continue;
        }

        // orient so region lies on the inward (-normal) side
        let poly = if in_r {
            frag.poly
        } else {
            frag.poly.reverse()
        };

        let key = face_key(&poly);
        if !seen.insert(key) {
            continue;
        }
        kept.push(TaggedPoly { pid: frag.pid, poly, from_a: frag.from_a });
    }

    if kept.is_empty() {
        return Err(VFVChemError::EmptyResult {});
    }

    // step 3: register faces and assemble shells
    let rid = assemble_region(geom, &kept)?;
    Ok(rid)
}

fn collect_faces(geom: &Geometry, rid: usize, from_a: bool) -> Vec<TaggedPoly> {
    let region = &geom.rid_list[rid];
    let mut out = Vec::new();
    for &fid in region.fid_outer.iter() {
        let face = &geom.fid_list[fid];
        out.push(TaggedPoly {
            pid: face.pid,
            poly: Poly3::from_face(geom, face),
            from_a,
        });
    }
    for shell in region.fid_inner.iter() {
        for &fid in shell.iter() {
            let face = &geom.fid_list[fid];
            out.push(TaggedPoly {
                pid: face.pid,
                poly: Poly3::from_face(geom, face),
                from_a,
            });
        }
    }
    out
}

fn in_result(geom: &Geometry, rid0: usize, rid1: usize, kind: OpKind, p: (f64, f64, f64)) -> bool {
    let ia = region_contains(geom, rid0, p);
    let ib = region_contains(geom, rid1, p);
    match kind {
        OpKind::Inter => ia && ib,
        OpKind::Union => ia || ib,
        OpKind::Diff => ia && !ib,
    }
}

pub fn region_contains(geom: &Geometry, rid: usize, point: (f64, f64, f64)) -> bool {
    // on-boundary counts as inside
    let region = &geom.rid_list[rid];
    let mut faces = Vec::new();
    for &fid in region.fid_outer.iter() {
        faces.push(Poly3::from_face(geom, &geom.fid_list[fid]));
    }
    for shell in region.fid_inner.iter() {
        for &fid in shell.iter() {
            faces.push(Poly3::from_face(geom, &geom.fid_list[fid]));
        }
    }

    for face in &faces {
        if face_contains_point(face, point) {
            return true;
        }
    }

    // ray cast along +x with jitter
    let jitters = [
        (0.0, 0.0),
        (1e-6, 2e-6),
        (-2e-6, 1e-6),
        (3e-6, -1e-6),
    ];
    for &(jy, jz) in &jitters {
        let origin = (point.0, point.1 + jy, point.2 + jz);
        if let Some(inside) = ray_parity_x(origin, &faces) {
            return inside;
        }
    }
    false
}

fn face_contains_point(face: &Poly3, point: (f64, f64, f64)) -> bool {
    if face.vert_pos.len() < 3 {
        return false;
    }
    let n = face.normal();
    let p0 = face.vert_pos[0];
    let dist = dot(sub(point, p0), n);
    if dist.abs() > 1e-6 {
        return false;
    }
    let (origin, u, v, _) = face.frame();
    let uv = face.project(origin, u, v, point);
    let poly = face.project_all(origin, u, v);
    point_in_poly(uv, &poly)
}

fn ray_parity_x(origin: (f64, f64, f64), faces: &[Poly3]) -> Option<bool> {
    let mut hits = 0usize;
    for face in faces {
        match ray_x_face(origin, face) {
            HitKind::Miss => {}
            HitKind::Clean => hits += 1,
            HitKind::Ambiguous => return None,
        }
    }
    Some(hits % 2 == 1)
}

#[derive(Copy, Clone, PartialEq, Eq)]
enum HitKind {
    Miss,
    Clean,
    Ambiguous,
}

fn ray_x_face(origin: (f64, f64, f64), face: &Poly3) -> HitKind {
    if face.vert_pos.len() < 3 {
        return HitKind::Miss;
    }
    let n = face.normal();
    let denom = n.0;
    if denom.abs() <= EPS {
        return HitKind::Miss;
    }
    let p0 = face.vert_pos[0];
    let t = dot(sub(p0, origin), n) / denom;
    if t <= EPS {
        return HitKind::Miss;
    }
    let hit = (origin.0 + t, origin.1, origin.2);
    let (fo, u, v, _) = face.frame();
    let uv = face.project(fo, u, v, hit);
    let poly = face.project_all(fo, u, v);

    let nvert = poly.len();
    for i in 0..nvert {
        let a = poly[i];
        let b = poly[(i + 1) % nvert];
        let ab = (b.0 - a.0, b.1 - a.1);
        let ap = (uv.0 - a.0, uv.1 - a.1);
        let cr = ab.0 * ap.1 - ab.1 * ap.0;
        if cr.abs() <= 1e-8 {
            let ddot = ap.0 * ab.0 + ap.1 * ab.1;
            let len2 = ab.0 * ab.0 + ab.1 * ab.1;
            if ddot >= -EPS && ddot <= len2 + EPS {
                return HitKind::Ambiguous;
            }
        }
    }
    if point_in_poly(uv, &poly) {
        HitKind::Clean
    } else {
        HitKind::Miss
    }
}

fn face_key(face: &Poly3) -> (i64, i64, i64, i64) {
    let c = face.center();
    let a = face.area();
    (
        (c.0 * 1e9).round() as i64,
        (c.1 * 1e9).round() as i64,
        (c.2 * 1e9).round() as i64,
        (a * 1e9).round() as i64,
    )
}

fn assemble_region(geom: &mut Geometry, kept: &[TaggedPoly]) -> Result<usize, VFVChemError> {
    // register faces into geometry (world -> quantized)
    let h = geom.res;
    let mut face_ids = Vec::with_capacity(kept.len());
    for tf in kept.iter() {
        let mut vids = Vec::with_capacity(tf.poly.vert_pos.len());
        for &p in tf.poly.vert_pos.iter() {
            let qnt = (
                (p.0 / h).round() as i64,
                (p.1 / h).round() as i64,
                (p.2 / h).round() as i64,
            );
            vids.push(geom.get_vid(qnt));
        }
        vids = clean_ring(vids);
        if vids.len() < 3 {
            continue;
        }
        let plane = plane_from_vids(&geom.vid_pos, &vids);
        let fid = geom.fid_list.len();
        geom.fid_list.push(Face {
            plane,
            vid_outer: vids,
            vid_inner: Vec::new(),
            pid: tf.pid,
        });
        face_ids.push(fid);
    }

    if face_ids.is_empty() {
        return Err(VFVChemError::EmptyResult {});
    }

    // extract edge-connected shells
    let shells = extract_shells(geom, &face_ids)?;
    if shells.is_empty() {
        return Err(VFVChemError::EmptyResult {});
    }

    // nest shells by signed volume + containment
    let volumes: Vec<f64> = shells.iter().map(|s| shell_volume(geom, s)).collect();
    let parents = shell_parents(geom, &shells, &volumes);
    let depths = loop_depths(&parents);

    // even depth -> outer regions; odd -> cavities of immediate parent
    let mut regions = Vec::new();
    for (i, shell) in shells.iter().enumerate() {
        if depths[i] % 2 != 0 {
            continue;
        }
        let mut fid_inner = Vec::new();
        for (j, &p) in parents.iter().enumerate() {
            if p == Some(i) && depths[j] % 2 == 1 {
                fid_inner.push(shells[j].clone());
            }
        }
        regions.push(Region {
            fid_outer: shell.clone(),
            fid_inner,
        });
    }

    if regions.len() != 1 {
        return Err(VFVChemError::MultipleRegions { count: regions.len() });
    }

    let rid = geom.rid_list.len();
    geom.rid_list.push(regions.pop().unwrap());
    Ok(rid)
}

fn clean_ring(vids: Vec<usize>) -> Vec<usize> {
    if vids.is_empty() {
        return vids;
    }
    let mut out = Vec::with_capacity(vids.len());
    for &vid in vids.iter() {
        if out.last() != Some(&vid) {
            out.push(vid);
        }
    }
    if out.len() > 1 && out.first() == out.last() {
        out.pop();
    }
    out
}

fn extract_shells(geom: &Geometry, face_ids: &[usize]) -> Result<Vec<Vec<usize>>, VFVChemError> {
    // edge-connected components of faces
    let mut edge_faces: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (fi, &fid) in face_ids.iter().enumerate() {
        let face = &geom.fid_list[fid];
        let ring = &face.vid_outer;
        for i in 0..ring.len() {
            let a = ring[i];
            let b = ring[(i + 1) % ring.len()];
            let key = (a.min(b), a.max(b));
            edge_faces.entry(key).or_default().push(fi);
        }
    }

    let mut visited = vec![false; face_ids.len()];
    let mut shells = Vec::new();
    for start in 0..face_ids.len() {
        if visited[start] {
            continue;
        }
        let mut stack = vec![start];
        visited[start] = true;
        let mut group = Vec::new();
        while let Some(fi) = stack.pop() {
            group.push(face_ids[fi]);
            let ring = &geom.fid_list[face_ids[fi]].vid_outer;
            for i in 0..ring.len() {
                let a = ring[i];
                let b = ring[(i + 1) % ring.len()];
                let key = (a.min(b), a.max(b));
                if let Some(neis) = edge_faces.get(&key) {
                    for &fj in neis.iter() {
                        if !visited[fj] {
                            visited[fj] = true;
                            stack.push(fj);
                        }
                    }
                }
            }
        }
        if !group.is_empty() {
            shells.push(group);
        }
    }
    Ok(shells)
}

fn shell_volume(geom: &Geometry, fids: &[usize]) -> f64 {
    // fan volume in world coordinates
    let h = geom.res;
    let mut vol = 0.0;
    for &fid in fids.iter() {
        let face = &geom.fid_list[fid];
        let pts: Vec<(f64, f64, f64)> = face.vid_outer.iter().map(|&vid| {
            let p = geom.vid_pos[vid];
            (p.0 as f64 * h, p.1 as f64 * h, p.2 as f64 * h)
        }).collect();
        if pts.len() < 3 {
            continue;
        }
        let a = pts[0];
        for w in pts[1..].windows(2) {
            let b = w[0];
            let c = w[1];
            let cr = cross(b, c);
            vol += (a.0 * cr.0 + a.1 * cr.1 + a.2 * cr.2) / 6.0;
        }
    }
    vol
}

fn shell_parents(geom: &Geometry, shells: &[Vec<usize>], volumes: &[f64]) -> Vec<Option<usize>> {
    let mut parents = vec![None; shells.len()];
    for i in 0..shells.len() {
        let Some(sample) = shell_interior_sample(geom, &shells[i]) else {
            continue;
        };
        let mut best: Option<(usize, f64)> = None;
        for j in 0..shells.len() {
            if i == j {
                continue;
            }
            if !shell_contains(geom, &shells[j], sample) {
                continue;
            }
            let aj = volumes[j].abs();
            if aj < volumes[i].abs() {
                continue;
            }
            if best.is_none_or(|(_, a)| aj < a) {
                best = Some((j, aj));
            }
        }
        parents[i] = best.map(|(j, _)| j);
    }
    parents
}

fn shell_interior_sample(geom: &Geometry, fids: &[usize]) -> Option<(f64, f64, f64)> {
    let &fid = fids.first()?;
    let face = &geom.fid_list[fid];
    let poly = Poly3::from_face(geom, face);
    let c = poly.center();
    let n = poly.normal();
    let scale_a = poly.area().sqrt().max(1.0);
    let eps = (scale_a * 1e-6).max(1e-9);
    Some(sub(c, scale(n, eps)))
}

fn shell_contains(geom: &Geometry, fids: &[usize], point: (f64, f64, f64)) -> bool {
    let faces: Vec<Poly3> = fids.iter().map(|&fid| Poly3::from_face(geom, &geom.fid_list[fid])).collect();
    for face in &faces {
        if face_contains_point(face, point) {
            return true;
        }
    }
    let jitters = [(0.0, 0.0), (1e-6, 2e-6), (-2e-6, 1e-6)];
    for &(jy, jz) in &jitters {
        let origin = (point.0, point.1 + jy, point.2 + jz);
        if let Some(inside) = ray_parity_x(origin, &faces) {
            return inside;
        }
    }
    false
}

fn loop_depths(parents: &[Option<usize>]) -> Vec<usize> {
    let n = parents.len();
    let mut depths = vec![0usize; n];
    for i in 0..n {
        let mut d = 0usize;
        let mut cur = parents[i];
        let mut guard = 0usize;
        while let Some(p) = cur {
            d += 1;
            cur = parents[p];
            guard += 1;
            if guard > n {
                break;
            }
        }
        depths[i] = d;
    }
    depths
}
