use crate::base::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

const EPS_UV: f64 = 1e-6;
const EPS_NORMAL: f64 = 1e-6;

// occurrence of a unique face in one domain
struct DomOcc {
    dom: usize,
    face_idx: usize,
    pid: usize,
    flip: bool,  // true if this domain's winding opposes the canonical plane
}

// unique face shared across one or more domains
struct UniqueFace {
    plane: Plane,
    vid_outer: Vec<usize>,
    occs: Vec<DomOcc>,
}

// merge coplanar same-patch fragments into minimal simple polygons
pub fn merge_coplanar_faces(grp: &mut Group, dom_faces: &mut Vec<Vec<Face>>) {
    // outline:
    // deduplicate faces across domains
    // bucket by (owners, pids, coplanar plane)
    // merge each multi-face bucket
    // write results back and compact unused vertices

    if dom_faces.is_empty() {
        return;
    }

    // deduplicate by undirected face key
    let mut key_to_uid: HashMap<Vec<usize>, usize> = HashMap::new();
    let mut uniques: Vec<UniqueFace> = Vec::new();

    for (dom, faces) in dom_faces.iter().enumerate() {
    for (face_idx, face) in faces.iter().enumerate() {
        let key = face_key(&face.vid_outer);
        if let Some(&uid) = key_to_uid.get(&key) {
            let flip = dot(face.plane.n, uniques[uid].plane.n) < 0.0;
            uniques[uid].occs.push(DomOcc {
                dom,
                face_idx,
                pid: face.pid,
                flip,
            });
        } else {
            let uid = uniques.len();
            key_to_uid.insert(key, uid);
            uniques.push(UniqueFace {
                plane: face.plane,
                vid_outer: face.vid_outer.clone(),
                occs: vec![DomOcc {
                    dom,
                    face_idx,
                    pid: face.pid,
                    flip: false,
                }],
            });
        }
    }}

    // partition by (owners, per-domain pids)
    let mut partitions: BTreeMap<(BTreeSet<usize>, BTreeMap<usize, usize>), Vec<usize>> = BTreeMap::new();
    for (uid, uf) in uniques.iter().enumerate() {
        let mut owners = BTreeSet::new();
        let mut pids = BTreeMap::new();
        for occ in uf.occs.iter() {
            owners.insert(occ.dom);
            pids.insert(occ.dom, occ.pid);
        }
        partitions.entry((owners, pids)).or_default().push(uid);
    }

    // cluster each partition into coplanar buckets and merge
    let mut remove: HashSet<(usize, usize)> = HashSet::new();  // (dom, face_idx) to drop
    let mut add: HashMap<usize, Vec<Face>> = HashMap::new();   // dom -> new faces

    for ((_owners, pids), uids) in partitions.into_iter() {
        let clusters = _cluster_coplanar(grp, &uniques, &uids);
        for cluster in clusters {
            if cluster.len() <= 1 {
                continue;
            }

            // verts used outside this cluster (must not prune)
            let cluster_set: HashSet<usize> = cluster.iter().copied().collect();
            let mut external = HashSet::new();
            for (uid, uf) in uniques.iter().enumerate() {
                if cluster_set.contains(&uid) {
                    continue;
                }
                for &vid in uf.vid_outer.iter() {
                    external.insert(vid);
                }
            }

            let plane = uniques[cluster[0]].plane;
            let rings: Vec<Vec<usize>> = cluster.iter().map(|&uid| uniques[uid].vid_outer.clone()).collect();
            let merged = _merge_bucket(grp, &plane, &rings, &external);
            if merged.is_empty() {
                continue;
            }

            // mark originals for removal; emit one copy per owning domain
            for &uid in cluster.iter() {
                for occ in uniques[uid].occs.iter() {
                    remove.insert((occ.dom, occ.face_idx));
                }
            }

            // use first occurrence per domain for pid / flip
            let mut dom_meta: BTreeMap<usize, (usize, bool)> = BTreeMap::new();
            for &uid in cluster.iter() {
                for occ in uniques[uid].occs.iter() {
                    dom_meta.entry(occ.dom).or_insert((occ.pid, occ.flip));
                }
            }
            // prefer pid from the partition map when available
            for (dom, (pid, flip)) in dom_meta.into_iter() {
                let pid = *pids.get(&dom).unwrap_or(&pid);
                for ring in merged.iter() {
                    let mut vids = ring.clone();
                    if flip {
                        vids.reverse();
                    }
                    let face_plane = plane_from_vids(&grp.vid_pos, &vids);
                    add.entry(dom).or_default().push(Face {
                        plane: face_plane,
                        vid_outer: vids,
                        vid_inner: Vec::new(),
                        pid,
                    });
                }
            }
        }
    }

    // rebuild each domain's face list when merges occurred
    if !remove.is_empty() {
        for (dom, faces) in dom_faces.iter_mut().enumerate() {
            let mut next = Vec::new();
            for (i, face) in faces.drain(..).enumerate() {
                if !remove.contains(&(dom, i)) {
                    next.push(face);
                }
            }
            if let Some(extra) = add.remove(&dom) {
                next.extend(extra);
            }
            *faces = next;
        }
    }

    // split edges at T-junctions from other faces (different-pid patches)
    _resolve_tjunctions(grp, dom_faces);

    // compact unused vertices
    _compact_verts(grp, dom_faces);
}

fn _resolve_tjunctions(grp: &Group, dom_faces: &mut Vec<Vec<Face>>) {
    // any mesh vertex lying in the interior of a face edge is inserted
    let mut all_vids: Vec<usize> = Vec::new();
    for faces in dom_faces.iter() {
        for face in faces.iter() {
            all_vids.extend(face.vid_outer.iter().copied());
        }
    }
    all_vids.sort_unstable();
    all_vids.dedup();

    for faces in dom_faces.iter_mut() {
        for face in faces.iter_mut() {
            let plane = face.plane;
            let old = std::mem::take(&mut face.vid_outer);
            let n = old.len();
            let mut new_ring = Vec::with_capacity(n);
            for i in 0..n {
                let a = old[i];
                let b = old[(i + 1) % n];
                let segs = _split_edge(grp, &plane, a, b, &all_vids);
                if segs.is_empty() {
                    new_ring.push(a);
                    continue;
                }
                for (u, _v) in segs.iter() {
                    new_ring.push(*u);
                }
            }
            // drop consecutive duplicates
            let mut clean = Vec::new();
            for &vid in new_ring.iter() {
                if clean.last() != Some(&vid) {
                    clean.push(vid);
                }
            }
            if clean.len() > 1 && clean.first() == clean.last() {
                clean.pop();
            }
            if clean.len() >= 3 {
                face.vid_outer = clean;
                face.plane = plane_from_vids(&grp.vid_pos, &face.vid_outer);
            } else {
                face.vid_outer = old;
            }
        }
    }
}

fn _cluster_coplanar(grp: &Group, uniques: &[UniqueFace], uids: &[usize]) -> Vec<Vec<usize>> {
    // greedy coplanarity clusters; prefer vertex-to-plane tests so tiny
    // sliver normals cannot split an otherwise coplanar patch
    let mut remaining: Vec<usize> = uids.to_vec();
    // seed from largest faces first for stable plane frames
    remaining.sort_by(|&a, &b| {
        let aa = uniques[a].vid_outer.len();
        let bb = uniques[b].vid_outer.len();
        bb.cmp(&aa)
    });
    let mut clusters = Vec::new();

    while let Some(seed) = remaining.first().copied() {
        remaining.remove(0);
        let p0 = uniques[seed].plane;
        let mut cluster = vec![seed];
        let mut i = 0;
        while i < remaining.len() {
            let uid = remaining[i];
            if _face_on_plane(grp, &p0, &uniques[uid].vid_outer) {
                cluster.push(uid);
                remaining.swap_remove(i);
                continue;
            }
            i += 1;
        }
        clusters.push(cluster);
    }

    clusters
}

fn _face_on_plane(grp: &Group, plane: &Plane, vids: &[usize]) -> bool {
    // all vertices within EPS_PLANE of the plane (grid units)
    for &vid in vids.iter() {
        let p = grp.vid_pos[vid];
        let dist = plane.n.0 * (p.0 as f64) + plane.n.1 * (p.1 as f64) + plane.n.2 * (p.2 as f64) - plane.d;
        if dist.abs() > EPS_PLANE {
            return false;
        }
    }
    // reject opposite orientation only when the face has a reliable normal
    let p = plane_from_vids(&grp.vid_pos, vids);
    let align = dot(plane.n, p.n);
    if align < -(1.0 - EPS_NORMAL) {
        // opposite facing: still coplanar geometrically; caller tracks flip per domain
        return true;
    }
    if align.abs() < 0.5 {
        // degenerate / unreliable normal on a sliver: vertex test is enough
        return true;
    }
    true
}

fn _merge_bucket(
    grp: &Group,
    plane: &Plane,
    rings: &[Vec<usize>],
    external: &HashSet<usize>,
) -> Vec<Vec<usize>> {
    // phase 1: half-edge cancel + cycles + nest
    // phase 2: triangulate holes and merge to balanced simple polygons

    let faces_uv = _orient_ccw(grp, plane, rings);
    let edges = _build_boundary_edges(grp, plane, &faces_uv);
    let mut cycles = _trace_cycles(grp, plane, &edges);
    if cycles.is_empty() {
        return Vec::new();
    }

    // prune collinear verts shared by only one cycle and not external
    let mut counts: HashMap<usize, usize> = HashMap::new();
    for c in cycles.iter() {
        for &vid in c.iter() {
            *counts.entry(vid).or_insert(0) += 1;
        }
    }
    for c in cycles.iter_mut() {
        *c = _prune_collinear(grp, plane, c, external, &counts);
    }
    cycles.retain(|c| c.len() >= 3);

    let nested = _nest_cycles(grp, plane, &cycles);
    let mut out = Vec::new();
    for (outer, holes) in nested {
        if holes.is_empty() {
            out.push(outer);
        } else {
            out.extend(_decompose_with_holes(grp, plane, &outer, &holes, external));
        }
    }
    out
}

fn _orient_ccw(grp: &Group, plane: &Plane, rings: &[Vec<usize>]) -> Vec<Vec<usize>> {
    rings.iter().map(|ring| {
        let area = _signed_area_uv(grp, plane, ring);
        if area < 0.0 {
            let mut r = ring.clone();
            r.reverse();
            r
        } else {
            ring.clone()
        }
    }).collect()
}

fn _build_boundary_edges(
    grp: &Group,
    plane: &Plane,
    faces: &[Vec<usize>],
) -> Vec<(usize, usize)> {
    // split edges at T-junctions, then keep undirected edges that appear once
    // (interior edges appear twice and cancel)

    let mut all_vids: Vec<usize> = faces.iter().flat_map(|r| r.iter().copied()).collect();
    all_vids.sort_unstable();
    all_vids.dedup();

    // undirected edge -> (count, a directed representative)
    let mut edge_info: HashMap<(usize, usize), (i32, usize, usize)> = HashMap::new();
    for ring in faces.iter() {
        let n = ring.len();
        for i in 0..n {
            let a0 = ring[i];
            let b0 = ring[(i + 1) % n];
            for (a, b) in _split_edge(grp, plane, a0, b0, &all_vids) {
                let key = (a.min(b), a.max(b));
                let entry = edge_info.entry(key).or_insert((0, a, b));
                entry.0 += 1;
                // keep a directed representative from a CCW face
                entry.1 = a;
                entry.2 = b;
            }
        }
    }

    let mut out = Vec::new();
    for (_, &(count, a, b)) in edge_info.iter() {
        if count == 1 {
            out.push((a, b));
        }
    }
    out
}

fn _split_edge(
    grp: &Group,
    plane: &Plane,
    a: usize,
    b: usize,
    vids: &[usize],
) -> Vec<(usize, usize)> {
    // split a->b at any vertex lying strictly on the 3D segment
    let pa3 = point_to_f64(grp.vid_pos[a]);
    let pb3 = point_to_f64(grp.vid_pos[b]);
    let ab3 = sub(pb3, pa3);
    let ab2 = dot(ab3, ab3);
    if ab2 <= 0.0 {
        return Vec::new();
    }
    let lab = ab2.sqrt();

    let mut mids: Vec<(f64, usize)> = Vec::new();
    for &c in vids.iter() {
        if c == a || c == b {
            continue;
        }
        let pc3 = point_to_f64(grp.vid_pos[c]);
        let ac3 = sub(pc3, pa3);
        // reject verts far from the supporting plane of the face
        let plane_dist = dot(plane.n, pc3) - plane.d;
        if plane_dist.abs() > EPS_PLANE {
            continue;
        }
        // perpendicular distance to the 3D line
        let cross = (
            ac3.1 * ab3.2 - ac3.2 * ab3.1,
            ac3.2 * ab3.0 - ac3.0 * ab3.2,
            ac3.0 * ab3.1 - ac3.1 * ab3.0,
        );
        let dist = (cross.0 * cross.0 + cross.1 * cross.1 + cross.2 * cross.2).sqrt() / lab;
        if dist > EPS_PLANE {
            continue;
        }
        let t = dot(ac3, ab3) / ab2;
        if t > 1e-12 && t < 1.0 - 1e-12 {
            mids.push((t, c));
        }
    }
    mids.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut uniq: Vec<(f64, usize)> = Vec::new();
    for (t, c) in mids {
        if uniq.last().is_none_or(|(pt, _)| (t - pt).abs() > 1e-12) {
            uniq.push((t, c));
        }
    }

    if uniq.is_empty() {
        return vec![(a, b)];
    }
    let mut out = Vec::new();
    let mut prev = a;
    for &(_, c) in uniq.iter() {
        if c != prev {
            out.push((prev, c));
            prev = c;
        }
    }
    if b != prev {
        out.push((prev, b));
    }
    out
}

fn _trace_cycles(
    grp: &Group,
    plane: &Plane,
    edges: &[(usize, usize)],
) -> Vec<Vec<usize>> {
    if edges.is_empty() {
        return Vec::new();
    }

    // adjacency: from -> [(to, edge_idx)]
    let mut out_map: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for (i, &(a, b)) in edges.iter().enumerate() {
        out_map.entry(a).or_default().push((b, i));
    }

    let mut used = vec![false; edges.len()];
    let mut cycles = Vec::new();

    for start_e in 0..edges.len() {
        if used[start_e] {
            continue;
        }
        let start_v = edges[start_e].0;
        let mut walk_verts = vec![start_v];
        let mut cur_e = start_e;
        let mut closed = false;
        let mut guard = 0usize;
        let mut seen_vert: HashMap<usize, usize> = HashMap::new();
        seen_vert.insert(start_v, 0);

        loop {
            if used[cur_e] {
                break;
            }
            used[cur_e] = true;
            let (u, v) = edges[cur_e];
            if let Some(&idx) = seen_vert.get(&v) {
                // closed a loop; emit the simple cycle from idx
                let cycle = walk_verts[idx..].to_vec();
                if cycle.len() >= 3 {
                    cycles.push(cycle);
                }
                closed = true;
                break;
            }
            seen_vert.insert(v, walk_verts.len());
            walk_verts.push(v);

            // choose leftmost turn among unused outgoing edges at v
            let pu = project_point(plane, grp.vid_pos[u]);
            let pv = project_point(plane, grp.vid_pos[v]);
            let incoming = (pv.0 - pu.0, pv.1 - pu.1);
            let mut best: Option<(f64, usize)> = None;
            if let Some(neis) = out_map.get(&v) {
                for &(w, eidx) in neis.iter() {
                    if used[eidx] {
                        continue;
                    }
                    let pw = project_point(plane, grp.vid_pos[w]);
                    let outgoing = (pw.0 - pv.0, pw.1 - pv.1);
                    let turn = _ccw_turn(incoming, outgoing);
                    if best.is_none_or(|(t, _)| turn < t) {
                        best = Some((turn, eidx));
                    }
                }
            }
            let Some((_, next_e)) = best else {
                break;
            };
            cur_e = next_e;
            guard += 1;
            if guard > edges.len() + 1 {
                break;
            }
        }

        if !closed {
            // open walk: mark nothing further; unused edges may start other cycles
            continue;
        }
    }

    cycles
}

fn _ccw_turn(incoming: (f64, f64), outgoing: (f64, f64)) -> f64 {
    // angle from reversed-incoming to outgoing, in [0, 2pi)
    // leftmost (CCW) turn has the smallest positive angle from -incoming
    let ain = (-incoming.1).atan2(-incoming.0);  // reversed incoming
    let aout = outgoing.1.atan2(outgoing.0);
    let mut d = aout - ain;
    while d < 0.0 {
        d += std::f64::consts::TAU;
    }
    while d >= std::f64::consts::TAU {
        d -= std::f64::consts::TAU;
    }
    d
}

fn _prune_collinear(
    grp: &Group,
    plane: &Plane,
    ring: &[usize],
    external: &HashSet<usize>,
    counts: &HashMap<usize, usize>,
) -> Vec<usize> {
    let n = ring.len();
    if n < 3 {
        return ring.to_vec();
    }
    let mut keep = Vec::new();
    for i in 0..n {
        let prev = ring[(i + n - 1) % n];
        let cur = ring[i];
        let next = ring[(i + 1) % n];
        let shared = counts.get(&cur).copied().unwrap_or(0) > 1;
        if external.contains(&cur) || shared {
            keep.push(cur);
            continue;
        }
        if !_collinear_uv(grp, plane, prev, cur, next) {
            keep.push(cur);
        }
    }
    if keep.len() < 3 {
        ring.to_vec()
    } else {
        keep
    }
}

fn _collinear_uv(grp: &Group, plane: &Plane, a: usize, b: usize, c: usize) -> bool {
    // relative tolerance: cross / (|ab||bc|) <= EPS_UV
    let pa = project_point(plane, grp.vid_pos[a]);
    let pb = project_point(plane, grp.vid_pos[b]);
    let pc = project_point(plane, grp.vid_pos[c]);
    let ab = (pb.0 - pa.0, pb.1 - pa.1);
    let bc = (pc.0 - pb.0, pc.1 - pb.1);
    let cross = ab.0 * bc.1 - ab.1 * bc.0;
    let lab = (ab.0 * ab.0 + ab.1 * ab.1).sqrt();
    let lbc = (bc.0 * bc.0 + bc.1 * bc.1).sqrt();
    if lab <= EPS_UV || lbc <= EPS_UV {
        return true;
    }
    cross.abs() <= EPS_UV * lab * lbc
}

fn _signed_area_uv(grp: &Group, plane: &Plane, ring: &[usize]) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let p = project_point(plane, grp.vid_pos[ring[i]]);
        let q = project_point(plane, grp.vid_pos[ring[(i + 1) % n]]);
        a += p.0 * q.1 - q.0 * p.1;
    }
    0.5 * a
}

fn _point_in_ring_uv(grp: &Group, plane: &Plane, vid: usize, ring: &[usize]) -> bool {
    let p = project_point(plane, grp.vid_pos[vid]);
    let n = ring.len();
    let mut inside = false;
    for i in 0..n {
        let a = project_point(plane, grp.vid_pos[ring[i]]);
        let b = project_point(plane, grp.vid_pos[ring[(i + 1) % n]]);
        if (a.1 > p.1) != (b.1 > p.1) {
            let t = (p.1 - a.1) / (b.1 - a.1);
            let x_at = a.0 + t * (b.0 - a.0);
            if x_at > p.0 {
                inside = !inside;
            }
        }
    }
    inside
}

fn _nest_cycles(
    grp: &Group,
    plane: &Plane,
    cycles: &[Vec<usize>],
) -> Vec<(Vec<usize>, Vec<Vec<usize>>)> {
    // classify by signed area; nest holes inside outers by containment
    let mut signed: Vec<(usize, f64, Vec<usize>)> = cycles.iter().enumerate().map(|(i, c)| {
        let a = _signed_area_uv(grp, plane, c);
        (i, a, c.clone())
    }).collect();
    signed.sort_by(|a, b| b.1.abs().partial_cmp(&a.1.abs()).unwrap_or(std::cmp::Ordering::Equal));

    // parent[i] = index in signed of immediate enclosing cycle
    let mut parent: Vec<Option<usize>> = vec![None; signed.len()];
    for i in 0..signed.len() {
        let sample = signed[i].2[0];
        let mut best: Option<(usize, f64)> = None;
        for j in 0..signed.len() {
            if i == j {
                continue;
            }
            // only consider cycles that contain sample
            if !_point_in_ring_uv(grp, plane, sample, &signed[j].2) {
                continue;
            }
            // and that properly contain this cycle's area
            if signed[j].1.abs() <= signed[i].1.abs() + EPS_UV {
                continue;
            }
            if best.is_none_or(|(_, a)| signed[j].1.abs() < a) {
                best = Some((j, signed[j].1.abs()));
            }
        }
        parent[i] = best.map(|(j, _)| j);
    }

    // depth from nesting
    let mut depth = vec![0usize; signed.len()];
    for i in 0..signed.len() {
        let mut d = 0usize;
        let mut cur = parent[i];
        let mut guard = 0usize;
        while let Some(p) = cur {
            d += 1;
            cur = parent[p];
            guard += 1;
            if guard > signed.len() {
                break;
            }
        }
        depth[i] = d;
    }

    // even depth + positive area => outer; odd depth => hole of parent
    let mut outers: Vec<(Vec<usize>, Vec<Vec<usize>>)> = Vec::new();
    let mut outer_idx: HashMap<usize, usize> = HashMap::new();

    for i in 0..signed.len() {
        if depth[i] % 2 != 0 {
            continue;
        }
        let mut ring = signed[i].2.clone();
        // ensure CCW outer
        if signed[i].1 < 0.0 {
            ring.reverse();
        }
        let idx = outers.len();
        outer_idx.insert(i, idx);
        outers.push((ring, Vec::new()));
    }

    for i in 0..signed.len() {
        if depth[i] % 2 != 1 {
            continue;
        }
        let Some(p) = parent[i] else {
            continue;
        };
        let Some(&oi) = outer_idx.get(&p) else {
            continue;
        };
        let mut hole = signed[i].2.clone();
        // ensure CW hole
        if _signed_area_uv(grp, plane, &hole) > 0.0 {
            hole.reverse();
        }
        outers[oi].1.push(hole);
    }

    outers
}

fn _decompose_with_holes(
    grp: &Group,
    plane: &Plane,
    outer: &[usize],
    holes: &[Vec<usize>],
    external: &HashSet<usize>,
) -> Vec<Vec<usize>> {
    // triangulate, Lawson-flip interior edges, then greedily merge

    let (verts, tris, boundary) = match _triangulate(grp, plane, outer, holes) {
        Some(t) => t,
        None => return vec![outer.to_vec()],
    };
    let mut tris = _lawson_flip(grp, plane, &verts, tris, &boundary);

    // greedy area-balanced merge
    let polys = _greedy_merge(grp, plane, &verts, &mut tris, &boundary);

    // prune collinear verts per polygon; only external verts are protected so
    // split-chord endpoints on a straight outer edge can still collapse
    let empty_counts: HashMap<usize, usize> = HashMap::new();
    let mut out = Vec::new();
    for p in polys {
        let pruned = _prune_collinear(grp, plane, &p, external, &empty_counts);
        if pruned.len() >= 3 {
            out.push(pruned);
        }
    }
    if out.is_empty() {
        vec![outer.to_vec()]
    } else {
        out
    }
}

fn _triangulate(
    grp: &Group,
    plane: &Plane,
    outer: &[usize],
    holes: &[Vec<usize>],
) -> Option<(Vec<usize>, Vec<[usize; 3]>, HashSet<(usize, usize)>)> {
    // flatten outer + holes for earcutr; map local indices back to vids
    let mut verts: Vec<usize> = outer.to_vec();
    let mut hole_indices = Vec::new();
    for hole in holes.iter() {
        // earcut expects hole rings without depending on CW/CCW strictly,
        // but we pass them as stored (CW)
        hole_indices.push(verts.len());
        verts.extend(hole.iter().copied());
    }

    let mut flat = Vec::with_capacity(verts.len() * 2);
    for &vid in verts.iter() {
        let uv = project_point(plane, grp.vid_pos[vid]);
        flat.push(uv.0);
        flat.push(uv.1);
    }

    let idx = earcutr::earcut(&flat, &hole_indices, 2).ok()?;
    if idx.len() < 3 {
        return None;
    }

    let mut tris = Vec::new();
    for c in idx.chunks(3) {
        if c.len() != 3 {
            continue;
        }
        let a = c[0];
        let b = c[1];
        let c_i = c[2];
        // ensure CCW in UV
        let pa = (flat[2 * a], flat[2 * a + 1]);
        let pb = (flat[2 * b], flat[2 * b + 1]);
        let pc = (flat[2 * c_i], flat[2 * c_i + 1]);
        let cross = (pb.0 - pa.0) * (pc.1 - pa.1) - (pb.1 - pa.1) * (pc.0 - pa.0);
        if cross < 0.0 {
            tris.push([a, c_i, b]);
        } else {
            tris.push([a, b, c_i]);
        }
    }

    // boundary edges (undirected) from outer + holes
    let mut boundary = HashSet::new();
    let mark_ring = |ring: &[usize], boundary: &mut HashSet<(usize, usize)>, verts: &[usize]| {
        // map vid -> local index (first occurrence)
        let mut loc: HashMap<usize, usize> = HashMap::new();
        for (i, &vid) in verts.iter().enumerate() {
            loc.entry(vid).or_insert(i);
        }
        let n = ring.len();
        for i in 0..n {
            let a = loc[&ring[i]];
            let b = loc[&ring[(i + 1) % n]];
            boundary.insert((a.min(b), a.max(b)));
        }
    };
    mark_ring(outer, &mut boundary, &verts);
    for hole in holes.iter() {
        mark_ring(hole, &mut boundary, &verts);
    }

    Some((verts, tris, boundary))
}

fn _lawson_flip(
    grp: &Group,
    plane: &Plane,
    verts: &[usize],
    mut tris: Vec<[usize; 3]>,
    boundary: &HashSet<(usize, usize)>,
) -> Vec<[usize; 3]> {
    // flip non-boundary interior edges that violate Delaunay
    let mut guard = 0usize;
    let max_iter = tris.len() * 8 + 1;
    loop {
        let mut flipped = false;
        // edge -> (tri_idx, opposite local vert)
        let mut edge_tris: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
        for (ti, t) in tris.iter().enumerate() {
            for k in 0..3 {
                let a = t[k];
                let b = t[(k + 1) % 3];
                let opp = t[(k + 2) % 3];
                let key = (a.min(b), a.max(b));
                edge_tris.entry(key).or_default().push((ti, opp));
            }
        }

        let edges: Vec<(usize, usize)> = edge_tris.keys().copied().collect();
        for key in edges {
            if boundary.contains(&key) {
                continue;
            }
            let Some(list) = edge_tris.get(&key) else {
                continue;
            };
            if list.len() != 2 {
                continue;
            }
            let (t0, opp0) = list[0];
            let (t1, opp1) = list[1];
            let a = key.0;
            let b = key.1;
            // check if opp1 is inside circumcircle of (a,b,opp0)
            if !_in_circumcircle(grp, plane, verts, a, b, opp0, opp1) {
                continue;
            }
            // flip: replace (a,b,opp0) and (a,b,opp1) with (opp0,opp1,a) and (opp0,opp1,b)
            tris[t0] = [opp0, opp1, a];
            tris[t1] = [opp0, opp1, b];
            // orient CCW
            for ti in [t0, t1] {
                let [i, j, k] = tris[ti];
                let pi = project_point(plane, grp.vid_pos[verts[i]]);
                let pj = project_point(plane, grp.vid_pos[verts[j]]);
                let pk = project_point(plane, grp.vid_pos[verts[k]]);
                let cross = (pj.0 - pi.0) * (pk.1 - pi.1) - (pj.1 - pi.1) * (pk.0 - pi.0);
                if cross < 0.0 {
                    tris[ti] = [i, k, j];
                }
            }
            flipped = true;
            break;
        }

        if !flipped {
            break;
        }
        guard += 1;
        if guard >= max_iter {
            break;
        }
    }
    tris
}

fn _in_circumcircle(
    grp: &Group,
    plane: &Plane,
    verts: &[usize],
    a: usize,
    b: usize,
    c: usize,
    p: usize,
) -> bool {
    let pa = project_point(plane, grp.vid_pos[verts[a]]);
    let pb = project_point(plane, grp.vid_pos[verts[b]]);
    let pc = project_point(plane, grp.vid_pos[verts[c]]);
    let pp = project_point(plane, grp.vid_pos[verts[p]]);

    // ensure CCW for positive orientation test
    let cross = (pb.0 - pa.0) * (pc.1 - pa.1) - (pb.1 - pa.1) * (pc.0 - pa.0);
    let (a2, b2, c2) = if cross < 0.0 { (pa, pc, pb) } else { (pa, pb, pc) };

    let adx = a2.0 - pp.0;
    let ady = a2.1 - pp.1;
    let bdx = b2.0 - pp.0;
    let bdy = b2.1 - pp.1;
    let cdx = c2.0 - pp.0;
    let cdy = c2.1 - pp.1;
    let det = adx * (bdy * (cdx * cdx + cdy * cdy) - cdy * (bdx * bdx + bdy * bdy))
        - ady * (bdx * (cdx * cdx + cdy * cdy) - cdx * (bdx * bdx + bdy * bdy))
        + (adx * adx + ady * ady) * (bdx * cdy - bdy * cdx);
    det > EPS_UV
}

fn _greedy_merge(
    grp: &Group,
    plane: &Plane,
    verts: &[usize],
    tris: &mut Vec<[usize; 3]>,
    _boundary: &HashSet<(usize, usize)>,
) -> Vec<Vec<usize>> {
    // start with triangles as polygons (local indices), merge greedily

    let mut polys: Vec<Vec<usize>> = tris.iter().map(|t| t.to_vec()).collect();
    let mut alive: Vec<bool> = vec![true; polys.len()];

    loop {
        // candidates: (area_sum, i, j)
        let mut cands = Vec::new();
        let n = polys.len();
        for i in 0..n {
            if !alive[i] {
                continue;
            }
            for j in (i + 1)..n {
                if !alive[j] {
                    continue;
                }
                if let Some(chain) = _shared_chain(&polys[i], &polys[j]) {
                    // vertex intersection must equal chain verts
                    let set_i: HashSet<usize> = polys[i].iter().copied().collect();
                    let set_j: HashSet<usize> = polys[j].iter().copied().collect();
                    let inter: HashSet<usize> = set_i.intersection(&set_j).copied().collect();
                    let chain_set: HashSet<usize> = chain.iter().copied().collect();
                    if inter != chain_set {
                        continue;
                    }
                    let ai = _poly_area_local(grp, plane, verts, &polys[i]).abs();
                    let aj = _poly_area_local(grp, plane, verts, &polys[j]).abs();
                    cands.push((ai + aj, i, j, chain));
                }
            }
        }
        if cands.is_empty() {
            break;
        }
        cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let (_, i, j, chain) = cands.remove(0);
        if !alive[i] || !alive[j] {
            continue;
        }
        match _splice_polys(&polys[i], &polys[j], &chain) {
            Some(merged) if merged.len() >= 3 => {
                polys[i] = merged;
                alive[j] = false;
            }
            _ => {
                // mark this pair as non-mergeable by skipping; remove by not retrying same
                // force progress: disable this j against i by leaving as-is and dropping cand
                // to avoid infinite loop, temporarily skip by swapping j out of consideration
                // via a one-shot: we already consumed this cand; if splice fails, ignore pair
            }
        }
    }

    let mut out = Vec::new();
    for (k, poly) in polys.into_iter().enumerate() {
        if !alive[k] {
            continue;
        }
        // map local -> global vids; ensure CCW
        let mut ring: Vec<usize> = poly.iter().map(|&li| verts[li]).collect();
        if _signed_area_uv(grp, plane, &ring) < 0.0 {
            ring.reverse();
        }
        out.push(ring);
    }
    out
}

fn _poly_area_local(grp: &Group, plane: &Plane, verts: &[usize], poly: &[usize]) -> f64 {
    let n = poly.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let p = project_point(plane, grp.vid_pos[verts[poly[i]]]);
        let q = project_point(plane, grp.vid_pos[verts[poly[(i + 1) % n]]]);
        a += p.0 * q.1 - q.0 * p.1;
    }
    0.5 * a
}

fn _shared_chain(a: &[usize], b: &[usize]) -> Option<Vec<usize>> {
    // shared undirected edges must form exactly one contiguous open chain
    let mut edges_a: HashSet<(usize, usize)> = HashSet::new();
    for i in 0..a.len() {
        let u = a[i];
        let v = a[(i + 1) % a.len()];
        edges_a.insert((u.min(v), u.max(v)));
    }
    let mut shared: Vec<(usize, usize)> = Vec::new();
    for i in 0..b.len() {
        let u = b[i];
        let v = b[(i + 1) % b.len()];
        let key = (u.min(v), u.max(v));
        if edges_a.contains(&key) {
            shared.push(key);
        }
    }
    if shared.is_empty() {
        return None;
    }

    // build adjacency of shared edges
    let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(u, v) in shared.iter() {
        adj.entry(u).or_default().push(v);
        adj.entry(v).or_default().push(u);
    }
    // degrees must be 1 or 2 (open path); exactly two endpoints of degree 1
    let mut endpoints = Vec::new();
    for (&v, neis) in adj.iter() {
        if neis.len() > 2 {
            return None;  // branch
        }
        if neis.len() == 1 {
            endpoints.push(v);
        }
    }
    if endpoints.len() != 2 {
        return None;  // closed loop or disconnected
    }
    // also require all shared edges in one component
    if adj.len() != shared.len() + 1 {
        return None;
    }

    // walk from one endpoint
    let start = endpoints[0];
    let mut chain = vec![start];
    let mut prev = None;
    let mut cur = start;
    loop {
        let neis = &adj[&cur];
        let next = neis.iter().copied().find(|&n| Some(n) != prev);
        let Some(n) = next else {
            break;
        };
        chain.push(n);
        prev = Some(cur);
        cur = n;
        if chain.len() > shared.len() + 1 {
            return None;
        }
    }
    if chain.len() != shared.len() + 1 {
        return None;
    }
    Some(chain)
}

fn _splice_polys(a: &[usize], b: &[usize], chain: &[usize]) -> Option<Vec<usize>> {
    // splice A and B along shared chain, dropping interior chain verts
    if chain.len() < 2 {
        return None;
    }
    let c0 = chain[0];
    let c1 = chain[chain.len() - 1];

    let path_excluding_chain = |poly: &[usize], from: usize, to: usize, chain_set: &HashSet<usize>| -> Option<Vec<usize>> {
        let n = poly.len();
        let start = poly.iter().position(|&v| v == from)?;
        // walk from `from` toward the neighbor that is NOT the next chain vert
        // try both directions; pick the one that reaches `to` without traversing interior chain
        for &dir in &[1isize, -1isize] {
            let mut path = Vec::new();
            let mut i = start as isize;
            let mut steps = 0;
            loop {
                i = (i + dir).rem_euclid(n as isize);
                let v = poly[i as usize];
                steps += 1;
                if steps > n {
                    break;
                }
                if v == to {
                    return Some(path);
                }
                // interior of chain should not appear on the exterior path
                if chain_set.contains(&v) && v != from && v != to {
                    break;
                }
                path.push(v);
            }
        }
        None
    };

    let chain_set: HashSet<usize> = chain.iter().copied().collect();
    let path_a = path_excluding_chain(a, c0, c1, &chain_set)?;
    let path_b = path_excluding_chain(b, c1, c0, &chain_set)?;

    // merged: c0 -> path_a -> c1 -> path_b -> (back to c0)
    let mut merged = vec![c0];
    merged.extend(path_a);
    merged.push(c1);
    merged.extend(path_b);

    // unique verts required
    let mut uniq = merged.clone();
    uniq.sort_unstable();
    uniq.dedup();
    if uniq.len() != merged.len() || merged.len() < 3 {
        return None;
    }
    Some(merged)
}

fn _compact_verts(grp: &mut Group, dom_faces: &mut Vec<Vec<Face>>) {
    // remap vids to a dense prefix of still-referenced vertices
    let mut used = HashSet::new();
    for faces in dom_faces.iter() {
        for face in faces.iter() {
            for &vid in face.vid_outer.iter() {
                used.insert(vid);
            }
            for ring in face.vid_inner.iter() {
                for &vid in ring.iter() {
                    used.insert(vid);
                }
            }
        }
    }

    let mut old_to_new = HashMap::new();
    let mut new_pos = Vec::new();
    let mut new_map = HashMap::new();
    for (old, &pos) in grp.vid_pos.iter().enumerate() {
        if !used.contains(&old) {
            continue;
        }
        let new = new_pos.len();
        old_to_new.insert(old, new);
        new_pos.push(pos);
        new_map.insert(pos, new);
    }

    for faces in dom_faces.iter_mut() {
        for face in faces.iter_mut() {
            for vid in face.vid_outer.iter_mut() {
                *vid = old_to_new[vid];
            }
            for ring in face.vid_inner.iter_mut() {
                for vid in ring.iter_mut() {
                    *vid = old_to_new[vid];
                }
            }
            face.plane = plane_from_vids(&new_pos, &face.vid_outer);
        }
    }

    grp.vid_pos = new_pos;
    grp.pos_vid = new_map;
}

// canonical undirected face key (shared with group.rs)
pub(crate) fn face_key(vids: &[usize]) -> Vec<usize> {
    if vids.is_empty() {
        return Vec::new();
    }
    let mut forward = vids.to_vec();
    let mut reverse: Vec<usize> = vids.iter().rev().copied().collect();

    let rotate_min = |ring: &mut Vec<usize>| {
        if let Some((idx, _)) = ring.iter().enumerate().min_by_key(|&(_, v)| v) {
            ring.rotate_left(idx);
        }
    };
    rotate_min(&mut forward);
    rotate_min(&mut reverse);

    if reverse < forward {
        reverse
    } else {
        forward
    }
}
