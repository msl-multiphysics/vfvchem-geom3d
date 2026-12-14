use crate::base::prelude::*;

const EPS: f64 = 1e-9;

// float polygon used during planar splits (grid units)
#[derive(Clone, Default)]
pub struct Poly3 {
    pub vert_pos: Vec<(f64, f64, f64)>,
}

impl Poly3 {
    pub fn from_face(geom: &Geometry, face: &Face) -> Self {
        // convert quantized verts to world coordinates for robust float geometry
        let h = geom.res;
        let vert_pos = face.vid_outer.iter().map(|&vid| {
            let p = geom.vid_pos[vid];
            (p.0 as f64 * h, p.1 as f64 * h, p.2 as f64 * h)
        }).collect();
        let _ = &face.vid_inner;
        Poly3 { vert_pos }
    }

    pub fn area(&self) -> f64 {
        if self.vert_pos.len() < 3 {
            return 0.0;
        }
        let a = self.vert_pos[0];
        self.vert_pos[1..].windows(2).map(|pair| {
            let b = pair[0];
            let c = pair[1];
            let u = sub(b, a);
            let v = sub(c, a);
            let cr = cross(u, v);
            0.5 * (cr.0 * cr.0 + cr.1 * cr.1 + cr.2 * cr.2).sqrt()
        }).sum()
    }

    pub fn normal(&self) -> (f64, f64, f64) {
        let mut nx = 0.0;
        let mut ny = 0.0;
        let mut nz = 0.0;
        let n = self.vert_pos.len();
        for i in 0..n {
            let a = self.vert_pos[i];
            let b = self.vert_pos[(i + 1) % n];
            nx += (a.1 - b.1) * (a.2 + b.2);
            ny += (a.2 - b.2) * (a.0 + b.0);
            nz += (a.0 - b.0) * (a.1 + b.1);
        }
        normalize((nx, ny, nz))
    }

    pub fn center(&self) -> (f64, f64, f64) {
        let n = self.vert_pos.len() as f64;
        let (x, y, z) = self.vert_pos.iter().fold((0.0, 0.0, 0.0), |s, p| {
            (s.0 + p.0, s.1 + p.1, s.2 + p.2)
        });
        (x / n, y / n, z / n)
    }

    pub fn reverse(&self) -> Self {
        let mut vert_pos = self.vert_pos.clone();
        vert_pos.reverse();
        Poly3 { vert_pos }
    }

    pub fn plane_offset(&self) -> f64 {
        let n = self.normal();
        let p = self.vert_pos.first().copied().unwrap_or((0.0, 0.0, 0.0));
        dot(n, p)
    }

    pub fn frame(&self) -> ( (f64,f64,f64), (f64,f64,f64), (f64,f64,f64), (f64,f64,f64) ) {
        // (origin, u, v, normal)
        let normal = self.normal();
        let origin = self.vert_pos.first().copied().unwrap_or((0.0, 0.0, 0.0));
        let helper = if normal.0.abs() < 0.9 { (1.0, 0.0, 0.0) } else { (0.0, 1.0, 0.0) };
        let u = normalize(cross(helper, normal));
        let v = cross(normal, u);
        (origin, u, v, normal)
    }

    pub fn project(&self, origin: (f64,f64,f64), u: (f64,f64,f64), v: (f64,f64,f64), p: (f64,f64,f64)) -> (f64, f64) {
        let d = sub(p, origin);
        (dot(d, u), dot(d, v))
    }

    pub fn unproject(&self, origin: (f64,f64,f64), u: (f64,f64,f64), v: (f64,f64,f64), uv: (f64, f64)) -> (f64, f64, f64) {
        add(origin, add(scale(u, uv.0), scale(v, uv.1)))
    }

    pub fn project_all(&self, origin: (f64,f64,f64), u: (f64,f64,f64), v: (f64,f64,f64)) -> Vec<(f64, f64)> {
        self.vert_pos.iter().map(|&p| self.project(origin, u, v, p)).collect()
    }

    pub fn coplanar_with(&self, other: &Poly3, tol: f64) -> bool {
        let n1 = self.normal();
        let n2 = other.normal();
        if (dot(n1, n2).abs() - 1.0).abs() > 1e-8 {
            return false;
        }
        let p = other.vert_pos.first().copied().unwrap_or((0.0, 0.0, 0.0));
        (dot(n1, p) - self.plane_offset()).abs() <= tol
    }
}

pub fn point_in_poly(p: (f64, f64), poly: &[(f64, f64)]) -> bool {
    let n = poly.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let (px, py) = p;
    for i in 0..n {
        let (x0, y0) = poly[i];
        let (x1, y1) = poly[(i + 1) % n];
        if (y0 > py) != (y1 > py) {
            let t = (py - y0) / (y1 - y0);
            let x_at = x0 + t * (x1 - x0);
            if x_at > px {
                inside = !inside;
            }
        }
    }
    inside
}

pub fn poly_area2(ring: &[(f64, f64)]) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let p = ring[i];
        let q = ring[(i + 1) % n];
        a += p.0 * q.1 - q.0 * p.1;
    }
    0.5 * a
}

pub fn dedup_ring2(mut ring: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    if ring.is_empty() {
        return ring;
    }
    let mut out = Vec::new();
    for p in ring.drain(..) {
        if out.last().is_none_or(|q: &(f64, f64)| (q.0 - p.0).abs() > EPS || (q.1 - p.1).abs() > EPS) {
            out.push(p);
        }
    }
    if out.len() >= 2 {
        let first = out[0];
        let last = *out.last().unwrap();
        if (first.0 - last.0).abs() <= EPS && (first.1 - last.1).abs() <= EPS {
            out.pop();
        }
    }
    out
}

fn clip_halfplane(poly: &[(f64, f64)], a: (f64, f64), b: (f64, f64), keep_left: bool) -> Vec<(f64, f64)> {
    if poly.is_empty() {
        return Vec::new();
    }
    let dx = b.0 - a.0;
    let dy = b.1 - a.1;
    let inside = |p: (f64, f64)| {
        let s = dx * (p.1 - a.1) - dy * (p.0 - a.0);
        if keep_left { s >= -EPS } else { s <= EPS }
    };
    let intersect = |p: (f64, f64), q: (f64, f64)| {
        let sp = dx * (p.1 - a.1) - dy * (p.0 - a.0);
        let sq = dx * (q.1 - a.1) - dy * (q.0 - a.0);
        let t = sp / (sp - sq);
        (p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1))
    };

    let mut out = Vec::new();
    for i in 0..poly.len() {
        let cur = poly[i];
        let prev = poly[(i + poly.len() - 1) % poly.len()];
        let cur_in = inside(cur);
        let prev_in = inside(prev);
        if cur_in {
            if !prev_in {
                out.push(intersect(prev, cur));
            }
            out.push(cur);
        } else if prev_in {
            out.push(intersect(prev, cur));
        }
    }
    dedup_ring2(out)
}

fn split_poly_by_line(poly: &[(f64, f64)], a: (f64, f64), b: (f64, f64)) -> (Vec<(f64, f64)>, Vec<(f64, f64)>) {
    let dx = b.0 - a.0;
    let dy = b.1 - a.1;
    if dx * dx + dy * dy <= EPS * EPS {
        return (poly.to_vec(), Vec::new());
    }
    let side = |p: (f64, f64)| dx * (p.1 - a.1) - dy * (p.0 - a.0);
    let has_pos = poly.iter().any(|&p| side(p) > 1e-10);
    let has_neg = poly.iter().any(|&p| side(p) < -1e-10);
    if !has_pos || !has_neg {
        return (poly.to_vec(), Vec::new());
    }
    let left = clip_halfplane(poly, a, b, true);
    let right = clip_halfplane(poly, a, b, false);
    if left.len() < 3 || right.len() < 3 {
        return (poly.to_vec(), Vec::new());
    }
    if poly_area2(&left).abs() <= EPS || poly_area2(&right).abs() <= EPS {
        return (poly.to_vec(), Vec::new());
    }
    (left, right)
}

pub fn split_poly_by_segment(face: &Poly3, a: (f64, f64, f64), b: (f64, f64, f64)) -> Vec<Poly3> {
    let (origin, u, v, normal) = face.frame();
    let poly = face.project_all(origin, u, v);
    let ua = face.project(origin, u, v, a);
    let ub = face.project(origin, u, v, b);
    let (left, right) = split_poly_by_line(&poly, ua, ub);
    let mut out = Vec::new();
    for ring in [left, right] {
        if ring.len() < 3 || poly_area2(&ring).abs() <= EPS {
            continue;
        }
        let mut vert_pos: Vec<(f64, f64, f64)> = ring.iter().map(|&uv| face.unproject(origin, u, v, uv)).collect();
        let candidate = Poly3 { vert_pos: vert_pos.clone() };
        if dot(candidate.normal(), normal) < 0.0 {
            vert_pos.reverse();
        }
        out.push(Poly3 { vert_pos });
    }
    if out.is_empty() {
        vec![face.clone()]
    } else {
        out
    }
}

fn clip_line_to_poly(p0: (f64, f64, f64), dir: (f64, f64, f64), face: &Poly3) -> Option<(f64, f64)> {
    let (origin, u, v, _) = face.frame();
    let poly = face.project_all(origin, u, v);
    let q0 = face.project(origin, u, v, p0);
    let q1 = face.project(origin, u, v, add(p0, dir));
    let d2 = (q1.0 - q0.0, q1.1 - q0.1);
    if d2.0 * d2.0 + d2.1 * d2.1 <= EPS * EPS {
        return None;
    }

    let mut ts = Vec::new();
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let e = (b.0 - a.0, b.1 - a.1);
        let denom = d2.0 * e.1 - d2.1 * e.0;
        if denom.abs() <= EPS {
            continue;
        }
        let ap = (a.0 - q0.0, a.1 - q0.1);
        let t = (ap.0 * e.1 - ap.1 * e.0) / denom;
        let uu = (ap.0 * d2.1 - ap.1 * d2.0) / denom;
        if uu >= -EPS && uu <= 1.0 + EPS {
            ts.push(t);
        }
    }
    if ts.is_empty() {
        return None;
    }
    ts.sort_by(|a, b| a.total_cmp(b));
    let mut uniq = Vec::new();
    for t in ts {
        if uniq.last().is_none_or(|p: &f64| (t - p).abs() > 1e-10) {
            uniq.push(t);
        }
    }
    if uniq.len() < 2 {
        return None;
    }
    let t0 = uniq[0];
    let t1 = *uniq.last().unwrap();
    if t1 - t0 <= EPS {
        return None;
    }
    let mid = (q0.0 + 0.5 * (t0 + t1) * d2.0, q0.1 + 0.5 * (t0 + t1) * d2.1);
    if !point_in_poly(mid, &poly) {
        for w in uniq.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            if tb - ta <= EPS {
                continue;
            }
            let m = (q0.0 + 0.5 * (ta + tb) * d2.0, q0.1 + 0.5 * (ta + tb) * d2.1);
            if point_in_poly(m, &poly) {
                return Some((ta, tb));
            }
        }
        return None;
    }
    Some((t0, t1))
}

pub fn face_intersection_segment(a: &Poly3, b: &Poly3) -> Option<((f64, f64, f64), (f64, f64, f64))> {
    let na = a.normal();
    let nb = b.normal();
    let dir = cross(na, nb);
    let dir_len = (dir.0 * dir.0 + dir.1 * dir.1 + dir.2 * dir.2).sqrt();
    if dir_len <= EPS {
        return None;
    }
    let dir = (dir.0 / dir_len, dir.1 / dir_len, dir.2 / dir_len);

    let da = a.plane_offset();
    let db = b.plane_offset();
    let abs = (dir.0.abs(), dir.1.abs(), dir.2.abs());
    let p0 = if abs.2 >= abs.0 && abs.2 >= abs.1 {
        let det = na.0 * nb.1 - na.1 * nb.0;
        if det.abs() <= EPS { return None; }
        let x = (da * nb.1 - db * na.1) / det;
        let y = (na.0 * db - nb.0 * da) / det;
        (x, y, 0.0)
    } else if abs.1 >= abs.0 {
        let det = na.0 * nb.2 - na.2 * nb.0;
        if det.abs() <= EPS { return None; }
        let x = (da * nb.2 - db * na.2) / det;
        let z = (na.0 * db - nb.0 * da) / det;
        (x, 0.0, z)
    } else {
        let det = na.1 * nb.2 - na.2 * nb.1;
        if det.abs() <= EPS { return None; }
        let y = (da * nb.2 - db * na.2) / det;
        let z = (na.1 * db - nb.1 * da) / det;
        (0.0, y, z)
    };
    let p0 = {
        let p1 = sub(p0, scale(na, dot(na, p0) - da));
        sub(p1, scale(nb, dot(nb, p1) - db))
    };

    let ia = clip_line_to_poly(p0, dir, a)?;
    let ib = clip_line_to_poly(p0, dir, b)?;
    let t0 = ia.0.max(ib.0);
    let t1 = ia.1.min(ib.1);
    if t1 - t0 <= EPS {
        return None;
    }
    Some((
        add(p0, scale(dir, t0)),
        add(p0, scale(dir, t1)),
    ))
}

pub fn clip_segment_to_poly(
    a: (f64, f64, f64),
    b: (f64, f64, f64),
    face: &Poly3,
) -> Option<((f64, f64, f64), (f64, f64, f64))> {
    let dir = sub(b, a);
    let len = (dir.0 * dir.0 + dir.1 * dir.1 + dir.2 * dir.2).sqrt();
    if len <= EPS {
        return None;
    }
    let dir_n = (dir.0 / len, dir.1 / len, dir.2 / len);
    let (t0, t1) = clip_line_to_poly(a, dir_n, face)?;
    let ta = t0.max(0.0);
    let tb = t1.min(len);
    if tb - ta <= 1e-9 {
        return None;
    }
    Some((add(a, scale(dir_n, ta)), add(a, scale(dir_n, tb))))
}

pub fn split_piece_by_cutter(piece: &Poly3, cutter: &Poly3) -> Vec<Poly3> {
    // coplanarity in world units: a few grid steps
    let tol = 1e-8;
    if piece.coplanar_with(cutter, tol) {
        let mut pieces = vec![piece.clone()];
        let n = cutter.vert_pos.len();
        for i in 0..n {
            let a = cutter.vert_pos[i];
            let b = cutter.vert_pos[(i + 1) % n];
            let Some((ca, cb)) = clip_segment_to_poly(a, b, piece) else {
                continue;
            };
            let mut next = Vec::new();
            for p in pieces {
                next.extend(split_poly_by_segment(&p, ca, cb));
            }
            pieces = next;
        }
        pieces
    } else if let Some((a, b)) = face_intersection_segment(piece, cutter) {
        split_poly_by_segment(piece, a, b)
    } else {
        vec![piece.clone()]
    }
}

pub fn split_face_by_cutters(face: &Poly3, cutters: &[Poly3]) -> Vec<Poly3> {
    let mut pieces = vec![face.clone()];
    for cutter in cutters {
        let mut next = Vec::new();
        for piece in pieces {
            next.extend(split_piece_by_cutter(&piece, cutter));
        }
        pieces = next;
    }
    pieces.into_iter().filter(|p| p.vert_pos.len() >= 3 && p.area() > EPS).collect()
}

// 2D cycle extraction (left-turn walk) for planar arrangement reuse
pub fn extract_cycles_2d(frags: &[[usize; 2]], uv: &[(f64, f64)]) -> Result<Vec<Vec<usize>>, VFVChemError> {
    use std::collections::{HashMap, HashSet};

    if frags.is_empty() {
        return Ok(Vec::new());
    }

    let n = frags.len();
    let mut out_map: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &[u, _v]) in frags.iter().enumerate() {
        out_map.entry(u).or_default().push(i);
    }

    let mut used = vec![false; n];
    let mut cycles = Vec::new();

    for start_e in 0..n {
        if used[start_e] {
            continue;
        }
        let start_vertex = frags[start_e][0];
        let mut walk_edges = Vec::new();
        let mut walk_verts = vec![start_vertex];
        let mut visited_in_walk = HashSet::new();
        let mut cur_e = start_e;
        let mut closed = false;
        let mut guard = 0usize;

        loop {
            if used[cur_e] || !visited_in_walk.insert(cur_e) {
                break;
            }
            walk_edges.push(cur_e);
            let [u, v] = frags[cur_e];
            walk_verts.push(v);
            if v == start_vertex {
                closed = true;
                break;
            }

            let incoming = (uv[v].0 - uv[u].0, uv[v].1 - uv[u].1);
            let mut candidates = Vec::new();
            if let Some(edges) = out_map.get(&v) {
                for &eidx in edges.iter() {
                    if used[eidx] || visited_in_walk.contains(&eidx) {
                        continue;
                    }
                    let [_a, b] = frags[eidx];
                    let outgoing = (uv[b].0 - uv[v].0, uv[b].1 - uv[v].1);
                    let turn = left_turn(incoming, outgoing);
                    candidates.push((turn, eidx));
                }
            }
            if candidates.is_empty() {
                break;
            }
            candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            cur_e = candidates[0].1;
            guard += 1;
            if guard > n + 1 {
                break;
            }
        }

        for &eidx in walk_edges.iter() {
            used[eidx] = true;
        }
        if !closed {
            return Err(VFVChemError::AmbiguousTopology {});
        }
        let uniq = walk_verts.iter().copied().collect::<HashSet<_>>().len();
        if uniq >= 3 {
            cycles.push(walk_edges);
        }
    }

    Ok(cycles)
}

fn left_turn(incoming: (f64, f64), outgoing: (f64, f64)) -> f64 {
    let ain = incoming.1.atan2(incoming.0);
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
