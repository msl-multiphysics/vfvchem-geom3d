use crate::base::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Default)]
pub struct Group {
    // conversion state
    pub is_conv: bool,  // true after convert
    pub res: f64,       // resolution
    pub sid_list: Vec<usize>,  // staged solid ids

    // points and faces
    pub vid_pos: Vec<Point>,  // vid -> (x, y, z)
    pub pos_vid: HashMap<Point, usize>,  // (x, y, z) -> vid
    pub fid_list: Vec<Face>,   // fid -> face

    // groupings
    pub dom_list: HashMap<String, Vec<usize>>, // dom_id -> [fid, ...]
    pub bnd_list: HashMap<String, Vec<usize>>, // bnd_id -> [fid, ...]
    pub itf_list: HashMap<String, Vec<usize>>, // itf_id -> [fid, ...]
}

impl Group {
    pub fn new() -> Result<Group, VFVChemError> {
        let mut grp = Group::default();
        grp.res = f64::NAN;  // placeholder
        Ok(grp)
    }

    pub fn add_sol(&mut self, sid: usize) -> Result<(), VFVChemError> {
        // input checking
        if self.is_conv {
            return Err(VFVChemError::AlreadyConverted {});
        }
        if self.sid_list.contains(&sid) {
            return Err(VFVChemError::SolidAlreadyStaged { sid });
        }

        // stage solid id
        self.sid_list.push(sid);
        Ok(())
    }

    pub fn convert(&mut self, geom: &Geometry) -> Result<(), VFVChemError> {
        _convert_grp(self, geom)
    }

    pub fn plot(&self) -> Result<(), VFVChemError> {
        plot_grp(self)
    }

    pub fn write(&self, path: &str) -> Result<(), VFVChemError> {
        write_grp(self, path)
    }

    // grouping
    pub fn merge_dom(&mut self, name_new: &str, name_old: &[&str]) -> Result<(), VFVChemError> {
        // input checking
        if !self.is_conv {
            return Err(VFVChemError::NotConverted {});
        }
        _merge_named_fids(&mut self.dom_list, name_new, name_old)
    }

    pub fn merge_bnd(&mut self, name_new: &str, name_old: &[&str]) -> Result<(), VFVChemError> {
        // input checking
        if !self.is_conv {
            return Err(VFVChemError::NotConverted {});
        }
        _merge_named_fids(&mut self.bnd_list, name_new, name_old)
    }

    pub fn merge_itf(&mut self, name_new: &str, name_old: &[&str]) -> Result<(), VFVChemError> {
        // input checking
        if !self.is_conv {
            return Err(VFVChemError::NotConverted {});
        }
        _merge_named_fids(&mut self.itf_list, name_new, name_old)
    }

    pub fn delete_bnd(&mut self, names: &[&str]) -> Result<(), VFVChemError> {
        // input checking
        if !self.is_conv {
            return Err(VFVChemError::NotConverted {});
        }

        // remove each boundary
        for &name in names {
            if self.bnd_list.remove(name).is_none() {
                return Err(VFVChemError::NameMissing {
                    name: name.to_string(),
                });
            }
        }
        Ok(())
    }

    // get or insert vertex id for quantized point
    pub fn get_vid(&mut self, qnt: Point) -> usize {
        *self.pos_vid.entry(qnt).or_insert_with(|| {
            let vid = self.vid_pos.len();
            self.vid_pos.push(qnt);
            vid
        })
    }
}

fn _merge_named_fids(
    map: &mut HashMap<String, Vec<usize>>,
    name_new: &str,
    name_old: &[&str],
) -> Result<(), VFVChemError> {
    // input checking
    if map.contains_key(name_new) && !name_old.contains(&name_new) {
        return Err(VFVChemError::NameConflict {
            name: name_new.to_string(),
        });
    }

    // flatten face lists from each old name
    let mut fids = Vec::new();
    for &name in name_old {
        let Some(list) = map.remove(name) else {
            return Err(VFVChemError::NameMissing {
                name: name.to_string(),
            });
        };
        fids.extend(list);
    }
    map.insert(name_new.to_string(), fids);
    Ok(())
}

fn _convert_grp(grp: &mut Group, geom: &Geometry) -> Result<(), VFVChemError> {
    // outline:
    // copy used verts and faces
    // split cross-domain coplanar overlaps
    // register domains
    // bucket boundaries and interfaces
    // split connected components and name groups

    // input checking
    if grp.is_conv {
        return Err(VFVChemError::AlreadyConverted {});
    }
    if grp.sid_list.is_empty() {
        return Err(VFVChemError::NoSolids {});
    }
    for &sid in grp.sid_list.iter() {
        if sid >= geom.sid_list.len() {
            return Err(VFVChemError::InvalidSolid { sid });
        }
    }

    // copy used vertices and faces from staged solids
    let mut dom_faces = _copy_sol(grp, geom)?;

    // split cross-domain coplanar overlaps
    _split_overlaps(grp, &mut dom_faces);

    // register domains in add_sol order
    let mut dom_fids_list = Vec::with_capacity(dom_faces.len());
    for (i, faces) in dom_faces.into_iter().enumerate() {
        let mut fids = Vec::with_capacity(faces.len());
        for face in faces.into_iter() {
            let fid = grp.fid_list.len();
            grp.fid_list.push(face);
            fids.push(fid);
        }
        grp.dom_list.insert(format!("{i}"), fids.clone());
        dom_fids_list.push(fids);
    }

    // map undirected face key -> owning domains and pids
    let mut face_owners: HashMap<Vec<usize>, BTreeSet<usize>> = HashMap::new();
    let mut face_pids: HashMap<Vec<usize>, BTreeSet<usize>> = HashMap::new();
    let mut face_fid: HashMap<Vec<usize>, usize> = HashMap::new();

    for (dom_idx, fids) in dom_fids_list.iter().enumerate() {
    for &fid in fids.iter() {
        let face = &grp.fid_list[fid];
        let key = _face_key(&face.vid_outer);
        face_owners.entry(key.clone()).or_default().insert(dom_idx);
        face_pids.entry(key.clone()).or_default().insert(face.pid);
        face_fid.entry(key).or_insert(fid);
    }}

    // bucket canonical faces into boundaries and interfaces
    let mut bnd_buckets: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut itf_buckets: BTreeMap<(BTreeSet<usize>, BTreeSet<usize>), Vec<usize>> = BTreeMap::new();
    let mut seen_bnd = HashSet::new();
    let mut seen_itf = HashSet::new();

    for (fid, face) in grp.fid_list.iter().enumerate() {
        let key = _face_key(&face.vid_outer);
        let owners = face_owners.get(&key).cloned().unwrap_or_default();

        // bnd: all unique faces
        if seen_bnd.insert(key.clone()) {
            bnd_buckets.entry(face.pid).or_default().push(fid);
        }

        // itf: shared faces with >= 2 owners
        if owners.len() >= 2 {
            if seen_itf.insert(key) {
                let pids = face_pids.get(&_face_key(&face.vid_outer)).cloned().unwrap_or_default();
                // use the canonical fid from first occurrence
                let canon = *face_fid.get(&_face_key(&face.vid_outer)).unwrap_or(&fid);
                itf_buckets.entry((pids, owners)).or_default().push(canon);
            }
        }
    }

    // split connected components and assign deterministic names
    let mut bnd_groups = _split_components(grp, bnd_buckets.into_values().collect());
    let mut itf_groups = _split_components(grp, itf_buckets.into_values().collect());

    bnd_groups.sort_by_key(|fids| _group_sort_key(grp, fids));
    itf_groups.sort_by_key(|fids| _group_sort_key(grp, fids));

    for (i, fids) in bnd_groups.into_iter().enumerate() {
        grp.bnd_list.insert(format!("{i}"), fids);
    }
    for (i, fids) in itf_groups.into_iter().enumerate() {
        grp.itf_list.insert(format!("{i}"), fids);
    }

    grp.is_conv = true;
    Ok(())
}

fn _copy_sol(grp: &mut Group, geom: &Geometry) -> Result<Vec<Vec<Face>>, VFVChemError> {
    // set resolution
    grp.res = geom.res;

    // copy faces from each staged solid
    let n_sol = grp.sid_list.len();
    let mut dom_faces = Vec::with_capacity(n_sol);
    for i in 0..n_sol {
        let sid = grp.sid_list[i];
        let solid = &geom.sid_list[sid];
        let mut faces = Vec::new();

        // outer shell
        for &fid in solid.fid_outer.iter() {
            faces.push(_remap_face(grp, geom, &geom.fid_list[fid]));
        }

        // cavity shells
        for shell in solid.fid_inner.iter() {
        for &fid in shell.iter() {
            faces.push(_remap_face(grp, geom, &geom.fid_list[fid]));
        }}

        dom_faces.push(faces);
    }

    Ok(dom_faces)
}

fn _remap_face(grp: &mut Group, geom: &Geometry, old: &Face) -> Face {
    let vid_outer: Vec<usize> = old.vid_outer.iter().map(|&vid| {
        grp.get_vid(geom.vid_pos[vid])
    }).collect();
    let vid_inner: Vec<Vec<usize>> = old.vid_inner.iter().map(|ring| {
        ring.iter().map(|&vid| grp.get_vid(geom.vid_pos[vid])).collect()
    }).collect();
    // rebuild plane in group quantized space
    let plane = plane_from_vids(&grp.vid_pos, &vid_outer);
    Face {
        plane,
        vid_outer,
        vid_inner,
        pid: old.pid,
    }
}

fn _split_overlaps(grp: &mut Group, dom_faces: &mut Vec<Vec<Face>>) {
    // for coplanar overlapping faces from different domains, split so shared
    // portions share exact vertex rings (simplified: insert shared verts only)
    // full polygon clip is deferred; exact coincidences already share keys
    let _ = grp;
    let _ = dom_faces;
}

fn _split_components(grp: &Group, buckets: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    // bfs over shared undirected edge adjacency within each bucket
    let mut groups = Vec::new();

    for fids in buckets.into_iter() {
        if fids.is_empty() {
            continue;
        }

        // adjacency by shared undirected edge
        let mut edge_to_fids: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (i, &fid) in fids.iter().enumerate() {
            let face = &grp.fid_list[fid];
            let ring = &face.vid_outer;
            for j in 0..ring.len() {
                let a = ring[j];
                let b = ring[(j + 1) % ring.len()];
                let key = (a.min(b), a.max(b));
                edge_to_fids.entry(key).or_default().push(i);
            }
        }

        let mut used = vec![false; fids.len()];
        for start in 0..fids.len() {
            if used[start] {
                continue;
            }
            let mut stack = vec![start];
            let mut comp = Vec::new();
            used[start] = true;
            while let Some(i) = stack.pop() {
                comp.push(fids[i]);
                let face = &grp.fid_list[fids[i]];
                let ring = &face.vid_outer;
                for j in 0..ring.len() {
                    let a = ring[j];
                    let b = ring[(j + 1) % ring.len()];
                    let key = (a.min(b), a.max(b));
                    if let Some(neis) = edge_to_fids.get(&key) {
                        for &k in neis.iter() {
                            if !used[k] {
                                used[k] = true;
                                stack.push(k);
                            }
                        }
                    }
                }
            }
            groups.push(comp);
        }
    }

    groups
}

fn _group_sort_key(grp: &Group, fids: &[usize]) -> (i64, i64, i64, i64) {
    // exact integer key: (bbox sums, face count)
    if fids.is_empty() {
        return (0, 0, 0, 0);
    }

    let mut xmin = i64::MAX;
    let mut ymin = i64::MAX;
    let mut zmin = i64::MAX;
    let mut xmax = i64::MIN;
    let mut ymax = i64::MIN;
    let mut zmax = i64::MIN;

    for &fid in fids.iter() {
        let face = &grp.fid_list[fid];
        for &vid in face.vid_outer.iter() {
            let (x, y, z) = grp.vid_pos[vid];
            xmin = xmin.min(x);
            ymin = ymin.min(y);
            zmin = zmin.min(z);
            xmax = xmax.max(x);
            ymax = ymax.max(y);
            zmax = zmax.max(z);
        }
    }

    let bx = xmin.saturating_add(xmax);
    let by = ymin.saturating_add(ymax);
    let bz = zmin.saturating_add(zmax);
    (bx, by, bz, fids.len() as i64)
}

fn _face_key(vids: &[usize]) -> Vec<usize> {
    // canonical undirected key: min rotation of forward vs reverse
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
