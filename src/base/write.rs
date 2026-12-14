use crate::base::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};

pub fn write_grp(grp: &Group, path: &str) -> Result<(), VFVChemError> {
    // input checking
    if !grp.is_conv {
        return Err(VFVChemError::NotConverted {});
    }

    let h = grp.res;
    let mut f = BufWriter::new(File::create(path)?);

    f.write_all(b"# OBJ file for 3D VFVChem\n\n")?;

    // vertices
    f.write_all(b"# vertices\n")?;
    for &(qx, qy, qz) in grp.vid_pos.iter() {
        let x = qx as f64 * h;
        let y = qy as f64 * h;
        let z = qz as f64 * h;
        writeln!(f, "v {x:.17} {y:.17} {z:.17}")?;
    }
    f.write_all(b"\n")?;

    // boundaries and interfaces
    f.write_all(b"# 2d groups\n")?;
    let mut bnd_keys: Vec<&String> = grp.bnd_list.keys().collect();
    bnd_keys.sort();
    for id in bnd_keys.iter() {
        writeln!(f, "g bnd_{id}")?;
        let fids = &grp.bnd_list[*id];
        for &fid in fids.iter() {
            _write_face(&mut f, grp, fid)?;
        }
    }

    let mut itf_keys: Vec<&String> = grp.itf_list.keys().collect();
    itf_keys.sort();
    for id in itf_keys.iter() {
        writeln!(f, "g itf_{id}")?;
        let fids = &grp.itf_list[*id];
        for &fid in fids.iter() {
            _write_face(&mut f, grp, fid)?;
        }
    }
    f.write_all(b"\n")?;

    // domains
    f.write_all(b"# 3d groups\n")?;
    let mut dom_keys: Vec<&String> = grp.dom_list.keys().collect();
    dom_keys.sort();
    for id in dom_keys.iter() {
        writeln!(f, "g dom_{id}")?;
        let fids = &grp.dom_list[*id];
        for &fid in fids.iter() {
            _write_face(&mut f, grp, fid)?;
        }
    }

    Ok(())
}

fn _write_face(f: &mut impl Write, grp: &Group, fid: usize) -> Result<(), VFVChemError> {
    let face = &grp.fid_list[fid];
    let mut ids = Vec::new();
    for &vid in face.vid_outer.iter() {
        if ids.last() != Some(&vid) {
            ids.push(vid);
        }
    }
    if ids.len() > 1 && ids.first() == ids.last() {
        ids.pop();
    }
    let mut unique = ids.clone();
    unique.sort_unstable();
    unique.dedup();
    if unique.len() != ids.len() || ids.len() < 3 {
        return Err(VFVChemError::DegeneratePolygon {});
    }
    let fields: String = ids.iter().map(|vid| format!(" {}", vid + 1)).collect();
    writeln!(f, "f{fields}")?;
    Ok(())
}
