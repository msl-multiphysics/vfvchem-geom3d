use crate::base::prelude::*;

// list of face patches
// each patch is one or more planar outer rings in world coordinates
// all rings in a patch share the same patch id
pub type FacePatchList = Vec<Vec<Vec<(f64, f64, f64)>>>;

pub fn add_region(geom: &mut Geometry, face_list: FacePatchList) -> Result<(), VFVChemError> {
    // outline:
    // for each face patch:
    // - allocate patch id
    // - for each ring in the patch:
    //   - quantize vertices, get or insert vids
    //   - build plane from outer ring
    //   - insert face with shared patch id
    // insert region from collected face ids

    // get resolution
    let h = geom.res;

    // initialize outer face ids
    let mut fid_outer = Vec::new();

    // iterate over face patches
    for patch in face_list {
        // allocate patch id
        let pid = geom.num_patch;
        geom.num_patch += 1;

        // iterate over rings in this patch
        for ring_pos in patch {
            // quantize and weld vertices
            let mut vids = Vec::with_capacity(ring_pos.len());
            for &(x, y, z) in ring_pos.iter() {
                let qnt = (
                    (x / h).round() as i64,
                    (y / h).round() as i64,
                    (z / h).round() as i64,
                );
                vids.push(geom.get_vid(qnt));
            }

            // drop consecutive duplicates and closing duplicate
            vids = _clean_ring(vids);
            if vids.len() < 3 {
                continue;
            }

            // build plane and insert face
            let plane = plane_from_vids(&geom.vid_pos, &vids);
            let fid = geom.fid_list.len();
            geom.fid_list.push(Face {
                plane,
                vid_outer: vids,
                vid_inner: Vec::new(),
                pid,
            });
            fid_outer.push(fid);
        }
    }

    // insert region
    let region = Region { fid_outer, fid_inner: Vec::new() };
    geom.rid_list.push(region);

    Ok(())
}

fn _clean_ring(vids: Vec<usize>) -> Vec<usize> {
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
