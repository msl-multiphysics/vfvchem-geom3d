use crate::base::prelude::*;
use kiss3d::egui::{self, Color32, FontId, Pos2};
use kiss3d::prelude::*;

// colors
const COLOR_LITE: [[f32; 3]; 6] = [
    [0xFC as f32 / 255.0, 0xBB as f32 / 255.0, 0xA1 as f32 / 255.0],
    [0xC6 as f32 / 255.0, 0xDB as f32 / 255.0, 0xEF as f32 / 255.0],
    [0xC7 as f32 / 255.0, 0xE9 as f32 / 255.0, 0xC0 as f32 / 255.0],
    [0xDA as f32 / 255.0, 0xDA as f32 / 255.0, 0xEB as f32 / 255.0],
    [0xFD as f32 / 255.0, 0xD0 as f32 / 255.0, 0xA2 as f32 / 255.0],
    [0xD9 as f32 / 255.0, 0xD9 as f32 / 255.0, 0xD9 as f32 / 255.0],
];
const COLOR_DARK: [[f32; 3]; 6] = [
    [0xCA as f32 / 255.0, 0x18 as f32 / 255.0, 0x1D as f32 / 255.0],
    [0x20 as f32 / 255.0, 0x70 as f32 / 255.0, 0xB4 as f32 / 255.0],
    [0x22 as f32 / 255.0, 0x8A as f32 / 255.0, 0x44 as f32 / 255.0],
    [0x69 as f32 / 255.0, 0x50 as f32 / 255.0, 0xA3 as f32 / 255.0],
    [0xD8 as f32 / 255.0, 0x48 as f32 / 255.0, 0x01 as f32 / 255.0],
    [0x51 as f32 / 255.0, 0x51 as f32 / 255.0, 0x51 as f32 / 255.0],
];

struct Label {
    world: (f64, f64, f64),
    text: String,
    bg: [f32; 3],
    layer: u8,  // 0=dom, 1=bnd, 2=itf
}

pub fn plot_grp(grp: &Group) -> Result<(), VFVChemError> {
    // input checking
    if !grp.is_conv {
        return Err(VFVChemError::NotConverted {});
    }
    pollster::block_on(_plot_grp(grp))
}

async fn _plot_grp(grp: &Group) -> Result<(), VFVChemError> {
    let mut window = Window::new("VFVChem geom3d").await;
    window.set_background_color(WHITE);
    window.set_ambient(0.55);

    let mut scene = SceneNode3d::empty();
    let _light = scene.add_directional_light(Vec3::new(-0.4, -0.7, -0.5));

    let mut dom_nodes = Vec::new();
    let mut bnd_nodes = Vec::new();
    let mut itf_nodes = Vec::new();
    let mut labels = Vec::new();
    let mut all_pts = Vec::new();
    let h = grp.res;

    // domains
    let mut dom_keys: Vec<&String> = grp.dom_list.keys().collect();
    dom_keys.sort();
    for (i, id) in dom_keys.iter().enumerate() {
        let lite = COLOR_LITE[i % COLOR_LITE.len()];
        let dark = COLOR_DARK[i % COLOR_DARK.len()];
        let color = Color::new(lite[0], lite[1], lite[2], 0.7);
        let fids = &grp.dom_list[*id];
        let faces = _faces_world(grp, fids, h);
        for face in &faces {
            all_pts.extend(face.iter().copied());
        }
        let node = _add_mesh(&mut scene, &faces, color);
        dom_nodes.push(node);
        labels.push(Label {
            world: _group_center(&faces),
            text: format!("dom_{id}"),
            bg: dark,
            layer: 0,
        });
    }

    // boundaries
    let mut bnd_keys: Vec<&String> = grp.bnd_list.keys().collect();
    bnd_keys.sort();
    for (i, id) in bnd_keys.iter().enumerate() {
        let dark = COLOR_DARK[i % COLOR_DARK.len()];
        let color = Color::new(dark[0], dark[1], dark[2], 0.7);
        let fids = &grp.bnd_list[*id];
        let faces = _faces_world(grp, fids, h);
        for face in &faces {
            all_pts.extend(face.iter().copied());
        }
        let mut node = _add_mesh(&mut scene, &faces, color);
        node.set_visible(false);
        bnd_nodes.push(node);
        labels.push(Label {
            world: _group_center(&faces),
            text: format!("bnd_{id}"),
            bg: dark,
            layer: 1,
        });
    }

    // interfaces
    let mut itf_keys: Vec<&String> = grp.itf_list.keys().collect();
    itf_keys.sort();
    for (i, id) in itf_keys.iter().enumerate() {
        let dark = COLOR_DARK[i % COLOR_DARK.len()];
        let color = Color::new(dark[0], dark[1], dark[2], 0.7);
        let fids = &grp.itf_list[*id];
        let faces = _faces_world(grp, fids, h);
        for face in &faces {
            all_pts.extend(face.iter().copied());
        }
        let mut node = _add_mesh(&mut scene, &faces, color);
        node.set_visible(false);
        itf_nodes.push(node);
        labels.push(Label {
            world: _group_center(&faces),
            text: format!("itf_{id}"),
            bg: dark,
            layer: 2,
        });
    }

    // camera fit with z-up
    let (center, radius) = _camera_fit(&all_pts);
    let eye = center + Vec3::new(radius, -radius, radius);
    let mut camera = OrbitCamera3d::new_with_frustum(
        std::f32::consts::FRAC_PI_4,
        (radius * 0.01).max(1e-6),
        (radius * 20.0).max(1e-3),
        eye,
        center,
    );
    camera.set_up_axis(Vec3::Z);

    let mut show_dom = true;
    let mut show_bnd = false;
    let mut show_itf = false;

    // cache domain face edges for wireframe
    let mut wire_edges: Vec<[(f64, f64, f64); 2]> = Vec::new();
    for id in dom_keys.iter() {
        let fids = &grp.dom_list[*id];
        let faces = _faces_world(grp, fids, h);
        for face in &faces {
            let n = face.len();
            for k in 0..n {
                wire_edges.push([face[k], face[(k + 1) % n]]);
            }
        }
    }

    while window.render_3d(&mut scene, &mut camera).await {
        for n in &mut dom_nodes {
            n.set_visible(show_dom);
        }
        for n in &mut bnd_nodes {
            n.set_visible(show_bnd);
        }
        for n in &mut itf_nodes {
            n.set_visible(show_itf);
        }

        for &[a, b] in &wire_edges {
            window.draw_line(_point3(a), _point3(b), BLACK, 1.0, false);
        }

        let axis_origin = center - Vec3::splat(radius * 0.55);
        let axis_len = radius * 0.25;
        window.draw_line(axis_origin, axis_origin + Vec3::X * axis_len, RED, 2.0, false);
        window.draw_line(axis_origin, axis_origin + Vec3::Y * axis_len, GREEN, 2.0, false);
        window.draw_line(axis_origin, axis_origin + Vec3::Z * axis_len, BLUE, 2.0, false);

        let scale = window.scale_factor() as f32;
        let win_size = window.size().as_vec2() / scale;

        window.draw_ui(|ctx| {
            egui::Window::new("Controls")
                .default_width(180.0)
                .show(ctx, |ui| {
                    ui.checkbox(&mut show_dom, "View Domains");
                    ui.checkbox(&mut show_bnd, "View Boundaries");
                    ui.checkbox(&mut show_itf, "View Interfaces");
                });

            let painter = ctx.layer_painter(egui::LayerId::new(
                egui::Order::Foreground,
                egui::Id::new("geom3d_labels"),
            ));
            for lab in &labels {
                let visible = match lab.layer {
                    0 => show_dom,
                    1 => show_bnd,
                    2 => show_itf,
                    _ => false,
                };
                if !visible {
                    continue;
                }
                let screen = camera.project(_point3(lab.world), win_size);
                let screen = Vec2::new(screen.x, win_size.y - screen.y);
                let bg = Color32::from_rgb(
                    (lab.bg[0] * 255.0) as u8,
                    (lab.bg[1] * 255.0) as u8,
                    (lab.bg[2] * 255.0) as u8,
                );
                let font = FontId::proportional(14.0);
                let galley = painter.layout_no_wrap(lab.text.clone(), font, Color32::WHITE);
                let size = galley.size();
                let pad = 4.0;
                let rect = egui::Rect::from_center_size(
                    Pos2::new(screen.x, screen.y),
                    egui::vec2(size.x + 2.0 * pad, size.y + 2.0 * pad),
                );
                painter.rect_filled(rect, 2.0, bg);
                painter.galley(
                    Pos2::new(rect.min.x + pad, rect.min.y + pad),
                    galley,
                    Color32::WHITE,
                );
            }
        });
    }

    Ok(())
}

fn _faces_world(grp: &Group, fids: &[usize], h: f64) -> Vec<Vec<(f64, f64, f64)>> {
    fids.iter().map(|&fid| {
        grp.fid_list[fid].vid_outer.iter().map(|&vid| {
            let p = grp.vid_pos[vid];
            (p.0 as f64 * h, p.1 as f64 * h, p.2 as f64 * h)
        }).collect()
    }).collect()
}

fn _add_mesh(scene: &mut SceneNode3d, faces: &[Vec<(f64, f64, f64)>], color: Color) -> SceneNode3d {
    let mut vertices = Vec::new();
    let mut indices = Vec::new();
    for face in faces {
        let tris = _fan_tris(face);
        let start = vertices.len() as u32;
        vertices.extend(face.iter().copied().map(_point3));
        for [a, b, c] in tris {
            indices.push([start + a as u32, start + b as u32, start + c as u32]);
        }
    }
    let mut node = scene.add_trimesh(vertices, indices, Vec3::ONE, true);
    node.set_color(color);
    node.enable_backface_culling(false);
    node
}

fn _fan_tris(face: &[(f64, f64, f64)]) -> Vec<[usize; 3]> {
    if face.len() < 3 {
        return Vec::new();
    }
    if face.len() == 3 {
        return vec![[0, 1, 2]];
    }
    // project and earcut
    let nrm = _newell(face);
    let helper = if nrm.0.abs() < 0.9 { (1.0, 0.0, 0.0) } else { (0.0, 1.0, 0.0) };
    let u = {
        let c = cross(helper, nrm);
        normalize(c)
    };
    let v = cross(nrm, u);
    let origin = face[0];
    let mut flat = Vec::with_capacity(face.len() * 2);
    for &p in face.iter() {
        let d = sub(p, origin);
        flat.push(dot(d, u));
        flat.push(dot(d, v));
    }
    match earcutr::earcut(&flat, &[], 2) {
        Ok(idx) => idx.chunks(3).filter_map(|c| {
            if c.len() == 3 { Some([c[0], c[1], c[2]]) } else { None }
        }).collect(),
        Err(_) => {
            // fallback fan
            (1..face.len() - 1).map(|i| [0, i, i + 1]).collect()
        }
    }
}

fn _newell(face: &[(f64, f64, f64)]) -> (f64, f64, f64) {
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    let n = face.len();
    for i in 0..n {
        let a = face[i];
        let b = face[(i + 1) % n];
        nx += (a.1 - b.1) * (a.2 + b.2);
        ny += (a.2 - b.2) * (a.0 + b.0);
        nz += (a.0 - b.0) * (a.1 + b.1);
    }
    normalize((nx, ny, nz))
}

fn _group_center(faces: &[Vec<(f64, f64, f64)>]) -> (f64, f64, f64) {
    let n = faces.iter().map(|f| f.len()).sum::<usize>() as f64;
    if n == 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let total = faces.iter().flat_map(|f| f.iter()).fold((0.0, 0.0, 0.0), |a, p| {
        (a.0 + p.0, a.1 + p.1, a.2 + p.2)
    });
    (total.0 / n, total.1 / n, total.2 / n)
}

fn _camera_fit(pts: &[(f64, f64, f64)]) -> (Vec3, f32) {
    if pts.is_empty() {
        return (Vec3::ZERO, 1.0);
    }
    let mut min = Vec3::splat(f32::INFINITY);
    let mut max = Vec3::splat(f32::NEG_INFINITY);
    for &p in pts {
        let v = _point3(p);
        min = min.min(v);
        max = max.max(v);
    }
    let center = (min + max) * 0.5;
    let radius = (max - min).length().max(1e-6) * 0.75;
    (center, radius)
}

fn _point3(p: (f64, f64, f64)) -> Vec3 {
    Vec3::new(p.0 as f32, p.1 as f32, p.2 as f32)
}
