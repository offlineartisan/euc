use derive_more::{Add, Mul};
use euc::math::WeightedSum;
use euc::CullMode;
use std::hint::black_box;
use std::time::Instant;
use vek::*;

#[inline(always)]
fn cross([a0, a1, a2]: [f32; 3], [b0, b1, b2]: [f32; 3]) -> [f32; 3] {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}
#[inline(always)]
fn sub([a0, a1, a2]: [f32; 3], [b0, b1, b2]: [f32; 3]) -> [f32; 3] {
    [a0 - b0, a1 - b1, a2 - b2]
}
#[inline(always)]
fn add([a0, a1, a2]: [f32; 3], [b0, b1, b2]: [f32; 3]) -> [f32; 3] {
    [a0 + b0, a1 + b1, a2 + b2]
}
#[inline(always)]
fn dot([a0, a1, a2]: [f32; 3], [b0, b1, b2]: [f32; 3]) -> f32 {
    a0 * b0 + a1 * b1 + a2 * b2
}
#[inline(always)]
fn rev<T>([a0, a1, a2]: [T; 3]) -> [T; 3] {
    [a2, a1, a0]
}
#[inline(always)]
fn magnitude_squared([v0, v1, v2]: [f32; 3]) -> f32 {
    v0 * v0 + v1 * v1 + v2 * v2
}
#[inline(always)]
fn matmul(a: [[f32; 3]; 3], b: [[f32; 3]; 3]) -> [[f32; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            result[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    result
}
#[inline(always)]
fn mat3_mul_vec3(m: [[f32; 3]; 3], v: [f32; 3]) -> [f32; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}
#[inline(always)]
fn lerp(a: f32, b: f32, t: f32) -> f32 {
    a + t * (b - a)
}

#[inline(always)]
fn cross64([a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> [f64; 3] {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}
#[inline(always)]
fn sub64([a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> [f64; 3] {
    [a0 - b0, a1 - b1, a2 - b2]
}
#[inline(always)]
fn dot64([a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> f64 {
    a0 * b0 + a1 * b1 + a2 * b2
}
#[inline(always)]
fn matmul64(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    r
}

#[inline(never)]
fn run_orig<V: Clone + WeightedSum>(
    tris: &[[([f32; 4], V); 3]],
    w: usize,
    h: usize,
    color: &mut [u32],
    depth: &mut [f32],
    cull_mode: CullMode,
    mut shade: impl FnMut(V) -> u32,
) {
    let tgt_min = [0usize, 0usize];
    let tgt_max = [w, h];
    let cull_dir = match cull_mode {
        CullMode::None => None,
        CullMode::Back => Some(1.0),
        CullMode::Front => Some(-1.0),
    };
    let [size_x, size_y] = [w as f32, h as f32];
    let to_ndc = [
        [2.0 / size_x, 0.0, -1.0],
        [0.0, -2.0 / size_y, 1.0],
        [0.0, 0.0, 1.0],
    ];
    for verts_hom_out in tris.iter().cloned() {
        let verts_hom = [verts_hom_out[0].0, verts_hom_out[1].0, verts_hom_out[2].0];
        let verts_out = verts_hom_out.map(|(_, v)| v);
        let verts_euc = verts_hom.map(|[a0, a1, a2, a3]| [a0 / a3, a1 / a3, a2 / a3]);
        let winding = cross(
            sub(verts_euc[1], verts_euc[0]),
            sub(verts_euc[2], verts_euc[0]),
        )[2];
        let (verts_hom, verts_euc, verts_out) = if cull_dir
            .map(|cull_dir| winding * cull_dir < 0.0)
            .unwrap_or(false)
        {
            continue;
        } else if winding >= 0.0 {
            (rev(verts_hom), rev(verts_euc), rev(verts_out))
        } else {
            (verts_hom, verts_euc, verts_out)
        };
        let coords_to_weights = {
            let [a, b, c] = [verts_hom[0], verts_hom[1], verts_hom[2]];
            let c = [c[0], c[1], c[3]];
            let ca = sub([a[0], a[1], a[3]], c);
            let cb = sub([b[0], b[1], b[3]], c);
            let n = cross(ca, cb);
            let rec_det = if magnitude_squared(n) > 0.0 {
                1.0 / dot(n, c).min(-f32::EPSILON)
            } else {
                1.0
            };
            matmul(
                [cross(cb, c), cross(c, ca), n].map(|v| v.map(|e| e * rec_det)),
                to_ndc,
            )
        };
        let verts_screen =
            verts_euc.map(|[a0, a1, _]| [size_x * (a0 * 0.5 + 0.5), size_y * (a1 * -0.5 + 0.5)]);
        let bounds_clamped_min = [
            ((verts_screen[0][0].min(verts_screen[1][0]).min(verts_screen[2][0])) as usize)
                .clamp(tgt_min[0], tgt_max[0]),
            ((verts_screen[0][1].min(verts_screen[1][1]).min(verts_screen[2][1])) as usize)
                .clamp(tgt_min[1], tgt_max[1]),
        ];
        let bounds_clamped_max = [
            ((verts_screen[0][0].max(verts_screen[1][0]).max(verts_screen[2][0]) + 1.0) as usize)
                .clamp(tgt_min[0], tgt_max[0]),
            ((verts_screen[0][1].max(verts_screen[1][1]).max(verts_screen[2][1]) + 1.0) as usize)
                .clamp(tgt_min[1], tgt_max[1]),
        ];
        let weights_at = |[p0, p1]: [f32; 2]| mat3_mul_vec3(coords_to_weights, [p0, p1, 1.0]);
        let w_hom_origin = weights_at([0.0, 0.0]);
        let w_hom_dx = sub(weights_at([1000.0, 0.0]), w_hom_origin).map(|e| e * (1.0 / 1000.0));
        let w_hom_dy = sub(weights_at([0.0, 1000.0]), w_hom_origin).map(|e| e * (1.0 / 1000.0));
        let min_y = verts_screen[0][1].min(verts_screen[1][1]).min(verts_screen[2][1]);
        let verts_by_y = if verts_screen[0][1] == min_y {
            if verts_screen[1][1] < verts_screen[2][1] {
                [verts_screen[0], verts_screen[1], verts_screen[2]]
            } else {
                [verts_screen[0], verts_screen[2], verts_screen[1]]
            }
        } else if verts_screen[1][1] == min_y {
            if verts_screen[0][1] < verts_screen[2][1] {
                [verts_screen[1], verts_screen[0], verts_screen[2]]
            } else {
                [verts_screen[1], verts_screen[2], verts_screen[0]]
            }
        } else if verts_screen[0][1] < verts_screen[1][1] {
            [verts_screen[2], verts_screen[0], verts_screen[1]]
        } else {
            [verts_screen[2], verts_screen[1], verts_screen[0]]
        };
        let no_clip = verts_euc.iter().all(|v| 0.0 <= v[2] && v[2] <= 1.0);
        for y in bounds_clamped_min[1]..bounds_clamped_max[1] {
            let extent = [
                bounds_clamped_max[0] - bounds_clamped_min[0],
                bounds_clamped_max[1] - bounds_clamped_min[1],
            ];
            let row_range = if extent.iter().product::<usize>() < 128 {
                [bounds_clamped_min[0], bounds_clamped_max[0]]
            } else {
                let [a, b, c] = verts_by_y;
                let ac = lerp(a[0], c[0], (y as f32 - a[1]) / (c[1] - a[1]));
                let row_bounds = if (y as f32) < b[1] {
                    let ab = lerp(a[0], b[0], (y as f32 - a[1]) / (b[1] - a[1]));
                    [ab.min(ac), ab.max(ac)]
                } else {
                    let bc = lerp(b[0], c[0], (y as f32 - b[1]) / (c[1] - b[1]));
                    [bc.min(ac), bc.max(ac)]
                };
                let screen_clamp = |e: f32, b: usize| {
                    if e >= bounds_clamped_min[0] as f32 && e < bounds_clamped_max[0] as f32 {
                        e as usize
                    } else {
                        b
                    }
                };
                [
                    screen_clamp(row_bounds[0].floor(), bounds_clamped_min[0]),
                    screen_clamp(row_bounds[1].ceil(), bounds_clamped_max[0]),
                ]
            };
            let mut w_hom = add(
                add(w_hom_origin, w_hom_dy.map(|e| e * y as f32)),
                w_hom_dx.map(|e| e * row_range[0] as f32),
            );
            for x in row_range[0]..row_range[1] {
                let w_unbalanced = [w_hom[0], w_hom[1], w_hom[2] - w_hom[0] - w_hom[1]];
                if w_unbalanced[0] >= 0.0 && w_unbalanced[1] >= 0.0 && w_unbalanced[2] >= 0.0 {
                    let z = dot(verts_hom.map(|v| v[2]), w_unbalanced);
                    let idx = y * w + x;
                    if (no_clip || (0.0 <= z && z <= 1.0)) && z < depth[idx] {
                        depth[idx] = z;
                        let wh = add(
                            add(w_hom_origin, w_hom_dy.map(|e| e * y as f32)),
                            w_hom_dx.map(|e| e * x as f32),
                        );
                        let wu = [wh[0], wh[1], wh[2] - wh[0] - wh[1]];
                        let r = wh[2].recip();
                        let wt = wu.map(|e| e * r);
                        let vdata = V::weighted_sum3(
                            verts_out[0].clone(),
                            verts_out[1].clone(),
                            verts_out[2].clone(),
                            wt[0],
                            wt[1],
                            wt[2],
                        );
                        color[idx] = shade(vdata);
                    }
                }
                w_hom = add(w_hom, w_hom_dx);
            }
        }
    }
}

#[inline(never)]
fn run_v3<V: Clone + WeightedSum>(
    tris: &[[([f32; 4], V); 3]],
    w: usize,
    h: usize,
    color: &mut [u32],
    depth: &mut [f32],
    cull_mode: CullMode,
    mut shade: impl FnMut(V) -> u32,
) {
    let tgt_min = [0usize, 0usize];
    let tgt_max = [w, h];
    let cull_dir = match cull_mode {
        CullMode::None => None,
        CullMode::Back => Some(1.0),
        CullMode::Front => Some(-1.0),
    };
    let [size_x, size_y] = [w as f32, h as f32];
    let to_ndc = [
        [2.0 / size_x, 0.0, -1.0],
        [0.0, -2.0 / size_y, 1.0],
        [0.0, 0.0, 1.0],
    ];
    for verts_hom_out in tris.iter().cloned() {
        let verts_hom = [verts_hom_out[0].0, verts_hom_out[1].0, verts_hom_out[2].0];
        let verts_out = verts_hom_out.map(|(_, v)| v);
        let verts_euc = verts_hom.map(|[a0, a1, a2, a3]| {
            let iw = a3.recip();
            [a0 * iw, a1 * iw, a2 * iw]
        });
        let winding = (verts_euc[1][0] - verts_euc[0][0]) * (verts_euc[2][1] - verts_euc[0][1])
            - (verts_euc[1][1] - verts_euc[0][1]) * (verts_euc[2][0] - verts_euc[0][0]);
        let (verts_hom, verts_euc, verts_out) = if cull_dir
            .map(|cull_dir| winding * cull_dir < 0.0)
            .unwrap_or(false)
        {
            continue;
        } else if winding >= 0.0 {
            (rev(verts_hom), rev(verts_euc), rev(verts_out))
        } else {
            (verts_hom, verts_euc, verts_out)
        };
        let coords_to_weights = {
            let [a, b, c] = [verts_hom[0], verts_hom[1], verts_hom[2]];
            let c = [c[0], c[1], c[3]];
            let ca = sub([a[0], a[1], a[3]], c);
            let cb = sub([b[0], b[1], b[3]], c);
            let n = cross(ca, cb);
            let rec_det = if magnitude_squared(n) > 0.0 {
                1.0 / dot(n, c).min(-f32::EPSILON)
            } else {
                1.0
            };
            matmul(
                [cross(cb, c), cross(c, ca), n].map(|v| v.map(|e| e * rec_det)),
                to_ndc,
            )
        };
        let verts_screen =
            verts_euc.map(|[a0, a1, _]| [size_x * (a0 * 0.5 + 0.5), size_y * (a1 * -0.5 + 0.5)]);
        let min_x = (verts_screen[0][0].min(verts_screen[1][0]).min(verts_screen[2][0]) as usize)
            .clamp(tgt_min[0], tgt_max[0]);
        let min_y_u = (verts_screen[0][1].min(verts_screen[1][1]).min(verts_screen[2][1]) as usize)
            .clamp(tgt_min[1], tgt_max[1]);
        let max_x = ((verts_screen[0][0].max(verts_screen[1][0]).max(verts_screen[2][0]) + 1.0)
            as usize)
            .clamp(tgt_min[0], tgt_max[0]);
        let max_y_u = ((verts_screen[0][1].max(verts_screen[1][1]).max(verts_screen[2][1]) + 1.0)
            as usize)
            .clamp(tgt_min[1], tgt_max[1]);
        if min_x >= max_x || min_y_u >= max_y_u {
            continue;
        }
        let w_hom_origin = [
            coords_to_weights[0][2],
            coords_to_weights[1][2],
            coords_to_weights[2][2],
        ];
        let w_hom_dx = [
            coords_to_weights[0][0],
            coords_to_weights[1][0],
            coords_to_weights[2][0],
        ];
        let w_hom_dy = [
            coords_to_weights[0][1],
            coords_to_weights[1][1],
            coords_to_weights[2][1],
        ];
        let no_clip = verts_euc.iter().all(|v| 0.0 <= v[2] && v[2] <= 1.0);
        let verts_z = [verts_hom[0][2], verts_hom[1][2], verts_hom[2][2]];
        let w2_dx = w_hom_dx[2] - w_hom_dx[0] - w_hom_dx[1];
        let w2_dy = w_hom_dy[2] - w_hom_dy[0] - w_hom_dy[1];
        let dz_dx = verts_z[0] * w_hom_dx[0] + verts_z[1] * w_hom_dx[1] + verts_z[2] * w2_dx;
        let area = (max_x - min_x).saturating_mul(max_y_u - min_y_u);
        let use_full_bbox = area < 128;

        // Precompute slopes only when needed!
        let (verts_by_y, slope_ac, slope_ab, slope_bc) = if !use_full_bbox {
            let min_y = verts_screen[0][1].min(verts_screen[1][1]).min(verts_screen[2][1]);
            let vby = if verts_screen[0][1] == min_y {
                if verts_screen[1][1] < verts_screen[2][1] {
                    [verts_screen[0], verts_screen[1], verts_screen[2]]
                } else {
                    [verts_screen[0], verts_screen[2], verts_screen[1]]
                }
            } else if verts_screen[1][1] == min_y {
                if verts_screen[0][1] < verts_screen[2][1] {
                    [verts_screen[1], verts_screen[0], verts_screen[2]]
                } else {
                    [verts_screen[1], verts_screen[2], verts_screen[0]]
                }
            } else if verts_screen[0][1] < verts_screen[1][1] {
                [verts_screen[2], verts_screen[0], verts_screen[1]]
            } else {
                [verts_screen[2], verts_screen[1], verts_screen[0]]
            };
            let [a, b, c] = vby;
            (
                vby,
                (c[0] - a[0]) / (c[1] - a[1]),
                (b[0] - a[0]) / (b[1] - a[1]),
                (c[0] - b[0]) / (c[1] - b[1]),
            )
        } else {
            ([[0.0; 2]; 3], 0.0, 0.0, 0.0)
        };

        let min_x_f = min_x as f32;
        let max_x_f = max_x as f32;
        let mut w_row0 = w_hom_origin[0] + w_hom_dy[0] * min_y_u as f32;
        let mut w_row1 = w_hom_origin[1] + w_hom_dy[1] * min_y_u as f32;
        let mut wh_row2 = w_hom_origin[2] + w_hom_dy[2] * min_y_u as f32;
        let w2_row_init = wh_row2 - w_row0 - w_row1;
        let _ = w2_row_init;
        let _ = w2_dy;

        for y in min_y_u..max_y_u {
            let [x0, x1] = if use_full_bbox {
                [min_x, max_x]
            } else {
                let [a, b, c] = verts_by_y;
                let y_f = y as f32;
                let ac = a[0] + (y_f - a[1]) * slope_ac;
                let row_bounds = if y_f < b[1] {
                    let ab = a[0] + (y_f - a[1]) * slope_ab;
                    [ab.min(ac), ab.max(ac)]
                } else {
                    let bc = b[0] + (y_f - b[1]) * slope_bc;
                    [bc.min(ac), bc.max(ac)]
                };
                let left = row_bounds[0].floor();
                let right = row_bounds[1].ceil();
                [
                    if left >= min_x_f && left < max_x_f {
                        left as usize
                    } else {
                        min_x
                    },
                    if right >= min_x_f && right < max_x_f {
                        right as usize
                    } else {
                        max_x
                    },
                ]
            };

            let x0_f = x0 as f32;
            let mut w0 = w_row0 + w_hom_dx[0] * x0_f;
            let mut w1 = w_row1 + w_hom_dx[1] * x0_f;
            let mut wh2 = wh_row2 + w_hom_dx[2] * x0_f;
            let mut w2 = wh2 - w0 - w1;
            let mut z = verts_z[0] * w0 + verts_z[1] * w1 + verts_z[2] * w2;
            let row_off = y * w;
            let depth_row = &mut depth[row_off + x0..row_off + x1];
            let color_row = &mut color[row_off + x0..row_off + x1];

            // Advance strictly into triangle on the left, stop after leaving on the right?
            // Simple branch-free inside loop with linear z + linear w!
            if no_clip {
                for (d_slot, c_slot) in depth_row.iter_mut().zip(color_row.iter_mut()) {
                    if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 && z < *d_slot {
                        *d_slot = z;
                        let r = wh2.recip();
                        let vdata = V::weighted_sum3(
                            verts_out[0].clone(),
                            verts_out[1].clone(),
                            verts_out[2].clone(),
                            w0 * r,
                            w1 * r,
                            w2 * r,
                        );
                        *c_slot = shade(vdata);
                    }
                    w0 += w_hom_dx[0];
                    w1 += w_hom_dx[1];
                    wh2 += w_hom_dx[2];
                    w2 += w2_dx;
                    z += dz_dx;
                }
            } else {
                for (d_slot, c_slot) in depth_row.iter_mut().zip(color_row.iter_mut()) {
                    if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 && (0.0 <= z && z <= 1.0) && z < *d_slot
                    {
                        *d_slot = z;
                        let r = wh2.recip();
                        let vdata = V::weighted_sum3(
                            verts_out[0].clone(),
                            verts_out[1].clone(),
                            verts_out[2].clone(),
                            w0 * r,
                            w1 * r,
                            w2 * r,
                        );
                        *c_slot = shade(vdata);
                    }
                    w0 += w_hom_dx[0];
                    w1 += w_hom_dx[1];
                    wh2 += w_hom_dx[2];
                    w2 += w2_dx;
                    z += dz_dx;
                }
            }
            w_row0 += w_hom_dy[0];
            w_row1 += w_hom_dy[1];
            wh_row2 += w_hom_dy[2];
        }
    }
}

#[inline(never)]
fn run_f64_ref<V: Clone + WeightedSum>(
    tris: &[[([f32; 4], V); 3]],
    w: usize,
    h: usize,
    color: &mut [u32],
    depth: &mut [f32],
    cull_mode: CullMode,
    mut shade: impl FnMut(V) -> u32,
) {
    let cull_dir = match cull_mode {
        CullMode::None => None,
        CullMode::Back => Some(1.0f64),
        CullMode::Front => Some(-1.0f64),
    };
    let [size_x, size_y] = [w as f64, h as f64];
    let to_ndc = [
        [2.0 / size_x, 0.0, -1.0],
        [0.0, -2.0 / size_y, 1.0],
        [0.0, 0.0, 1.0],
    ];
    for verts_hom_out in tris.iter().cloned() {
        let verts_hom = [
            verts_hom_out[0].0.map(|e| e as f64),
            verts_hom_out[1].0.map(|e| e as f64),
            verts_hom_out[2].0.map(|e| e as f64),
        ];
        let verts_out = verts_hom_out.map(|(_, v)| v);
        let verts_euc = verts_hom.map(|[a0, a1, a2, a3]| [a0 / a3, a1 / a3, a2 / a3]);
        let winding = cross64(
            sub64(verts_euc[1], verts_euc[0]),
            sub64(verts_euc[2], verts_euc[0]),
        )[2];
        let (verts_hom, verts_euc, verts_out) = if cull_dir
            .map(|d| winding * d < 0.0)
            .unwrap_or(false)
        {
            continue;
        } else if winding >= 0.0 {
            (rev(verts_hom), rev(verts_euc), rev(verts_out))
        } else {
            (verts_hom, verts_euc, verts_out)
        };
        let m = {
            let [a, b, c] = [verts_hom[0], verts_hom[1], verts_hom[2]];
            let c = [c[0], c[1], c[3]];
            let ca = sub64([a[0], a[1], a[3]], c);
            let cb = sub64([b[0], b[1], b[3]], c);
            let n = cross64(ca, cb);
            let ms = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
            let rec_det = if ms > 0.0 {
                1.0 / dot64(n, c).min(-f64::EPSILON)
            } else {
                1.0
            };
            matmul64(
                [cross64(cb, c), cross64(c, ca), n].map(|v| v.map(|e| e * rec_det)),
                to_ndc,
            )
        };
        let vs = verts_euc.map(|[a0, a1, _]| [size_x * (a0 * 0.5 + 0.5), size_y * (a1 * -0.5 + 0.5)]);
        let min_x = (vs[0][0].min(vs[1][0]).min(vs[2][0]) as usize).clamp(0, w);
        let min_y = (vs[0][1].min(vs[1][1]).min(vs[2][1]) as usize).clamp(0, h);
        let max_x = ((vs[0][0].max(vs[1][0]).max(vs[2][0]) + 1.0) as usize).clamp(0, w);
        let max_y = ((vs[0][1].max(vs[1][1]).max(vs[2][1]) + 1.0) as usize).clamp(0, h);
        let no_clip = verts_euc.iter().all(|v| 0.0 <= v[2] && v[2] <= 1.0);
        for y in min_y..max_y {
            for x in min_x..max_x {
                let xf = x as f64;
                let yf = y as f64;
                let wh = [
                    m[0][0] * xf + m[0][1] * yf + m[0][2],
                    m[1][0] * xf + m[1][1] * yf + m[1][2],
                    m[2][0] * xf + m[2][1] * yf + m[2][2],
                ];
                let wu = [wh[0], wh[1], wh[2] - wh[0] - wh[1]];
                if wu[0] >= 0.0 && wu[1] >= 0.0 && wu[2] >= 0.0 {
                    let z = (verts_hom[0][2] * wu[0] + verts_hom[1][2] * wu[1] + verts_hom[2][2] * wu[2]) as f32;
                    let idx = y * w + x;
                    if (no_clip || (0.0 <= z && z <= 1.0)) && z < depth[idx] {
                        depth[idx] = z;
                        let r = 1.0 / wh[2];
                        let wt = wu.map(|e| (e * r) as f32);
                        let vdata = V::weighted_sum3(
                            verts_out[0].clone(),
                            verts_out[1].clone(),
                            verts_out[2].clone(),
                            wt[0],
                            wt[1],
                            wt[2],
                        );
                        color[idx] = shade(vdata);
                    }
                }
            }
        }
    }
}

#[derive(Add, Mul, Clone)]
struct Col3(Vec3<f32>);

fn make_large_tris() -> Vec<[([f32; 4], Col3); 3]> {
    let mut tris = Vec::new();
    let colors = [
        Col3(Vec3::new(1.0, 0.2, 0.1)),
        Col3(Vec3::new(0.1, 1.0, 0.2)),
        Col3(Vec3::new(0.2, 0.3, 1.0)),
    ];
    for i in 0..64 {
        let t = i as f32 * 0.09817477;
        let cx = (t * 1.3).cos() * 0.2;
        let cy = (t * 1.7).sin() * 0.2;
        let z = 0.2 + (i as f32) * 0.01;
        let s = 0.75;
        let w0 = 1.0 + (i % 5) as f32 * 0.15;
        let w1 = 1.0 + ((i + 2) % 5) as f32 * 0.15;
        let w2 = 1.0 + ((i + 4) % 5) as f32 * 0.15;
        let a = [(cx + s * t.cos()) * w0, (cy + s * t.sin()) * w0, z * w0, w0];
        let b = [
            (cx + s * (t + 2.094).cos()) * w1,
            (cy + s * (t + 2.094).sin()) * w1,
            (z + 0.05) * w1,
            w1,
        ];
        let c = [
            (cx + s * (t + 4.188).cos()) * w2,
            (cy + s * (t + 4.188).sin()) * w2,
            (z + 0.02) * w2,
            w2,
        ];
        tris.push([
            (a, colors[i % 3].clone()),
            (b, colors[(i + 1) % 3].clone()),
            (c, colors[(i + 2) % 3].clone()),
        ]);
    }
    tris
}

fn make_teapot_tris() -> Vec<[([f32; 4], Col3); 3]> {
    let model =
        wavefront::Obj::from_reader(&include_bytes!("../../../../examples/data/teapot.obj")[..])
            .unwrap();
    let ori = Vec2::new(-0.55, -0.25);
    let dist = 4.5;
    let p = Mat4::perspective_fov_lh_zo(1.3, 640.0, 480.0, 0.01, 100.0);
    let v = Mat4::<f32>::translation_3d(Vec3::new(0.0, 0.0, dist));
    let m = Mat4::<f32>::rotation_x(core::f32::consts::PI)
        * Mat4::rotation_x(ori.x)
        * Mat4::rotation_y(ori.y);
    let mvp = p * v * m;
    let vs: Vec<([f32; 4], Col3)> = model
        .vertices()
        .map(|vert| {
            let pos = (mvp * Vec4::from_point(Vec3::from(vert.position()))).into_array();
            let n = Vec3::from(vert.normal().unwrap());
            (pos, Col3(n * 0.5 + 0.5))
        })
        .collect();
    vs.chunks_exact(3)
        .map(|c| [c[0].clone(), c[1].clone(), c[2].clone()])
        .collect()
}

fn shade_col(Col3(c): Col3) -> u32 {
    let r = (c.x.clamp(0.0, 1.0) * 255.0) as u32;
    let g = (c.y.clamp(0.0, 1.0) * 255.0) as u32;
    let b = (c.z.clamp(0.0, 1.0) * 255.0) as u32;
    (0xff << 24) | (r << 16) | (g << 8) | b
}

fn count_diff(a: &[u32], b: &[u32]) -> usize {
    a.iter().zip(b.iter()).filter(|(x, y)| x != y).count()
}

fn bench_pair(name: &str, tris: &[[([f32; 4], Col3); 3]], w: usize, h: usize, cull: CullMode, rounds: usize) {
    let mut c0 = vec![0u32; w * h];
    let mut d0 = vec![1.0f32; w * h];
    let mut c1 = vec![0u32; w * h];
    let mut d1 = vec![1.0f32; w * h];
    let mut cr = vec![0u32; w * h];
    let mut dr = vec![1.0f32; w * h];
    run_orig(tris, w, h, &mut c0, &mut d0, cull, shade_col);
    run_v3(tris, w, h, &mut c1, &mut d1, cull, shade_col);
    run_f64_ref(tris, w, h, &mut cr, &mut dr, cull, shade_col);
    let do_ref = count_diff(&c0, &cr);
    let dv_ref = count_diff(&c1, &cr);
    let do_v = count_diff(&c0, &c1);

    let mut t_orig = Vec::with_capacity(rounds);
    let mut t_v3 = Vec::with_capacity(rounds);
    let mut ratios = Vec::with_capacity(rounds);
    for r in 0..rounds {
        c0.fill(0); d0.fill(1.0);
        c1.fill(0); d1.fill(1.0);
        if r % 2 == 0 {
            let s = Instant::now();
            run_orig(tris, w, h, &mut c0, &mut d0, cull, shade_col);
            let a = s.elapsed().as_nanos() as f64;
            black_box(&c0); black_box(&d0);
            let s = Instant::now();
            run_v3(tris, w, h, &mut c1, &mut d1, cull, shade_col);
            let b = s.elapsed().as_nanos() as f64;
            black_box(&c1); black_box(&d1);
            t_orig.push(a / 1e6); t_v3.push(b / 1e6); ratios.push(a / b);
        } else {
            let s = Instant::now();
            run_v3(tris, w, h, &mut c1, &mut d1, cull, shade_col);
            let b = s.elapsed().as_nanos() as f64;
            black_box(&c1); black_box(&d1);
            let s = Instant::now();
            run_orig(tris, w, h, &mut c0, &mut d0, cull, shade_col);
            let a = s.elapsed().as_nanos() as f64;
            black_box(&c0); black_box(&d0);
            t_orig.push(a / 1e6); t_v3.push(b / 1e6); ratios.push(a / b);
        }
    }
    t_orig.sort_by(|a, b| a.partial_cmp(b).unwrap());
    t_v3.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!(
        "{name:18} orig={:.3}ms  v3={:.3}ms  paired={:.3}x  (min={:.3}x max={:.3}x) | diff orig_v3={do_v}  orig_vs_f64={do_ref}  v3_vs_f64={dv_ref}",
        t_orig[rounds / 2], t_v3[rounds / 2], ratios[rounds / 2], ratios[0], ratios[rounds - 1],
    );
}

fn main() {
    let large = make_large_tris();
    let teapot = make_teapot_tris();
    bench_pair("large_640x480", &large, 640, 480, CullMode::None, 25);
    bench_pair("large_1024x800", &large, 1024, 800, CullMode::None, 25);
    bench_pair("teapot_640x480", &teapot, 640, 480, CullMode::Back, 35);
    bench_pair("teapot_1024x800", &teapot, 1024, 800, CullMode::Back, 35);
}
