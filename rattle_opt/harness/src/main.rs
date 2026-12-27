use derive_more::{Add, Mul};
use euc::{
    AaMode, Buffer2d, Clamped, CoordinateMode, CullMode, DepthMode, Empty, Linear, Pipeline,
    PixelMode, Sampler, Target, Texture, TriangleList, Unit,
};
use std::hint::black_box;
use std::time::Instant;
use vek::*;

fn fnv1a_u32(data: &[u32]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &x in data {
        for b in x.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

fn fnv1a_f32(data: &[f32]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &x in data {
        for b in x.to_bits().to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

struct TeapotShadow {
    mvp: Mat4<f32>,
}

impl<'r> Pipeline<'r> for TeapotShadow {
    type Vertex = wavefront::Vertex<'r>;
    type VertexData = f32;
    type Primitives = TriangleList;
    type Fragment = Unit;
    type Pixel = ();

    #[inline(always)]
    fn pixel_mode(&self) -> PixelMode {
        PixelMode::PASS
    }

    #[inline(always)]
    fn depth_mode(&self) -> DepthMode {
        DepthMode::LESS_WRITE
    }

    #[inline(always)]
    fn rasterizer_config(&self) -> CullMode {
        CullMode::None
    }

    #[inline(always)]
    fn vertex(&self, vertex: &Self::Vertex) -> ([f32; 4], Self::VertexData) {
        (
            (self.mvp * Vec4::from_point(Vec3::from(vertex.position()))).into_array(),
            0.0,
        )
    }

    #[inline(always)]
    fn fragment(&self, _: Self::VertexData) -> Self::Fragment {
        Unit
    }

    #[inline(always)]
    fn blend(&self, _old: Self::Pixel, _new: Self::Fragment) {}
}

struct Teapot<'r> {
    m: Mat4<f32>,
    v: Mat4<f32>,
    p: Mat4<f32>,
    light_pos: Vec3<f32>,
    shadow: Clamped<Linear<&'r Buffer2d<f32>>>,
    light_vp: Mat4<f32>,
    cam_pos: Vec3<f32>,
}

#[derive(Add, Mul, Clone)]
struct VertexData {
    wpos: Vec3<f32>,
    wnorm: Vec3<f32>,
    light_view_pos: Vec3<f32>,
}

impl<'r> Pipeline<'r> for Teapot<'r> {
    type Vertex = wavefront::Vertex<'r>;
    type VertexData = VertexData;
    type Primitives = TriangleList;
    type Fragment = Rgba<f32>;
    type Pixel = u32;

    #[inline(always)]
    fn depth_mode(&self) -> DepthMode {
        DepthMode::LESS_WRITE
    }

    #[inline(always)]
    fn vertex(&self, vertex: &Self::Vertex) -> ([f32; 4], Self::VertexData) {
        let wpos = self.m * Vec4::from_point(Vec3::from(vertex.position()));
        let wnorm = self.m * Vec4::from_direction(-Vec3::from(vertex.normal().unwrap()));

        let light_view_pos = self.light_vp * Vec4::from_point(wpos);
        let light_view_pos = light_view_pos.xyz() / light_view_pos.w;
        (
            (self.p * (self.v * wpos)).into_array(),
            VertexData {
                wpos: wpos.xyz(),
                wnorm: wnorm.xyz(),
                light_view_pos,
            },
        )
    }

    #[inline(always)]
    fn fragment(
        &self,
        VertexData {
            wpos,
            wnorm,
            light_view_pos,
        }: Self::VertexData,
    ) -> Self::Fragment {
        let wnorm = wnorm.normalized();
        let cam_dir = (self.cam_pos - wpos).normalized();
        let light_dir = (wpos - self.light_pos).normalized();
        let surf_color = Rgba::new(1.0, 0.8, 0.7, 1.0);

        let ambient = 0.1;
        let diffuse = wnorm.dot(-light_dir).max(0.0) * 0.5;
        let specular = (-light_dir)
            .reflected(wnorm)
            .dot(-cam_dir)
            .max(0.0)
            .powf(30.0)
            * 3.0;

        let light_depth = self
            .shadow
            .sample((light_view_pos.xy() * Vec2::new(1.0, -1.0) * 0.5 + 0.5).into_array())
            + 0.0001;
        let depth = light_view_pos.z;
        let in_light = depth < light_depth;

        let light = ambient + if in_light { diffuse + specular } else { 0.0 };
        surf_color * light
    }

    #[inline(always)]
    fn blend(&self, _old: Self::Pixel, rgba: Self::Fragment) -> Self::Pixel {
        let rgba = rgba.map(|e| e.max(0.0).min(1.0) * 255.0).as_();
        let bgra = Rgba::new(rgba.b, rgba.g, rgba.r, rgba.a);
        u32::from_le_bytes(bgra.into_array())
    }
}

struct FlatTris;

#[derive(Add, Mul, Clone)]
struct ColorAttr(Vec3<f32>);

impl<'r> Pipeline<'r> for FlatTris {
    type Vertex = ([f32; 4], [f32; 3]);
    type VertexData = ColorAttr;
    type Primitives = TriangleList;
    type Fragment = Vec3<f32>;
    type Pixel = u32;

    #[inline(always)]
    fn depth_mode(&self) -> DepthMode {
        DepthMode::LESS_WRITE
    }

    #[inline(always)]
    fn rasterizer_config(&self) -> CullMode {
        CullMode::None
    }

    #[inline(always)]
    fn vertex(&self, &(pos, col): &Self::Vertex) -> ([f32; 4], Self::VertexData) {
        (pos, ColorAttr(Vec3::from(col)))
    }

    #[inline(always)]
    fn fragment(&self, ColorAttr(c): Self::VertexData) -> Self::Fragment {
        c
    }

    #[inline(always)]
    fn blend(&self, _old: Self::Pixel, c: Self::Fragment) -> Self::Pixel {
        let r = (c.x.clamp(0.0, 1.0) * 255.0) as u32;
        let g = (c.y.clamp(0.0, 1.0) * 255.0) as u32;
        let b = (c.z.clamp(0.0, 1.0) * 255.0) as u32;
        (0xff << 24) | (r << 16) | (g << 8) | b
    }
}

struct FlatUnitTris {
    aa: AaMode,
    coords: CoordinateMode,
}

impl<'r> Pipeline<'r> for FlatUnitTris {
    type Vertex = [f32; 4];
    type VertexData = Unit;
    type Primitives = TriangleList;
    type Fragment = Unit;
    type Pixel = u32;

    #[inline(always)]
    fn depth_mode(&self) -> DepthMode {
        DepthMode::LESS_WRITE
    }

    #[inline(always)]
    fn aa_mode(&self) -> AaMode {
        self.aa
    }

    #[inline(always)]
    fn coordinate_mode(&self) -> CoordinateMode {
        self.coords.clone()
    }

    #[inline(always)]
    fn rasterizer_config(&self) -> CullMode {
        CullMode::None
    }

    #[inline(always)]
    fn vertex(&self, &pos: &Self::Vertex) -> ([f32; 4], Self::VertexData) {
        (pos, Unit)
    }

    #[inline(always)]
    fn fragment(&self, _: Self::VertexData) -> Self::Fragment {
        Unit
    }

    #[inline(always)]
    fn blend(&self, _old: Self::Pixel, _: Self::Fragment) -> Self::Pixel {
        0xffaabbcc
    }
}

fn make_large_tris() -> Vec<([f32; 4], [f32; 3])> {
    let mut verts = Vec::new();
    let colors = [[1.0, 0.2, 0.1], [0.1, 1.0, 0.2], [0.2, 0.3, 1.0]];
    for i in 0..64 {
        let t = i as f32 * 0.09817477;
        let cx = (t * 1.3).cos() * 0.2;
        let cy = (t * 1.7).sin() * 0.2;
        let z = 0.2 + (i as f32) * 0.01;
        let s = 0.75;
        let w0 = 1.0 + (i % 5) as f32 * 0.15;
        let w1 = 1.0 + ((i + 2) % 5) as f32 * 0.15;
        let w2 = 1.0 + ((i + 4) % 5) as f32 * 0.15;
        let a = [
            (cx + s * t.cos()) * w0,
            (cy + s * t.sin()) * w0,
            z * w0,
            w0,
        ];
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
        verts.push((a, colors[i % 3]));
        verts.push((b, colors[(i + 1) % 3]));
        verts.push((c, colors[(i + 2) % 3]));
    }
    verts
}

fn bench<F: FnMut()>(name: &str, warmup: usize, rounds: usize, mut f: F) {
    for _ in 0..warmup {
        f();
    }
    let mut times = Vec::with_capacity(rounds);
    for _ in 0..rounds {
        let t0 = Instant::now();
        f();
        times.push(t0.elapsed().as_nanos() as f64 / 1e6);
    }
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = times[times.len() / 2];
    let min = times[0];
    let p90 = times[(times.len() * 9) / 10];
    println!("{name:28} med={med:8.3} ms  min={min:8.3} ms  p90={p90:8.3} ms");
}

fn main() {
    let model =
        wavefront::Obj::from_reader(&include_bytes!("../../../examples/data/teapot.obj")[..])
            .unwrap();
    let ori = Vec2::new(-0.55, -0.25);
    let dist = 4.5;
    let teapot_pos = Vec3::new(0.0, 0.0, 0.0);
    let light_pos = Vec3::<f32>::new(-8.0, 5.0, -5.0);
    let light_p = Mat4::perspective_fov_lh_zo(0.75, 512.0, 512.0, 0.1, 100.0);
    let light_v = Mat4::look_at_lh(light_pos, -teapot_pos, Vec3::unit_y());
    let light_vp = light_p * light_v;
    let v = Mat4::<f32>::identity() * Mat4::translation_3d(Vec3::new(0.0, 0.0, dist));
    let m = Mat4::<f32>::translation_3d(-teapot_pos)
        * Mat4::rotation_x(core::f32::consts::PI)
        * Mat4::rotation_x(ori.x)
        * Mat4::rotation_y(ori.y);

    // Teapot shadow + color pass
    for [w, h] in [[640, 480], [1024, 800]] {
        let p = Mat4::perspective_fov_lh_zo(1.3, w as f32, h as f32, 0.01, 100.0);
        let mut color = Buffer2d::fill([w, h], 0u32);
        let mut depth = Buffer2d::fill([w, h], 1.0f32);
        let mut shadow = Buffer2d::fill([512, 512], 1.0f32);
        let cam_pos = v.inverted().mul_point(Vec3::zero());

        let rounds = 25;
        bench(&format!("teapot_{w}x{h}"), 3, rounds, || {
            color.clear(0);
            depth.clear(1.0);
            shadow.clear(1.0);
            TeapotShadow { mvp: light_vp * m }.render(
                model.vertices(),
                &mut Empty::default(),
                &mut shadow,
            );
            Teapot {
                m,
                v,
                p,
                light_pos,
                shadow: (&shadow).linear().clamped(),
                light_vp,
                cam_pos,
            }
            .render(model.vertices(), &mut color, &mut depth);
            black_box(&mut color);
            black_box(&mut depth);
        });
        println!(
            "  digest_{w}x{h}: color=0x{:016x} depth=0x{:016x} shadow=0x{:016x}",
            fnv1a_u32(color.raw()),
            fnv1a_f32(depth.raw()),
            fnv1a_f32(shadow.raw())
        );

        // Shadow-only pass (no fragment shader overhead, pure Triangles::rasterize!)
        bench(&format!("teapot_shadow_{w}x{h}"), 3, rounds, || {
            shadow.clear(1.0);
            TeapotShadow { mvp: light_vp * m }.render(
                model.vertices(),
                &mut Empty::default(),
                &mut shadow,
            );
            black_box(&mut shadow);
        });
    }

    // Large overlapping perspective-correct colored triangles (no powf, pure rasterizer!)
    let large_tris = make_large_tris();
    for [w, h] in [[640, 480], [1024, 800]] {
        let mut color = Buffer2d::fill([w, h], 0u32);
        let mut depth = Buffer2d::fill([w, h], 1.0f32);
        bench(&format!("large_tris_{w}x{h}"), 3, 25, || {
            color.clear(0);
            depth.clear(1.0);
            FlatTris.render(&large_tris, &mut color, &mut depth);
            black_box(&mut color);
            black_box(&mut depth);
        });
        println!(
            "  digest_large_{w}x{h}: color=0x{:016x} depth=0x{:016x}",
            fnv1a_u32(color.raw()),
            fnv1a_f32(depth.raw())
        );
    }

    // Flat unit tris (no vertex data interpolation, pure scanline + z)
    let unit_verts: Vec<[f32; 4]> = large_tris.iter().map(|(p, _)| *p).collect();
    let mut color = Buffer2d::fill([640, 480], 0u32);
    let mut depth = Buffer2d::fill([640, 480], 1.0f32);
    bench("flat_unit_640x480", 3, 25, || {
        color.clear(0);
        depth.clear(1.0);
        FlatUnitTris {
            aa: AaMode::None,
            coords: CoordinateMode::VULKAN,
        }
        .render(&unit_verts, &mut color, &mut depth);
        black_box(&mut color);
        black_box(&mut depth);
    });
    println!(
        "  digest_unit_640x480: color=0x{:016x} depth=0x{:016x}",
        fnv1a_u32(color.raw()),
        fnv1a_f32(depth.raw())
    );
}
