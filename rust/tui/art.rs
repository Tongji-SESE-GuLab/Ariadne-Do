//! Home artwork in terminal cells. Facets are lit triangles, the gold
//! thread is an inclined ellipse with two depths. No image protocol, font
//! file, animation timer or external resource is needed by the terminal.
use super::*;

type Point = (f32, f32);
type Ink = [f32; 3];

fn rgb(x: u32) -> Ink {
    [(x >> 16) as f32, ((x >> 8) & 255) as f32, (x & 255) as f32]
}
fn mix(a: Ink, b: Ink, t: f32) -> Ink {
    let t = t.clamp(0., 1.);
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}
fn color(p: Ink) -> Color {
    let [r, g, b] = p.map(|i| i.round() as u8);
    Color::Rgb(r, g, b)
}
fn delta(a: Point, b: Point) -> Point {
    (a.0 - b.0, a.1 - b.1)
}
fn cross(a: Point, b: Point) -> f32 {
    a.0 * b.1 - a.1 * b.0
}

#[derive(Clone, Copy)]
struct Facet {
    origin: Point,
    u: Point,
    v: Point,
    det: f32,
    inks: [Ink; 3],
}
fn facet(a: Point, b: Point, c: Point, colors: [u32; 3]) -> Facet {
    let u = delta(b, a);
    let v = delta(c, a);
    Facet {
        origin: a,
        u,
        v,
        det: 1. / cross(u, v),
        inks: colors.map(rgb),
    }
}
impl Facet {
    fn sample(&self, p: Point) -> Option<Ink> {
        let r = delta(p, self.origin);
        let u = cross(r, self.v) * self.det;
        let v = cross(self.u, r) * self.det;
        let w = 1. - u - v;
        if u < -1e-6 || v < -1e-6 || w < -1e-6 {
            return None;
        }
        Some(std::array::from_fn(|i| {
            self.inks[0][i] * w + self.inks[1][i] * u + self.inks[2][i] * v
        }))
    }
}
fn crystal() -> [Facet; 16] {
    let apex = (0.250, -0.885);
    let a = (-0.323, -0.423);
    let b = (-0.148, -0.293);
    let c = (0.223, -0.326);
    let d = (0.513, -0.464);
    let e = (-0.534, 0.347);
    let f = (-0.359, 0.477);
    let g = (0.012, 0.444);
    let h = (0.302, 0.306);
    let tip = (-0.232, 0.854);
    let m = (-0.097, 0.095);
    let n = (0.150, -0.041);
    let l = (-0.264, 0.129);
    [
        facet(apex, a, b, [0xfff7ff, 0x7498fe, 0xdaeeff]),
        facet(apex, b, c, [0xa5baf9, 0x5154ce, 0x867af7]),
        facet(apex, c, d, [0xffefff, 0xc6bcff, 0x867ac8]),
        facet(a, b, l, [0xc6e0ff, 0x91bdff, 0x7f5fdf]),
        facet(a, l, e, [0x819dfd, 0x6555cf, 0x443385]),
        facet(l, f, e, [0x827dec, 0xbaa6ff, 0x6358dd]),
        facet(b, c, n, [0xa3c5ff, 0x5e57ed, 0xb07cfd]),
        facet(b, n, m, [0x5b66dd, 0x9e7dff, 0x453ca4]),
        facet(b, f, m, [0x8fabff, 0x5548b9, 0x7577e4]),
        facet(m, n, g, [0xae98ff, 0x7154da, 0x3a2a87]),
        facet(m, g, f, [0x6855e2, 0x45319f, 0x8b6af6]),
        facet(c, d, g, [0x5641a9, 0x332668, 0x9361e9]),
        facet(d, h, g, [0x7650ba, 0x472873, 0xac73ee]),
        facet(e, f, tip, [0x9989e4, 0x774dbd, 0xd7c3ff]),
        facet(f, g, tip, [0x342166, 0x583694, 0x8664de]),
        facet(g, h, tip, [0x9d68ec, 0x603fb3, 0xe3b8ff]),
    ]
}

fn shade(p: Point, facets: &[Facet]) -> Ink {
    let (x, y) = p;
    let base = rgb(0x0d0f1e);
    let r2 = x * x + y * y;
    let mut ink = mix(base, rgb(0x342962), (-2.7 * r2).exp());
    ink = mix(
        ink,
        rgb(0x413984),
        0.64 * (-7. * ((x + 0.29).powi(2) + (y + 0.24).powi(2))).exp(),
    );
    ink = mix(
        ink,
        rgb(0x56296d),
        0.55 * (-6. * ((x - 0.16).powi(2) + (y - 0.29).powi(2))).exp(),
    );
    // Rotated diffraction lattice on the background, fading out towards the edge.
    let u = (x * 0.96 + y * 0.28) * 6.0;
    let v = (-x * 0.28 + y * 0.96) * 6.0;
    let radius = (u - u.round()).powi(2) + (v - v.round()).powi(2);
    let amp =
        (0.68 + 0.28 * ((u.round() * 4.7 + v.round() * 2.3).cos())) * (1.28 - r2).clamp(0., 1.);
    ink = mix(ink, rgb(0x9e9be5), amp * (-radius * 92.).exp());
    let u = 0.926 * x - 0.3775 * y;
    let v = 0.3775 * x + 0.926 * y;
    // A signed distance approximation keeps both ends of the orbit thin.
    let ring = |a: f32, b: f32| {
        let k = (u / a).powi(2) + (v / b).powi(2);
        let l = ((u / (a * a)).powi(2) + (v / (b * b)).powi(2))
            .sqrt()
            .max(0.001);
        (k - 1.).abs() / (2. * l)
    };
    let thread = ring(1.094, 0.263);
    let halo = ring(1.166, 0.30);
    if v < 0. {
        ink = mix(ink, rgb(0xc79584), 0.32 * (-(thread * 95.).powi(2)).exp());
    }
    ink = mix(ink, rgb(0x9584f2), 0.46 * (-(halo * 135.).powi(2)).exp());
    if x.abs() < 0.55 && y.abs() < 0.9 {
        for face in facets {
            if let Some(c) = face.sample(p) {
                ink = c;
                break;
            }
        }
    }
    if v >= 0. {
        ink = mix(ink, rgb(0xff975c), 0.22 * (-(thread * 23.).powi(2)).exp());
        ink = mix(ink, rgb(0xffdfac), 0.45 * (-(thread * 93.).powi(2)).exp());
    }
    // Edge light and specular points.
    for (sx, sy, power, light) in [
        (-0.148, -0.293, 0.85, 0xfffaff),
        (0.25, -0.882, 0.93, 0xdadeff),
        (-0.55, 0.475, 0.8, 0xffc476),
        (0.59, 0.002, 0.9, 0xffe2c3),
        (0.31, 0.30, 0.74, 0xf4bfff),
    ] {
        let dx = (x - sx).abs();
        let dy = (y - sy).abs();
        if dx + dy < 0.28 {
            let star =
                0.60 * (-20. * (dx + dy)).exp() + (-123. * dx.min(dy) - 12. * dx.max(dy)).exp();
            ink = mix(ink, rgb(light), power * star);
        }
    }
    let edge = (1. - (x.abs() - 1.10).max(y.abs() - 0.91) * 7.).clamp(0., 1.);
    mix(base, ink, edge)
}

#[derive(Clone, Copy)]
struct Tile {
    symbol: char,
    fg: Color,
    bg: Color,
}
#[derive(Default)]
pub(super) struct Poster {
    size: (u16, u16),
    cells: Vec<Tile>,
}
impl Poster {
    fn prepare(&mut self, w: u16, h: u16) {
        if self.size == (w, h) {
            return;
        }
        self.size = (w, h);
        self.cells.clear();
        let fw = w as f32;
        let fh = h as f32 * 2.;
        let scale = (fw / 2.5).min(fh / 2.09);
        let faces = crystal();
        let sample = |col: u16, row: u16| {
            let mut sum = [0.; 3];
            let n = if scale > 32. { 2 } else { 3 };
            for j in 0..n {
                for i in 0..n {
                    let offset = |z: u16, s: i32, mid: f32| {
                        (z as f32 + (s as f32 + 0.5) / n as f32 - mid * 0.5) / scale
                    };
                    let c = shade((offset(col, i, fw), offset(row, j, fh)), &faces);
                    for k in 0..3 {
                        sum[k] += c[k];
                    }
                }
            }
            sum.map(|x| x / (n * n) as f32)
        };
        for y in 0..h {
            for x in 0..w {
                let a = color(sample(x, 2 * y));
                let b = color(sample(x, 2 * y + 1));
                self.cells.push(Tile {
                    symbol: if a == b { ' ' } else { '▀' },
                    fg: a,
                    bg: b,
                });
            }
        }
        // A separate 2 x 4 dot grid gives the silk thread a continuous
        // centreline even when the glow spans only a single half block.
        let mut masks = vec![0u8; w as usize * h as usize];
        let mut highlights = vec![GOLD; masks.len()];
        let mut dot = |p: Point, ink: Color| {
            let x = ((p.0 * scale + fw * 0.5) * 2.).floor() as usize;
            let y = ((p.1 * scale + fh * 0.5) * 2.).floor() as usize;
            if x >= w as usize * 2 || y >= h as usize * 4 {
                return;
            }
            let idx = y / 4 * w as usize + x / 2;
            masks[idx] |= [[1u8, 2, 4, 64], [8u8, 16, 32, 128]][x % 2][y % 4];
            highlights[idx] = ink;
        };
        let rim = Color::Rgb(209, 218, 255);
        if scale >= 15. {
            for (start, end, light) in [
                ((0.250, -0.885), (-0.148, -0.293), rim),
                ((-0.148, -0.293), (-0.359, 0.477), Color::Rgb(170, 177, 255)),
                ((0.223, -0.326), (0.513, -0.464), LILAC),
                ((0.012, 0.444), (-0.232, 0.854), Color::Rgb(190, 154, 255)),
            ] {
                let n = (scale * 2.0_f32 * delta(end, start).0.abs().max(delta(end, start).1.abs()))
                    .ceil() as i32;
                for i in 0..=n {
                    let t = i as f32 / n as f32;
                    dot(
                        (
                            start.0 * (1. - t) + end.0 * t,
                            start.1 * (1. - t) + end.1 * t,
                        ),
                        light,
                    );
                }
            }
        }
        let n = (scale * 9.).round() as usize;
        for side in [-1., 1.] {
            for i in 0..=n {
                let t = std::f32::consts::PI * i as f32 / n as f32;
                let u = 1.094 * t.cos();
                let v = side * 0.263 * t.sin();
                let p = (0.926 * u + 0.3775 * v, -0.3775 * u + 0.926 * v);
                if side < 0. && faces.iter().any(|face| face.sample(p).is_some()) {
                    continue;
                }
                let ink = if side < 0. {
                    Color::Rgb(156, 124, 145)
                } else {
                    Color::Rgb(255, 213, 149)
                };
                dot(p, ink);
            }
        }
        for (i, cell) in self.cells.iter_mut().enumerate() {
            if masks[i] == 0 {
                continue;
            }
            let (Color::Rgb(r, g, b), Color::Rgb(r2, g2, b2)) = (cell.fg, cell.bg) else {
                continue;
            };
            let avg = |a: u8, b: u8| ((a as u16 + b as u16) / 2) as u8;
            cell.bg = Color::Rgb(avg(r, r2), avg(g, g2), avg(b, b2));
            cell.fg = highlights[i];
            cell.symbol = char::from_u32(0x2800 + masks[i] as u32).unwrap();
        }
        for (x, y, ch, fg) in [
            (-0.82, -0.54, '✧', LILAC),
            (-0.59, -0.73, '·', TEXT),
            (-0.56, -0.31, '+', ACCENT),
            (0.74, -0.60, '✦', GOLD),
            (0.91, 0.14, '✧', ACCENT),
            (0.61, 0.56, '✦', TEXT),
            (-0.77, 0.16, '·', TEXT),
            (-0.91, 0.64, '✦', ACCENT),
            (0.31, 0.76, '+', LILAC),
            (-1.02, -0.12, '·', LILAC),
            (0.97, 0.68, '·', GOLD),
            (-0.23, -0.82, '·', GOLD),
            (0.45, -0.73, '·', TEXT),
            (-0.58, 0.72, '·', LILAC),
            (-0.55, 0.45, '✧', GOLD),
            (0.6, -0.01, '●', GOLD),
            (-0.149, -0.295, '✦', TEXT),
        ] {
            let col = (x * scale + fw * 0.5).floor() as u16;
            let row = ((y * scale + fh * 0.5) * 0.5).floor() as u16;
            if col < w && row < h {
                let c = &mut self.cells[(row * w + col) as usize];
                if c.symbol != '✦' {
                    c.symbol = ch;
                    c.fg = fg;
                }
            }
        }
    }
    pub(super) fn paint(&mut self, f: &mut Frame, rect: Rect) {
        // Bound raster cost even if the user expands an ultrawide terminal.
        let w = rect.width.min(130);
        let h = rect.height.min(62);
        if w < 8 || h < 4 {
            return;
        }
        self.prepare(w, h);
        let x = rect.x + (rect.width - w) / 2;
        let y = rect.y + (rect.height - h) / 2;
        let buf = f.buffer_mut();
        for (i, c) in self.cells.iter().enumerate() {
            buf[(x + i as u16 % w, y + i as u16 / w)]
                .set_char(c.symbol)
                .set_fg(c.fg)
                .set_bg(c.bg);
        }
    }
}
