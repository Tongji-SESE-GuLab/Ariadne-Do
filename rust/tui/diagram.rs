//! Orthographic views in the metric of the loaded cell, in Å or Å⁻¹.
//! Dots are wrapped independent sites. Edges in reciprocal mode use A⁻ᵀ
//! without 2π. Nothing is inferred from the decorative crystal on Home.
use super::screen::{line, paint, put, right, rule};
use super::*;
use crate::lattice::{Cell as UnitCell, V, wrap};

const AXES: [Color; 3] = [ACCENT, LILAC, GOLD];
const DOTS: [[u8; 4]; 2] = [[1, 2, 4, 64], [8, 16, 32, 128]];

fn unit(r: &Report) -> Option<UnitCell> {
    let p = r.data.get("cell")?.as_array()?;
    if p.len() != 6 {
        return None;
    }
    UnitCell::new(std::array::from_fn(|i| p[i].as_f64().unwrap_or(f64::NAN))).ok()
}
pub(super) fn available(app: &App) -> bool {
    app.tab == 0
        && !app.expanded
        && app
            .current()
            .is_some_and(|r| !r.data.contains_key("decision") && unit(r).is_some())
}
struct Projection {
    side: V,
    down: V,
    toward: V,
    cx: f64,
    cy: f64,
    scale: f64,
}
impl Projection {
    fn new(c: &UnitCell, view: usize, w: u16, h: u16) -> Self {
        let toward = if view == 0 {
            V::new(0.56, 0.78, 0.43).normalize()
        } else {
            c.a.column(view - 1).normalize()
        };
        let reference = if view == 3 { 1 } else { 2 };
        let up = c.a.column(reference).normalize();
        let mut side = toward.cross(&up);
        if side.norm() < 1.0e-8 {
            let axis = if toward.x.abs() < 0.9 { V::x() } else { V::y() };
            side = toward.cross(&axis)
        }
        let side = side.normalize();
        let down = toward.cross(&side);
        let span = |u: V| (c.a.transpose() * u).abs().sum();
        let cx = w as f64 - 0.5;
        let cy = 2. * h as f64 - 0.5;
        let scale = ((2. * cx - 9.) / span(side)).min((2. * cy - 10.) / span(down));
        Self {
            side,
            down,
            toward,
            cx,
            cy,
            scale,
        }
    }
    fn point(&self, p: V) -> [f64; 3] {
        [
            self.cx + self.side.dot(&p) * self.scale,
            self.cy + self.down.dot(&p) * self.scale,
            self.toward.dot(&p),
        ]
    }
}

fn project(
    f: &mut Frame,
    area: Rect,
    c: &UnitCell,
    view: usize,
    sites: &[Value],
    reciprocal: bool,
) {
    let (w, h) = (area.width, area.height);
    if w < 12 || h < 5 {
        return;
    }
    let view = Projection::new(c, view, w, h);
    // Each character contains 2 x 4 dots. The centred metric sets a common
    // scale on both screen axes, including the three principal views.
    let project = |p: V| view.point(c.a * (p - V::repeat(0.5)));
    let corner = |k: usize| project(V::from_fn(|i, _| ((k >> i) & 1) as f64));
    let mut edges = Vec::new();
    for axis in 0..3 {
        for index in 0..8 {
            if index & (1 << axis) != 0 {
                continue;
            }
            let a = corner(index);
            let b = corner(index + (1 << axis));
            let depth = (a[2] + b[2]) * 0.5;
            edges.push((depth, a, b, axis, index));
        }
    }
    edges.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut dots = vec![(0u8, HAIRLINE); w as usize * h as usize];
    for (z, a, b, axis, id) in edges {
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        let n = dx.abs().max(dy.abs()).ceil() as usize;
        if n == 0 {
            continue;
        }
        let tone = if id == 0 {
            AXES[axis]
        } else if z < 0. {
            Color::Rgb(101, 105, 156)
        } else {
            Color::Rgb(184, 191, 231)
        };
        for i in 0..=n {
            if z < 0. && id != 0 && i % 5 >= 3 {
                continue;
            }
            let t = i as f64 / n as f64;
            let x = (a[0] + dx * t).round() as usize;
            let y = (a[1] + dy * t).round() as usize;
            if x >= w as usize * 2 || y >= h as usize * 4 {
                continue;
            }
            let entry = &mut dots[y / 4 * w as usize + x / 2];
            entry.0 |= DOTS[x % 2][y % 4];
            entry.1 = tone;
        }
    }
    let buf = f.buffer_mut();
    for (i, (mask, ink)) in dots.into_iter().enumerate() {
        if mask != 0 {
            let pos = (
                area.x + (i % w as usize) as u16,
                area.y + (i / w as usize) as u16,
            );
            buf[pos]
                .set_char(char::from_u32(0x2800 + mask as u32).unwrap())
                .set_fg(ink);
        }
    }
    let pos = |p: [f64; 3]| {
        (
            area.x + (p[0] / 2.).floor().clamp(0., w as f64 - 1.) as u16,
            area.y + (p[1] / 4.).floor().clamp(0., h as f64 - 1.) as u16,
        )
    };
    let mut seen = vec![f64::NEG_INFINITY; w as usize * h as usize];
    if !reciprocal {
        for site in sites {
            let Some(x) = site["fractional"].as_array().filter(|x| x.len() == 3) else {
                continue;
            };
            if site["occupancy"].as_f64() == Some(0.) {
                continue;
            }
            let frac = V::from_fn(|i, _| x[i].as_f64().unwrap_or(f64::NAN));
            if !frac.iter().all(|x| x.is_finite()) {
                continue;
            }
            let p = project(wrap(frac));
            let cell = pos(p);
            let offset = (cell.1 - area.y) as usize * w as usize + (cell.0 - area.x) as usize;
            if seen[offset] >= p[2] {
                continue;
            }
            seen[offset] = p[2];
            let (glyph, tone) = match site["element"].as_str().unwrap_or("") {
                "O" => ('•', level('A')),
                "N" => ('•', ACCENT),
                "C" => ('•', DIM),
                "H" | "D" => ('·', MUTED),
                "S" | "P" => ('•', GOLD),
                "F" | "Cl" | "Br" | "I" => ('•', LILAC),
                _ => ('●', GOLD),
            };
            buf[cell].set_char(glyph).set_fg(tone);
        }
    }
    let origin = pos(corner(0));
    for k in 0..8 {
        let p = pos(corner(k));
        if buf[p]
            .symbol()
            .chars()
            .next()
            .is_some_and(|c| c as u32 >= 0x2800 || c == ' ')
        {
            buf[p]
                .set_char(if p == origin { '◆' } else { '∘' })
                .set_fg(if p == origin { TEXT } else { DIM });
        }
    }
    for (i, axis) in ["a", "b", "c"].iter().enumerate() {
        let end = corner(1 << i);
        let p = pos(end);
        if p == origin {
            continue;
        }
        let dx = p.0 as i32 - origin.0 as i32;
        let dy = p.1 as i32 - origin.1 as i32;
        let (ox, oy) = if dx.abs() > dy.abs() {
            (dx.signum(), 0)
        } else {
            (0, dy.signum())
        };
        let extra = if reciprocal { 1 } else { 0 };
        let x = (p.0 as i32 + ox - if ox < 0 { extra } else { 0 })
            .clamp(area.x as i32, area.right() as i32 - 1 - extra) as u16;
        let y = (p.1 as i32 + oy).clamp(area.y as i32, area.bottom() as i32 - 1) as u16;
        let text = if reciprocal {
            format!("{axis}*")
        } else {
            axis.to_string()
        };
        buf.set_string(x, y, text, Style::default().fg(AXES[i]).bold());
    }
}

pub(super) fn draw(f: &mut Frame, app: &App, r: Rect) -> bool {
    if !available(app) || r.width < 34 || r.height < 12 {
        return false;
    }
    let Some(report) = app.current() else {
        return false;
    };
    let Some(direct) = unit(report) else {
        return false;
    };
    let reciprocal = app.reciprocal;
    let cell = if reciprocal {
        let Ok(c) = UnitCell::from_basis(direct.inv.transpose()) else {
            return false;
        };
        c
    } else {
        direct
    };
    let sites = report
        .data
        .get("atoms")
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    paint(f, r, PANEL);
    let left = r.x + 2;
    let end = r.right() - 2;
    let y = r.y + u16::from(r.height >= 17);
    let tag = if reciprocal {
        "Reciprocal cell"
    } else {
        "Direct cell"
    };
    put(f, left, y, tag, Style::default().fg(TEXT).bold());
    let label = match app.projection {
        0 => "Oblique",
        i => ["", "Along a", "Along b", "Along c"][i],
    };
    let label = if reciprocal && app.projection > 0 {
        format!("{label}*")
    } else {
        label.to_string()
    };
    right(f, end, y, &label, ACCENT);
    let expanded = r.height >= 17;
    let metric = r.bottom() - if expanded { 6 } else { 4 };
    let top = y + 1;
    project(
        f,
        Rect::new(left, top, end - left, metric - top - 1),
        &cell,
        app.projection,
        sites,
        reciprocal,
    );
    rule(f, left, metric - 1, end - left);
    let units = if reciprocal { "Å⁻¹" } else { "Å" };
    let vol = if reciprocal {
        format!("{:.6} Å⁻³", cell.volume)
    } else {
        format!("{:.3} Å³", cell.volume)
    };
    let n = if reciprocal { 6 } else { 4 };
    let star = if reciprocal { "*" } else { "" };
    for i in 0..3 {
        let y = metric + i as u16;
        let symbol = ["a", "b", "c"][i];
        let angle = ["α", "β", "γ"][i];
        let length = format!("{:>9.n$} {units}", cell.p[i]);
        let theta = format!("{:>8.3}°", cell.p[i + 3]);
        let x = if end - left >= 39 {
            left + (end - left) / 2 + 1
        } else {
            end - 14
        };
        line(
            f,
            left,
            y,
            x - left,
            vec![
                Span::styled(
                    format!("{symbol}{star} "),
                    Style::default().fg(AXES[i]).bold(),
                ),
                Span::styled(length, Style::default().fg(TEXT)),
            ],
        );
        line(
            f,
            x,
            y,
            end - x,
            vec![
                Span::styled(format!("{angle}{star} "), Style::default().fg(DIM)),
                Span::styled(theta, Style::default().fg(TEXT)),
            ],
        );
    }
    if expanded {
        let y = r.bottom() - 2;
        put(
            f,
            left,
            y,
            &format!("V{star}  {vol}"),
            Style::default().fg(LILAC),
        );
        let label = if sites.is_empty() || reciprocal {
            "".to_string()
        } else {
            format!("{} ASU sites", sites.len())
        };
        if end - left > 38 {
            right(f, end, y, &label, DIM);
        }
    }
    true
}
