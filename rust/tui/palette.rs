//! xterm-256 fallback for Apple Terminal and SSH sessions without RGB.
//! Exclude the 16 theme-controlled ANSI entries so a user-defined "blue"
//! cannot silently change a finding's colour.
use super::*;
use std::sync::LazyLock;

pub(super) fn indexed() -> bool {
    match std::env::var("ARIADNE_TUI_COLORS").as_deref() {
        Ok("256") => true,
        Ok("24bit" | "truecolor") => false,
        _ => {
            let term = std::env::var("TERM_PROGRAM").unwrap_or_default();
            let color = std::env::var("COLORTERM").unwrap_or_default();
            !matches!(color.to_ascii_lowercase().as_str(), "truecolor" | "24bit")
                && (term == "Apple_Terminal"
                    || (term.is_empty() && std::env::var_os("SSH_TTY").is_some()))
        }
    }
}
fn nearest([r, g, b]: [i32; 3]) -> u8 {
    let mut result = 0;
    let mut best = i32::MAX;
    for index in 16u8..=255 {
        let tone = |v: u8| if v == 0 { 0 } else { 55 + v as i32 * 40 };
        let [a, d, e] = if index < 232 {
            let k = index - 16;
            [tone(k / 36), tone((k % 36) / 6), tone(k % 6)]
        } else {
            [8 + 10 * (index - 232) as i32; 3]
        };
        if d > a && 2 * (d - a) > e - a {
            continue;
        }
        let distance = (a - r).pow(2) + 2 * (d - g).pow(2) + (e - b).pow(2);
        if distance < best {
            result = index;
            best = distance;
        }
    }
    result
}
fn reduce(c: Color) -> Color {
    static MAP: LazyLock<[u8; 4096]> = LazyLock::new(|| {
        std::array::from_fn(|n| {
            let sample = |n: usize| 8 + ((n & 15) as i32) * 16;
            nearest([sample(n >> 8), sample(n >> 4), sample(n)])
        })
    });
    let index = match c {
        BG => 233,
        PANEL => 235,
        ACTIVE => 60,
        TEXT => 255,
        LILAC => 183,
        ACCENT => 111,
        GOLD => 222,
        DIM => 146,
        MUTED => 103,
        HAIRLINE => 239,
        Color::Rgb(r, g, b) => {
            MAP[((r as usize >> 4) << 8) | ((g as usize >> 4) << 4) | (b as usize >> 4)]
        }
        _ => return c,
    };
    Color::Indexed(index)
}
pub(super) fn apply(f: &mut Frame) {
    for cell in &mut f.buffer_mut().content {
        cell.fg = reduce(cell.fg);
        cell.bg = reduce(cell.bg);
    }
}
