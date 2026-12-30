//! Use the actual Ratatui buffer for static exports. In particular the HTML
//! representation contains only the cells visible in the terminal, without
//! embedding the report, input paths outside the screen, scripts or fonts.
use super::*;
use std::fmt::Write;
use unicode_width::UnicodeWidthStr;
fn size(a: &Args, html: bool) -> Result<(u16, u16)> {
    let Some(size) = &a.term_size else {
        return Ok(if html { (124, 36) } else { (114, 30) });
    };
    let (w, h) = size
        .split_once(['x', 'X', '×'])
        .context("expected --term-size 120x34")?;
    let w = w.parse::<u16>()?;
    let h = h.parse::<u16>()?;
    ensure!(
        (20..=320).contains(&w) && (5..=160).contains(&h),
        "snapshot width must be 20–320, height 5–160"
    );
    Ok((w, h))
}
fn hex(c: Color) -> String {
    if let Color::Rgb(r, g, b) = c {
        format!("#{r:02x}{g:02x}{b:02x}")
    } else {
        "#ebecff".to_string()
    }
}
fn html(buffer: &Buffer, w: u16, h: u16) -> String {
    let mut out = format!(
        r#"<!doctype html>
<html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'">
<title>Ariadne Do · {w} × {h}</title>
<style>html,body{{margin:0;background:{bg};height:100%}}body{{display:grid;place-items:center}}svg{{display:block;width:100%;max-height:100vh}}text{{font:16px Menlo,'SFMono-Regular',Consolas,'Liberation Mono',monospace;font-variant-ligatures:none;white-space:pre}}.bold{{font-weight:700}}</style>
<svg viewBox="0 0 {width} {height}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Ariadne Do terminal, {w} columns, {h} rows">
<rect width="100%" height="100%" fill="{bg}"/>"#,
        width = w * 10,
        height = h * 20,
        bg = hex(BG)
    );
    for (row, cells) in buffer.content().chunks(w as usize).enumerate() {
        let y = 20 * row;
        let mut i = 0;
        while i < cells.len() {
            let start = i;
            let bg = cells[i].bg;
            // A wide glyph's second cell is reset in the backing store.
            // Use its leading cell's background across both columns.
            while i < cells.len() && cells[i].bg == bg {
                i = (i + cells[i].symbol().width().max(1)).min(cells.len());
            }
            if bg != BG && bg != Color::Reset {
                let _ = write!(
                    out,
                    r#"<rect x="{}" y="{y}" width="{}" height="20" fill="{}"/>"#,
                    start * 10,
                    (i - start) * 10,
                    hex(bg)
                );
            }
        }
        let mut col = 0;
        while col < cells.len() {
            let c = &cells[col];
            let x = 10 * col;
            let string = c.symbol();
            let glyph = string.chars().next().unwrap_or(' ');
            let fg = hex(c.fg);
            match glyph {
                ' ' => {}
                '▀' | '▌' => {
                    let (cw, ch) = if glyph == '▀' { (10, 10) } else { (5, 20) };
                    let _ = write!(
                        out,
                        r#"<rect x="{x}" y="{y}" width="{cw}" height="{ch}" fill="{fg}"/>"#
                    );
                }
                '─' => {
                    let _ = write!(
                        out,
                        r#"<rect x="{x}" y="{}" width="10" height="1.25" fill="{fg}"/>"#,
                        y + 10
                    );
                }
                '\u{2800}'..='\u{28ff}' => {
                    let mask = glyph as usize - 0x2800;
                    let _ = write!(out, r#"<g fill="{fg}">"#);
                    for (i, bit) in [1, 8, 2, 16, 4, 32, 64, 128].iter().enumerate() {
                        if mask & bit != 0 {
                            let _ = write!(
                                out,
                                r#"<circle cx="{}.5" cy="{}.5" r="1.98"/>"#,
                                x + 2 + 5 * (i % 2),
                                y + 2 + 5 * (i / 2)
                            );
                        }
                    }
                    out.push_str("</g>");
                }
                _ => {
                    let bold = if c.modifier.contains(Modifier::BOLD) {
                        r#" class="bold""#
                    } else {
                        ""
                    };
                    let _ = write!(
                        out,
                        r#"<text x="{}" y="{}" fill="{fg}"{bold}>{}</text>"#,
                        x,
                        y + 15,
                        html_escape::encode_text(string)
                    );
                }
            }
            col += string.width().max(1);
        }
        out.push('\n');
    }
    out.push_str("</svg></html>\n");
    out
}

pub(super) fn render(a: &Args, app: &App) -> Result<()> {
    let html_output = matches!(a.output_format().as_str(), "html" | "htm");
    let (w, h) = size(a, html_output)?;
    let mut terminal = Terminal::new(TestBackend::new(w, h))?;
    terminal.draw(|f| draw(f, app))?;
    let buf = terminal.backend().buffer();
    let mut result = String::new();
    if html_output {
        result = html(buf, w, h);
    } else {
        for row in buf.content().chunks(w as usize) {
            let mut col = 0;
            let mut s = String::new();
            while col < row.len() {
                let symbol = row[col].symbol();
                s.push_str(symbol);
                col += symbol.width().max(1);
            }
            result.push_str(s.trim_end());
            result.push('\n');
        }
    }
    if let Some(path) = &a.output {
        files::save(path, result)?;
    } else {
        print!("{result}");
    }
    Ok(())
}
