use anyhow::{Context, Result, ensure};
use std::{
    io::{Read, Write},
    path::{Path, PathBuf},
};
use tempfile::NamedTempFile;

pub fn bytes(path: &str) -> Result<Vec<u8>> {
    let mut buf = Vec::new();
    let limit = 384 * 1024 * 1024;
    if path == "-" {
        std::io::stdin()
            .lock()
            .take(limit + 1)
            .read_to_end(&mut buf)?;
    } else {
        let p = Path::new(path);
        let meta = p.metadata().with_context(|| format!("open {path}"))?;
        ensure!(
            meta.is_file() && meta.len() <= limit,
            "expected a regular file up to 384 MiB: {path}"
        );
        // A cloud placeholder may initially yield a short read during hydration.
        // Never validate a partial document as an empty or incomplete model.
        for attempt in 0..2 {
            buf.clear();
            std::fs::File::open(p)?
                .take(limit + 1)
                .read_to_end(&mut buf)?;
            if buf.len() as u64 == meta.len() {
                break;
            }
            ensure!(
                attempt == 0 && buf.is_empty(),
                "file size changed or incomplete read: {path}"
            );
        }
    }
    ensure!(buf.len() as u64 <= limit, "input larger than 384 MiB");
    Ok(buf)
}
pub fn read(path: &str) -> Result<String> {
    let buf = bytes(path)?;
    ensure!(
        !buf.contains(&0),
        "binary input is not valid crystallographic text"
    );
    Ok(crate::alerts::decode(&buf))
}
pub fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}
pub fn save(path: &Path, data: impl AsRef<[u8]>) -> Result<()> {
    write_new(path, |f| Ok(f.write_all(data.as_ref())?))
}
pub fn write_new(path: &Path, emit: impl FnOnce(&mut std::fs::File) -> Result<()>) -> Result<()> {
    let mut tmp = NamedTempFile::new_in(parent(path))
        .with_context(|| format!("cannot create output for {}", path.display()))?;
    emit(tmp.as_file_mut())?;
    tmp.flush()?;
    tmp.persist_noclobber(path)
        .with_context(|| format!("cannot create new file {}", path.display()))?;
    Ok(())
}
pub fn extension(path: &str) -> String {
    Path::new(path)
        .extension()
        .and_then(|v| v.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase()
}
pub fn base_name(path: &str) -> String {
    Path::new(path)
        .file_stem()
        .and_then(|v| v.to_str())
        .unwrap_or("structure")
        .into()
}
pub fn executable(name: &str) -> Option<PathBuf> {
    let (key, relative) = match name {
        "ariadne-xtal" => ("ARIADNE_XL", "ariadne-pro/venv/bin/ariadne-xtal"),
        "ariadne-twin" => ("ARIADNE_TWINS", "ariadne-pro-twins-2.3/ariadne-twin"),
        "shelxl" => ("ARIADNE_SHELXL", "shelxl"),
        "shelxt" => ("ARIADNE_SHELXT", "shelxt"),
        "xprep" => ("ARIADNE_XPREP", "xprep"),
        "platon" => ("ARIADNE_PLATON", "platon"),
        _ => ("", ""),
    };
    if !key.is_empty()
        && let Some(p) = std::env::var_os(key)
    {
        return PathBuf::from(p).canonicalize().ok().filter(|x| x.is_file());
    }
    if !relative.is_empty()
        && let Some(home) = std::env::var_os("HOME")
    {
        let p = PathBuf::from(home)
            .join("CrystallographyPrograms")
            .join(relative);
        if p.is_file() {
            return Some(p);
        }
    }
    std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join(format!("{name}{}", std::env::consts::EXE_SUFFIX)))
        .find(|p| p.is_file())
        .and_then(|p| p.canonicalize().ok())
}
pub fn run(cmd: &mut std::process::Command, timeout: u64) -> Result<(bool, String, String)> {
    use std::process::Stdio;
    use wait_timeout::ChildExt;
    let (mut out, mut err) = (tempfile::tempfile()?, tempfile::tempfile()?);
    let mut child = cmd
        .stdin(Stdio::null())
        .stdout(Stdio::from(out.try_clone()?))
        .stderr(Stdio::from(err.try_clone()?))
        .spawn()
        .context("launch local tool")?;
    let Some(status) = child.wait_timeout(std::time::Duration::from_secs(timeout))? else {
        let _ = child.kill();
        let _ = child.wait();
        anyhow::bail!("local tool timed out after {timeout} seconds")
    };
    use std::io::Seek;
    out.rewind()?;
    err.rewind()?;
    let (mut x, mut y) = (Vec::new(), Vec::new());
    out.take(128 * 1024 * 1024).read_to_end(&mut x)?;
    err.take(1024 * 1024).read_to_end(&mut y)?;
    Ok((
        status.success(),
        crate::alerts::decode(&x),
        crate::alerts::decode(&y),
    ))
}

/// Stage a complete dataset beside its destination. The exclusive mkdir in
/// publish protects both pre-existing files and competing jobs.
pub fn staging(path: &Path) -> Result<tempfile::TempDir> {
    ensure!(
        !path.try_exists()?,
        "output already exists: {}",
        path.display()
    );
    tempfile::Builder::new()
        .prefix(".ariadne-")
        .tempdir_in(parent(path))
        .context("create temporary dataset")
}
pub fn publish(temp: tempfile::TempDir, path: &Path) -> Result<()> {
    std::fs::create_dir(path)
        .with_context(|| format!("create new directory {}", path.display()))?;
    let mut moved = Vec::new();
    let result = (|| -> Result<()> {
        for entry in temp.path().read_dir()? {
            let entry = entry?;
            let dest = path.join(entry.file_name());
            std::fs::rename(entry.path(), &dest)?;
            moved.push(dest)
        }
        Ok(())
    })();
    if result.is_err() {
        for dest in moved {
            let _ = std::fs::rename(&dest, temp.path().join(dest.file_name().unwrap()));
        }
        let _ = std::fs::remove_dir(path);
    }
    result
}
