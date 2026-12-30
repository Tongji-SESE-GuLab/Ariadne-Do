"""Collect dependency notices from cached, unpacked Cargo source directories (Python 3.11+)."""
from pathlib import Path
import os
import re
import sys
import tomllib

root = Path(__file__).resolve().parents[1]
cargo = Path(os.environ.get("CARGO_HOME", Path.home() / ".cargo"))
sources = list((cargo / "registry/src").glob("*"))
for extra in sys.argv[1:]:
    sources.extend(Path(extra).glob("*"))
lock = tomllib.loads((root / "Cargo.lock").read_text())
notices = []
for entry in lock["package"]:
    if "source" not in entry:
        continue
    name = entry["name"]
    folder = name + "-" + entry["version"]
    crate = next((src / folder for src in sources if (src / folder / "Cargo.toml").is_file()), None)
    if crate is None:
        if re.match(r"windows|winapi|anstyle-wincon|crossterm_winapi|redox_syscall|wasi|r-efi|once_cell_polyfill", name):
            continue
        raise FileNotFoundError(folder)
    package = tomllib.loads((crate / "Cargo.toml").read_text())["package"]
    licenses = sorted(f for f in crate.iterdir() if f.is_file() and f.name.upper().startswith(("LICENSE", "COPYING", "NOTICE", "COPYRIGHT")))
    if not licenses:
        raise ValueError("missing license for " + folder)
    notices.append("\n".join(["=" * 78, folder, package.get("license", package.get("license-file", "")),
                               package.get("repository", "https://crates.io/crates/" + name)]))
    if package.get("authors"):
        notices.append(", ".join(package["authors"]))
    for item in licenses:
        notices.extend([item.name, item.read_text(errors="replace").strip()])
(root / "licenses" / "Rust-dependencies.txt").write_text("\n\n".join(notices) + "\n")

