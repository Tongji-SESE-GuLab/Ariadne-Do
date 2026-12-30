"""Build portable Ariadne Do archives from an explicit release inventory.

Python 3.11+. Runs no solver, benchmark or service. Input directories are
separate from the temporary staging area and destination.
"""
from argparse import ArgumentParser
from pathlib import Path
import os
import re
import shutil
import tarfile
import tempfile
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[1]
VERSION = tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"]
TARGETS = ("macos-arm64", "linux-x86_64-cuda", "source")
DOCUMENTS = ("README.md", "README.en.md", "agent.md", "LICENSE", "THIRD_PARTY.md", "install.sh",
             "docs/GOALS.md", "docs/CAPABILITIES.md", "docs/BUILD.md",
             "docs/RESULTS.md", "docs/alert-coverage.csv")
COMMON_DIRS = ("licenses", "examples", "integrations/mcp", "benchmark/verified", "docs/screens")
SOURCE_DIRS = ("rust", "cuda", "assets", "tools", "tests", "packaging")
EXE = {"Ariadne Do.command", "install.sh", "bin/ariadne-do"}


def members(folder):
    base = ROOT / folder
    if not base.is_dir() or base.is_symlink():
        raise ValueError(f"Missing release directory {folder}")
    for p in sorted(base.rglob("*")):
        rel = p.relative_to(ROOT)
        if any(s.startswith(".") or s == "__pycache__" for s in rel.parts):
            continue
        if p.is_symlink():
            raise ValueError(f"Unexpected link {rel}")
        if p.is_file() and p.suffix not in {".pyc", ".pyo", ".tmp", ".log", ".bak"}:
            yield rel.as_posix()


def assemble(target, staging, binaries):
    paths = list(DOCUMENTS)
    for folder in COMMON_DIRS:
        paths.extend(members(folder))
    if target != "linux-x86_64-cuda":
        paths.append("Ariadne Do.command")
    if target == "source":
        paths.extend(["Cargo.toml", "Cargo.lock", "build.rs", "benchmark/iucr_catalog.csv"])
        paths.extend(p.relative_to(ROOT).as_posix() for p in sorted((ROOT / "benchmark").glob("*.json")))
        for folder in SOURCE_DIRS:
            paths.extend(members(folder))
    else:
        paths.append("bin/ariadne-do")
        (staging / "PLATFORM").write_text(target + "\n")
    for rel in paths:
        p = binaries / target / "ariadne-do" if rel == "bin/ariadne-do" else ROOT / rel
        if p.is_symlink() or not p.is_file():
            raise ValueError(f"Missing regular file {p}")
        if rel == "bin/ariadne-do":
            with p.open("rb") as handle:
                header = handle.read(20)
            valid = ((header[:8] == b"\xcf\xfa\xed\xfe\x0c\x00\x00\x01") if target == "macos-arm64"
                     else header[:6] == b"\x7fELF\x02\x01" and header[18:20] == b"\x3e\x00")
            if not valid:
                raise ValueError(f"Binary has wrong architecture for {target}")
        out = staging / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, out)
        out.chmod(0o755 if rel in EXE else 0o644)
    manifest = [f"Ariadne Do {VERSION}  {target}", "", "mode   bytes     path"]
    for p in sorted(staging.rglob("*")):
        rel = p.relative_to(staging)
        if p.is_dir():
            p.chmod(0o755)
            continue
        stat = p.stat()
        manifest.append(f"{stat.st_mode & 0o777:04o}  {stat.st_size:9d}  {rel.as_posix()}")
        if p.suffix == ".md":
            for name in re.findall(r"\]\(([^)]+)\)", p.read_text(encoding="utf-8")):
                if "://" not in name and not name.startswith(("#", "mailto:")):
                    linked = (p.parent / name.split("#")[0]).resolve()
                    if not linked.is_relative_to(staging.resolve()) or not linked.exists():
                        raise ValueError(f"Unresolved local link in {rel} to {name}")
    (staging / "CONTENTS.txt").write_text("\n".join(manifest) + "\n", encoding="utf-8")
    (staging / "CONTENTS.txt").chmod(0o644)


def package(target, staging, dest):
    is_zip = target == "macos-arm64"
    archive = dest / (staging.name + (".zip" if is_zip else ".tar.gz"))
    paths = [p for p in sorted(staging.rglob("*")) if p.is_file()]
    inventory = {p.relative_to(staging.parent).as_posix(): (p.stat().st_size, p.stat().st_mode & 0o777)
                 for p in paths}
    with tempfile.TemporaryDirectory(dir=dest) as temp:
        result = Path(temp) / archive.name
        if is_zip:
            with zipfile.ZipFile(result, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
                for p, name in zip(paths, inventory):
                    z.write(p, name)
            with zipfile.ZipFile(result) as z:
                shipped = {f.filename: (f.file_size, (f.external_attr >> 16) & 0o777) for f in z.infolist()}
        else:
            with tarfile.open(result, "w:gz", format=tarfile.PAX_FORMAT) as tar:
                for p, name in zip(paths, inventory):
                    entry = tar.gettarinfo(str(p), name)
                    entry.uid = entry.gid = 0
                    entry.uname = entry.gname = ""
                    entry.mtime = int(entry.mtime)
                    with p.open("rb") as stream:
                        tar.addfile(entry, stream)
            with tarfile.open(result, "r:gz") as tar:
                shipped = {f.name: (f.size, f.mode & 0o777) for f in tar}
        if shipped != inventory:
            raise ValueError(f"Archive inventory differs for {target}")
        result.chmod(0o644)
        os.replace(result, archive)
    print(f"{archive.name}  {len(paths)} files  {archive.stat().st_size:,} bytes", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", type=Path, default=ROOT / "binaries")
    parser.add_argument("--output", type=Path, default=ROOT / "dist")
    parser.add_argument("--only", choices=TARGETS)
    parser.add_argument("--stage", type=Path, help="Keep staged trees in a new directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.stage:
        args.stage.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(prefix="ariadne-dist-") as tmp:
        for target in ([args.only] if args.only else TARGETS):
            stage = (args.stage or Path(tmp)) / f"ariadne-do-{VERSION}-{target}"
            stage.mkdir()
            assemble(target, stage, args.binaries)
            package(target, stage, args.output)


if __name__ == "__main__":
    main()

