#!/bin/sh
# Install the standalone distribution. No network, package manager or client configuration.
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
prefix=$HOME/CrystallographyPrograms/ariadne-do
bin_dir=$HOME/.local/bin
link=yes
while [ "$#" -gt 0 ]; do
    case "$1" in
        --prefix) prefix=$2; shift 2 ;;
        --bin-dir) bin_dir=$2; shift 2 ;;
        --no-link) link=no; shift ;;
        -h|--help) printf '%s\n' 'install.sh [--prefix PATH] [--bin-dir PATH] [--no-link]'; exit 0 ;;
        *) printf 'Unknown option %s\n' "$1" >&2; exit 2 ;;
    esac
done
case "$prefix" in /*) ;; *) printf 'Choose an absolute installation path\n' >&2; exit 2 ;; esac
if [ -f "$src/PLATFORM" ]; then
    host=$(uname -s)-$(uname -m)
    case "$(cat "$src/PLATFORM"):$host" in
      macos-arm64:Darwin-arm64|linux-x86_64-cuda:Linux-x86_64) ;;
      *) printf 'Package %s needs a matching host, detected %s\n' "$(cat "$src/PLATFORM")" "$host" >&2; exit 2 ;;
    esac
fi
if [ -f "$src/bin/ariadne-do" ]; then
    program=$src/bin/ariadne-do
else
    program=$src/target/release/ariadne-do
fi
if [ ! -f "$program" ]; then
    printf '%s\n' 'Build with cargo build --release --locked first, or use a binary distribution.' >&2
    exit 2
fi
if [ -L "$prefix" ] || { [ -e "$prefix" ] && [ ! -f "$prefix/.ariadne-do" ]; }; then
    printf 'Existing path %s is not an Ariadne Do installation. Choose --prefix.\n' "$prefix" >&2
    exit 2
fi
if [ "$link" = yes ] && { [ -e "$bin_dir/ariadne-do" ] || [ -L "$bin_dir/ariadne-do" ]; }; then
    if [ "$(readlink "$bin_dir/ariadne-do" || true)" != "$prefix/bin/ariadne-do" ]; then
        printf 'Command already present in %s. Choose --bin-dir or --no-link.\n' "$bin_dir" >&2
        exit 2
    fi
fi
if [ -d "$prefix" ] && [ "$(cd "$prefix" && pwd -P)" = "$src" ]; then
    printf '%s\n' 'Already installed at this location.'
    exit 0
fi
mkdir -p "$(dirname "$prefix")"
stage=$(mktemp -d "$prefix.new.XXXXXXXX")
trap 'if [ -n "$stage" ]; then rm -rf -- "$stage"; fi' EXIT
mkdir -p "$stage/bin"
install -m 755 "$program" "$stage/bin/ariadne-do"
for f in README.md README.en.md LICENSE THIRD_PARTY.md docs licenses examples integrations agent.md install.sh PLATFORM "Ariadne Do.command"; do
    if [ -e "$src/$f" ]; then cp -R "$src/$f" "$stage/"; fi
done
if [ -f "$stage/Ariadne Do.command" ]; then chmod 755 "$stage/Ariadne Do.command"; fi
mkdir -p "$stage/benchmark"
cp -R "$src/benchmark/verified" "$stage/benchmark/"
printf '%s\n' 'Ariadne Do 0.3.0' > "$stage/.ariadne-do"
backup=
if [ -e "$prefix" ]; then
    backup="$prefix.previous.$(date +%Y%m%d-%H%M%S).$$"
    mv "$prefix" "$backup"
fi
if ! mv "$stage" "$prefix"; then
    if [ -n "$backup" ]; then mv "$backup" "$prefix"; fi
    exit 1
fi
stage=
if [ "$link" = yes ]; then
    mkdir -p "$bin_dir"
    if [ ! -L "$bin_dir/ariadne-do" ]; then ln -s "$prefix/bin/ariadne-do" "$bin_dir/ariadne-do"; fi
    printf 'Command %s/ariadne-do\n' "$bin_dir"
fi
printf 'Installed %s/bin/ariadne-do\n' "$prefix"
if [ -n "$backup" ]; then printf 'Previous installation preserved at %s\n' "$backup"; fi

