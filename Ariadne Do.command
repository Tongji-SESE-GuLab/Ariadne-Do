#!/bin/sh
# Finder opens the bundled examples. Explicit arguments keep their working directory.
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
program="$base/bin/ariadne-do"
if [ ! -x "$program" ]; then
    program="$base/target/release/ariadne-do"
fi
if [ ! -x "$program" ]; then
    printf '%s\n' 'Ariadne Do requires the macOS binary package or a local release build.' >&2
    exit 2
fi
if [ "$#" -eq 0 ]; then
    cd "$HOME"
    set -- "$base/examples"
fi
exec "$program" tui "$@"
