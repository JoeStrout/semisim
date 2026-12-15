#!/bin/bash
#
# Copy the raylib-miniscript engine sources from ../raylib-miniscript into this
# project, so we can build the engine here with our own plugins (plugins/semisim)
# without touching the raylib-miniscript repo.
#
# The copied files are ignored by git (see .gitignore); engine-source.txt, which
# records the upstream commit they came from, is tracked.  Never edit copied
# files here: change them upstream and run this script again.
#
# Usage: ./update-engine.sh [path-to-raylib-miniscript]
# Then build with: scripts/build-desktop.sh

set -e
cd -P "$(dirname "$0")"
SRC="${1:-../raylib-miniscript}"

if [ ! -f "$SRC/CMakeLists.txt" ] || [ ! -d "$SRC/src" ]; then
    echo "Error: $SRC does not look like a raylib-miniscript checkout." >&2
    exit 1
fi
if [ ! -d "$SRC/raylib/src" ]; then
    echo "Error: $SRC/raylib/src is missing (run 'git submodule update --init' there)." >&2
    exit 1
fi

# Whole directories, mirrored exactly (files deleted upstream are deleted here).
for dir in cmake src tests web; do
    mkdir -p "$dir"
    rsync -a --delete "$SRC/$dir/" "$dir/"
done

# Only raylib's sources (and license); not its examples, projects or tools.
mkdir -p raylib/src
rsync -a --delete "$SRC/raylib/src/" raylib/src/
cp "$SRC/raylib/LICENSE" raylib/LICENSE

# The build scripts, but not personal ones.
mkdir -p scripts
for f in build-desktop.sh build-web.sh build-cross.sh package-web.sh make-linux-sysroot.sh; do
    [ -f "$SRC/scripts/$f" ] && cp "$SRC/scripts/$f" scripts/
done

# Top-level files.
cp "$SRC/CMakeLists.txt" CMakeLists.txt
cp "$SRC/LICENSE" LICENSE-raylib-miniscript
mkdir -p plugins
cp "$SRC/plugins/README.md" plugins/README.md

# The MiniScript2 symlink the build expects (a sibling repo, as upstream).
if [ ! -e MiniScript2 ]; then
    if [ -d ../miniscript2 ]; then
        ln -s ../miniscript2 MiniScript2
    else
        echo "Warning: no ../miniscript2; create the MiniScript2 symlink by hand." >&2
    fi
fi

# Record where the copy came from.
{
    echo "Engine sources copied from raylib-miniscript by update-engine.sh."
    if git -C "$SRC" rev-parse HEAD >/dev/null 2>&1; then
        echo "commit: $(git -C "$SRC" rev-parse HEAD)"
        echo "branch: $(git -C "$SRC" rev-parse --abbrev-ref HEAD)"
        echo "raylib: $(git -C "$SRC/raylib" describe --tags --always 2>/dev/null || echo unknown)"
        if [ -n "$(git -C "$SRC" status --porcelain --untracked-files=no)" ]; then
            echo "note: upstream had uncommitted changes when copied"
        fi
    fi
} > engine-source.txt

echo "Engine sources updated from $SRC:"
cat engine-source.txt
