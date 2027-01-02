#!/bin/bash
# Build the Debian package gem-rf (spec §19): frozen GEM + Python + openEMS for Ubuntu 22.04 / Mint 21 / Debian 12 and newer.
# Usage: packaging/build_deb.sh [OUT_DIR]     (default dist/; needs the project .venv with openEMS, dpkg-deb; ~2 min)
# Intermediate files go to build/. DEB_COMPRESS="-Zgzip -z1" packs faster for tests.
# SKIP_FREEZE=1 packs the frozen program of the last build again (for changes to this script).
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=$(realpath -m "${1:-dist}"); B=$PWD/build; PY=$PWD/.venv/bin/python
OPENEMS_SRC=${OPENEMS_SRC:-$HOME/opt/src/openEMS-Project}
VER=$($PY -c 'import tomli; print(tomli.load(open("pyproject.toml","rb"))["project"]["version"])')
PKG=gem-rf; ROOT=$B/deb/$PKG; LIB=$ROOT/usr/lib/$PKG; SHARE=$ROOT/usr/share/$PKG; DOC=$ROOT/usr/share/doc/$PKG
mkdir -p "$B" "$OUT"

# build tools apart from the project venv, so that they are not packed
[ -d "$B/tools/PyInstaller" ] || "$PY" -m pip install -q --target "$B/tools" pyinstaller==6.22.3 patchelf==0.19.3.0
export PYTHONPATH=$B/tools
[ -n "${SKIP_FREEZE:-}" ] || "$PY" -m PyInstaller --noconfirm --log-level WARN --distpath "$B/frozen" --workpath "$B/pyinstaller" packaging/gem-rf.spec

rm -rf "$B/deb"; mkdir -p "$LIB" "$SHARE" "$DOC/licenses" "$ROOT/DEBIAN" "$ROOT/usr/bin" "$ROOT/usr/share/applications" \
    "$ROOT/usr/share/icons/hicolor/256x256/apps"
cp -a "$B/frozen/$PKG/." "$LIB/"
# library search paths of the build machine -> the package's own folder
find "$LIB/_internal" -type f -name '*.so*' | while read -r f; do
    rp=$("$B/tools/bin/patchelf" --print-rpath "$f" 2>/dev/null || true)
    case "$rp" in */home/*|/usr/*|*:/usr/*)
        rel=$(realpath --relative-to="$(dirname "$f")" "$LIB/_internal")
        "$B/tools/bin/patchelf" --set-rpath "\$ORIGIN/$rel" "$f";;
    esac
done
# build-machine paths in debug information and pip's records
strip --strip-unneeded "$LIB"/_internal/{openEMS,CSXCAD}/*.so "$LIB"/_internal/lib{openEMS,CSXCAD,nf2ff,fparser}.so.*
find "$LIB/_internal" -name direct_url.json -delete
find "$LIB/_internal" -xtype l -delete          # links to libraries that are left to the host
find "$LIB" -name '*.so*' -type f -exec chmod 644 {} +
ln -s ../lib/$PKG/$PKG "$ROOT/usr/bin/$PKG"

# symbol library and examples (same relative places as in the repository: the examples refer to ../../kicad)
git ls-files -z kicad examples | xargs -0 cp --parents -t "$SHARE"
ln -s ../../share/$PKG/kicad "$LIB/kicad"
cp packaging/gem-rf.desktop "$ROOT/usr/share/applications/"
cp src/gem/gui/assets/icon.png "$ROOT/usr/share/icons/hicolor/256x256/apps/$PKG.png"

# licences: GEM, openEMS, Python packages (dist-info), system libraries (Debian copyright files)
cp README.md "$DOC/"
{ sed "s/@OPENEMS@/$(git -C "$OPENEMS_SRC/openEMS" rev-parse HEAD)/; s/@CSXCAD@/$(git -C "$OPENEMS_SRC/CSXCAD" rev-parse HEAD)/;
       s/@FPARSER@/$(git -C "$OPENEMS_SRC/fparser" rev-parse HEAD)/; s/@GEM@/$(git describe --always --dirty --abbrev=40 --exclude="*")/" packaging/copyright; } > "$DOC/copyright"
SP=$("$PY" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')
for d in "$SP"/*.dist-info; do
    n=$(basename "$d" .dist-info)
    case "$n" in pytest*|pluggy*|iniconfig*|pip-*|gem-*|setuptools*|tomli*|exceptiongroup*|Pygments*|pygments*) continue;; esac
    find "$d" -type f \( -iname 'LICEN[CS]E*' -o -iname 'COPYING*' -o -iname 'NOTICE*' \) | while read -r f; do
        cp "$f" "$DOC/licenses/$n.$(basename "$f")"; done
done
cp "$B/tools"/pyinstaller-*.dist-info/licenses/COPYING.txt "$DOC/licenses/pyinstaller.COPYING.txt" 2>/dev/null || true
ldconfig -p | awk '/x86-64/ && !s[$1]++ {print $1, $NF}' > "$B/ldconfig.txt"
for f in "$LIB/_internal"/lib*.so*; do awk -v n="$(basename "$f")" '$1==n {print $2}' "$B/ldconfig.txt"; done > "$B/syslibs.txt"
{ cat "$B/syslibs.txt"; xargs realpath < "$B/syslibs.txt"; } | sort -u | xargs dpkg -S 2>/dev/null | cut -d: -f1 | sort -u > "$B/syspkgs.txt" || true
while read -r p; do [ -f "/usr/share/doc/$p/copyright" ] && cp -L "/usr/share/doc/$p/copyright" "$DOC/licenses/$p.copyright"; done < "$B/syspkgs.txt" || true
[ -s "$B/syspkgs.txt" ] || { echo "no licence files of the system libraries found"; exit 1; }
cp /usr/share/doc/python3.10/copyright "$DOC/licenses/python3.10.copyright" 2>/dev/null || true

if grep -rlF "$HOME" "$ROOT" > "$B/leaks.txt"; then echo "files that name the build user's home folder:"; cat "$B/leaks.txt"; exit 1; fi
chmod -R u+rwX,go+rX,go-w "$ROOT"
cat > "$ROOT/DEBIAN/control" <<C
Package: $PKG
Version: $VER
Architecture: amd64
Section: electronics
Priority: optional
Maintainer: SP6GK <sp6gk@protonmail.com>
Installed-Size: $(du -sk "$ROOT/usr" | cut -f1)
Depends: libc6 (>= 2.35), libstdc++6 (>= 12), libgcc-s1, libglib2.0-0, libdbus-1-3, libfontconfig1, libfreetype6, libx11-6, libx11-xcb1, libxcb1, libxkbcommon0, libxkbcommon-x11-0, libegl1, libgl1, libwayland-client0, libwayland-cursor0, libwayland-egl1, zlib1g
Recommends: kicad (>= 8), poppler-utils
Description: RF circuit and EM simulation from KiCad schematics
 GEM reads microstrip, stripline, grounded-CPW and printed-antenna circuits
 drawn in KiCad or in its own schematic editor, simulates them as a circuit
 and with the openEMS FDTD solver, and includes design wizards for filters,
 couplers, antennas and transistor matching. Python and openEMS are included.
 .
 The command is gem-rf (the name gem belongs to RubyGems).
C
(cd "$ROOT" && find usr -type f -print0 | sort -z | xargs -0 md5sum > DEBIAN/md5sums)
DEB=$OUT/${PKG}_${VER}_amd64.deb
dpkg-deb --root-owner-group ${DEB_COMPRESS:--Zxz} --build "$ROOT" "$DEB"
ls -lh "$DEB"
