# PyInstaller recipe of the Linux package (spec §19); run through packaging/build_deb.sh.
from PyInstaller.utils.hooks import collect_data_files, collect_submodules, copy_metadata

hidden = [m for p in ("gem", "openEMS", "CSXCAD") for m in collect_submodules(p)]
hidden += ["PySide6.QtSvg", *(f"matplotlib.backends.backend_{b}" for b in ("agg", "qtagg", "svg", "pdf"))]
datas = [("../src/gem/gui/assets", "gem/gui/assets")]
datas += collect_data_files("skrf") + collect_data_files("openEMS", excludes=["**/*.pyx", "**/*.pxd"])
for dist in ("openEMS", "CSXCAD", "scikit-rf"):
    datas += copy_metadata(dist)

a = Analysis(["launcher.py"], pathex=["../src"], hiddenimports=hidden, datas=datas,
             excludes=["tkinter", "pytest", "IPython", "PyQt5", "PyQt6", "gem.gui.assets"])
# Desktop libraries come from the host (Depends in build_deb.sh): older bundled copies would clash with the host's graphics
# drivers. Qt plugins for GTK dialogs and for screens without a window system are not needed.
HOST = ("libstdc++.", "libgcc_s.", "libglib-", "libgio-", "libgobject-", "libgmodule-", "libgthread-", "libdbus-", "libsystemd.",
        "libselinux.", "libfontconfig.", "libfreetype.", "libX", "libxcb.", "libxkbcommon", "libz.so", "libgtk-", "libgdk", "libatk",
        "libatspi", "libcairo", "libpango", "libepoxy", "libgbm", "libharfbuzz", "libthai", "libdatrie", "libfribidi", "libgraphite2",
        "libpixman", "libmount.", "libblkid.", "libpcre", "libexpat.", "libuuid.", "libpng16.", "libbsd.", "libmd.", "libcap.",
        "libgcrypt.", "libgpg-error.", "liblz4.", "libjpeg.so", "libQt6EglF")
PLUGINS = ("platformthemes/libqgtk3", "platforms/libqeglfs", "platforms/libqminimalegl", "platforms/libqlinuxfb",
           "platforms/libqvnc", "egldeviceintegrations/")
a.binaries = [b for b in a.binaries if not (("/" not in b[0] and b[0].startswith(HOST)) or any(x in b[0] for x in PLUGINS)
                                            or "Qt/lib/libQt6EglF" in b[0])]
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="gem-rf", console=True, strip=False, upx=False)
coll = COLLECT(exe, a.binaries, a.datas, name="gem-rf", strip=False, upx=False)
