"""保留原版 ImageMagick 和 Ghostscript。只对绘图子进程使用与原镜像配套的加载器。"""
from package import ROOT, build, copy, executable


def stage(root):
    target = root / "libexec/ld-render"
    copy(ROOT / "render-source", target)
    copy(ROOT / "urw", target / "urw")
    # ImageMagick 会继续读宿主机 /etc 的字体配置。最后加载包内字体表。
    font_map = (target / "config/type-urw-base35.xml").read_text()
    font_map = font_map.replace("/usr/share/fonts/type1/urw-base35",
                                "__RICE_SOFTWARE_PREFIX__/libexec/ld-render/urw/urw-base35")
    (target / ".magick").mkdir()
    (target / ".magick/type.xml").write_text(font_map)
    (target / "fonts.conf").write_text("""<?xml version="1.0"?>
<fontconfig>
 <dir prefix="relative">fonts</dir>
 <cachedir prefix="xdg">fontconfig</cachedir>
 <alias><family>Helvetica</family><prefer><family>DejaVu Sans</family></prefer></alias>
</fontconfig>
""")
    for name in ("convert", "identify", "gs"):
        executable(root / "bin" / name, """#!/bin/sh
set -eu
d=$(dirname "$0")/../libexec/ld-render
export HOME="$d" XDG_CONFIG_HOME="$d"
export MAGICK_CONFIGURE_PATH="$d/config" MAGICK_CODER_MODULE_PATH="$d/modules"
export FONTCONFIG_FILE="$d/fonts.conf" FONTCONFIG_PATH="$d"
export GS_LIB="$d/ghostscript/Resource/Init:$d/ghostscript/lib:$d/ghostscript/Resource/Font"
export GS_FONTPATH="$d/fonts"
exec "$d/lib/ld-linux-x86-64.so.2" --library-path "$d/lib" "$d/bin/$(basename "$0")" "$@"
""")


build("genotype", "rice-ld-render", "6.9.11.60", ["coreutils"], stage, revision=1)
