"""用本项目 analysis 环境把单个 LD SVG 转为 PNG、单页 PDF。输出目录必须是新路径。"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.sax.saxutils import escape
from importlib.util import find_spec


def render(svg, out):
    prefix = Path(__file__).resolve().parents[3] / ".pixi/envs/analysis"
    if Path(sys.prefix).resolve() != prefix:
        raise RuntimeError("需要当前项目的 analysis 环境")
    if svg.suffix.lower() != ".svg" or not svg.is_file() or not svg.stat().st_size:
        raise ValueError("输入非有效 SVG 文件")
    out.mkdir()
    # 字体和程序均取自当前 Pixi 环境。独立缓存避免并行时写入软件目录。
    fonts = Path(find_spec("matplotlib").origin).parent / "mpl-data/fonts/ttf"
    font = fonts / "DejaVuSans.ttf"
    with TemporaryDirectory(dir=out) as private:
        config = Path(private).resolve() / "fonts.conf"
        config.write_text("<fontconfig><dir>" + escape(str(fonts)) + "</dir>"
                          "<cachedir prefix='xdg'>fontconfig</cachedir>"
                          "<alias><family>Arial</family><prefer><family>DejaVu Sans</family></prefer></alias>"
                          "</fontconfig>")
        env = dict(os.environ, XDG_CACHE_HOME=str(config.parent), FONTCONFIG_FILE=str(config),
                   FONTCONFIG_PATH=str(config.parent), HOME=str(config.parent))
        chosen = subprocess.check_output([prefix/"bin/fc-match", "-f", "%{file}", "Arial"],
                                         env=env, text=True)
        if not font.is_file() or Path(chosen).resolve() != font.resolve() or not font.resolve().is_relative_to(prefix):
            raise RuntimeError("字体解析到项目以外或字体不符 " + chosen)
        for fmt in ("png", "pdf"):
            dest = out / (svg.stem + "." + fmt)
            subprocess.run([prefix/"bin/rsvg-convert", "--format", fmt, "--background-color", "white",
                            "--output", dest, "--", svg.resolve()], check=True, env=env)
            if not dest.stat().st_size:
                raise RuntimeError(f"未生成图件 {dest}")
            print(dest.name, dest.stat().st_size, "bytes")
        print("font", font.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("svg", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    render(args.svg, args.out)
