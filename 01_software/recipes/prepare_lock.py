"""只在所选构建工作区生成 pixi.lock。读本包归档，不安装，不改运行环境。"""
import argparse
from pathlib import Path
from urllib.parse import urlsplit

HERE = Path(__file__).resolve().parent
PACKAGES = HERE.parent / "packages" / "public"
CHANNEL = "https://conda.anaconda.org/conda-forge/"


def local_archive(url):
    if not url.startswith(CHANNEL):
        raise ValueError("构建锁含未登记的渠道 " + url)
    channel, platform, name = urlsplit(url).path.strip("/").split("/")
    if platform not in ("linux-64", "noarch") or not name.endswith((".conda", ".tar.bz2")):
        raise ValueError("不支持的归档 " + url)
    # 优先复用运行包。只有额外的编译、封装工具放在 toolchain。
    path = PACKAGES / channel / platform / name
    if not path.exists() and not path.is_symlink():
        path = HERE / "toolchain" / platform / name
    if not path.is_file() or path.resolve() != path or not path.stat().st_size:
        raise ValueError("构建包缺失、为空或含外链 " + str(path))
    return path, platform


def prepare(folder):
    target = folder / "pixi.lock"
    if folder.resolve() != folder or target.exists() or target.is_symlink() or (folder / ".pixi").exists():
        raise FileExistsError("请在未使用的新构建目录中执行 " + str(folder))
    if any(c in str(folder) for c in "\n\r#:\t"):
        raise ValueError("部署路径不能含换行、制表、冒号或 #")
    lines = (folder / "pixi.lock.in").read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != "version: 7":
        raise ValueError("构建工作区需要 Pixi 第 7 版锁")
    output = []
    items = set()
    for line in lines:
        if not line.lstrip().startswith("- conda: "):
            output.append(line)
            continue
        url = line.split("conda: ", 1)[1]
        path, platform = local_archive(url)
        output.append(line.replace(url, str(path)))
        if line.startswith("- conda:"):
            items.add(path)
            output.extend(["  subdir: " + platform, "  channel: " + CHANNEL])
    if not items:
        raise ValueError("未找到构建包")
    with target.open("x", encoding="utf-8") as stream:
        stream.write("\n".join(output) + "\n")
    print(folder.name, "已定位", len(items), "份本地归档，生成", target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", choices=["compiler", "pybuild", "rbuild", "packaging"])
    prepare(HERE / parser.parse_args().workspace)
