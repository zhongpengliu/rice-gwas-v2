"""把一个目录制作成只供本项目使用的 Linux Conda 包。每次只处理一个包。"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
TOOLS = ROOT / "inputs/tools"
INPUT = ROOT / "inputs"


def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if src.is_dir():
        shutil.copytree(src, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    else:
        shutil.copy2(src, dst)


def executable(dst, text):
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(text)
    dst.chmod(0o755)


def rpath(binary, path):
    # 只修改暂存副本的动态库位置，避免从原 Conda 或构建环境加载。
    subprocess.run(["patchelf", "--set-rpath", path, binary], check=True)


def build(env, name, version, depends, stage, revision=0, series="rice202"):
    """stage 只向临时包根目录放文件。输出同名时拒绝重建。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", nargs="?")
    parser.add_argument("--revision", type=int, help="重建时指定更高的构建号，避免与已有归档同名")
    selected = parser.parse_args().revision
    if selected is not None:
        if selected <= revision:
            parser.error(f"构建号必须大于配方的初始构建号 {revision}")
        revision = selected
    out = ROOT / "channel" / env / "linux-64"
    out.mkdir(parents=True, exist_ok=True)
    tag = f"{series}_{env}_{revision}"
    archive = out / f"{name}-{version}-{tag}.tar.bz2"
    if archive.exists():
        raise FileExistsError(archive)
    with TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "prefix"
        prefix.mkdir()
        stage(prefix)
        files = sorted(str(p.relative_to(prefix)) for p in prefix.rglob("*") if p.is_file())
        if not files or any((prefix / f).is_symlink() for f in files):
            raise ValueError("空包或含未处理的软链接")
        info = prefix / "info"
        info.mkdir()
        meta = dict(name=name, version=version, build=tag, build_number=revision,
                    subdir="linux-64", platform="linux", arch="x86_64", depends=depends)
        (info / "index.json").write_text(json.dumps(meta))
        (info / "files").write_text("\n".join(files) + "\n")
        # 标准 Conda 文件清单。校验值用于包管理器的完整性检查。
        paths = []
        for f in files:
            src = prefix / f
            paths.append(dict(_path=f, path_type="hardlink", size_in_bytes=src.stat().st_size,
                              sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
            if f == "libexec/ld-render/.magick/type.xml":
                paths[-1].update(prefix_placeholder="__RICE_SOFTWARE_PREFIX__", file_mode="text")
        (info / "paths.json").write_text(json.dumps(dict(paths_version=1, paths=paths)))
        staged = Path(tmp) / archive.name
        with tarfile.open(staged, "w:bz2", compresslevel=3) as tar:
            tar.add(info, arcname="info")
            for f in files:
                tar.add(prefix / f, arcname=f)
        with staged.open("rb") as src, archive.open("xb") as dst:
            shutil.copyfileobj(src, dst)
    print(archive.name, len(files), "files")


def index(env):
    """每个渠道单独生成一次索引。需要修订的包要提高构建号。"""
    folder = ROOT / "channel" / env
    for subdir in ("linux-64", "noarch"):
        path = folder / subdir
        path.mkdir(parents=True, exist_ok=True)
        packages = {}
        for src in sorted(path.glob("*.tar.bz2")):
            with tarfile.open(src, "r:bz2") as tar:
                item = json.load(tar.extractfile("info/index.json"))
            item["size"] = src.stat().st_size
            with src.open("rb") as stream:
                item["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
            packages[src.name] = item
        if subdir == "linux-64" and not packages:
            raise FileNotFoundError(path)
        data = dict(info=dict(subdir=subdir), packages=packages, repodata_version=1)
        with (path / "repodata.json").open("x") as stream:
            json.dump(data, stream, indent=2)
        print(env, subdir, len(packages))


if __name__ == "__main__":
    import sys
    index(sys.argv[1])
