"""用 Linux x86_64 发行原件制作本地 gwas 包，输入见 inputs，产物见 channel/gwas/linux-64。"""
import hashlib
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from package import INPUT, build, executable

RELEASE = "BPEA-0.1.0-linux-x86_64"
SOURCE = INPUT / (RELEASE + ".tar.gz")
SHA256 = "58ee0142e6ed744d4ad21be511e055f77e381d60e237b12f67efee25fa6d4e34"


def stage(prefix):
    # 原件含私有运行时、许可说明和模拟输入，保持相对位置。只新增 Pixi 内的命令入口。
    with SOURCE.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA256:
            raise ValueError("BPEA 发行原件与登记内容不符")
    dest = prefix / "share/bpea"
    dest.parent.mkdir()
    with tarfile.open(SOURCE) as bundle:
        bundle.extractall(dest.parent, filter="data")
    (dest.parent / RELEASE).rename(dest)
    for rel in ["bpea", "runtime/bpea", "LICENSE", "examples/input/panel.bed"]:
        if not (dest / rel).is_file():
            raise FileNotFoundError(dest / rel)
    executable(prefix / "bin/bpea", '''#!/bin/sh
exec "$(dirname "$0")/../share/bpea/bpea" "$@"
''')


if __name__ == "__main__":
    build("gwas", "bpea", "0.1.0", ["coreutils", "__glibc >=2.28"], stage, series="rice500")
