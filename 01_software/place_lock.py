"""仅在新位置定位锁文件。普通安装读 packages，--offline 另需 packages/public 的完整归档。"""
import argparse
from pathlib import Path
from urllib.parse import urlparse
import re

PUBLIC = "https://conda.anaconda.org/"
ROOT = Path(__file__).resolve().parent


def render(root, offline=False):
    packages = root / "packages"
    template = (root / "pixi.lock.in").read_text(encoding="utf-8")
    if not template.startswith("version: 7\n") or "@PACKAGES@" not in template:
        raise ValueError("需要本项目的 Pixi 第 7 版锁模板")
    if any(char in str(packages) for char in "\n\r#:\t"):
        raise ValueError("安装路径不能含换行、制表、冒号或 #")
    lock = template.replace("file://@PACKAGES@", packages.as_uri()).replace("@PACKAGES@", str(packages))
    if not offline:
        return lock
    # 保留上游渠道和构建记录。只把下载地址改为本地包，同时补回 URL 原本隐含的子平台。
    lines = []
    for line in lock.splitlines():
        if "conda: " + PUBLIC not in line:
            lines.append(line)
            continue
        url = line.split("conda: ")[1]
        channel, platform, filename = urlparse(url).path.strip("/").split("/")
        if channel not in ("conda-forge", "bioconda") or platform not in ("noarch", "linux-64"):
            raise ValueError("不支持的渠道或平台 " + url)
        path = packages / "public" / channel / platform / filename
        lines.append(line.replace(url, str(path)))
        if line.startswith("- conda:"):
            lines.extend(["  subdir: " + platform, "  channel: " + PUBLIC + channel + "/"])
    return "\n".join(lines) + "\n"


def write_new_lock(root, offline):
    target = root / "pixi.lock"
    if target.exists() or target.is_symlink() or (root / ".pixi/envs").exists():
        raise FileExistsError("已有锁文件或环境，请在新的空安装位置部署")
    data = render(root, offline)
    local = [Path(p) for p in re.findall(r"^- conda: (/.+)$", data, re.M)]
    for path in local:
        if (not path.is_file() or path.is_symlink() or path.resolve() != path
                or root / "packages" not in path.parents or path.stat().st_size == 0):
            raise ValueError("缺包或安装包路径不独立 " + str(path))
    if not local or (offline and "\n- conda: https:" in data):
        raise ValueError("本地安装包记录不完整")
    with target.open("x", encoding="utf-8") as f:
        f.write(data)
    print("已定位", len(local), "个本地包。下一步单独核对锁文件。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="使用解包后的完整离线发行包")
    write_new_lock(ROOT, parser.parse_args().offline)
