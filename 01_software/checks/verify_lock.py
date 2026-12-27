"""在 01_software 的 analysis 环境核对清单、锁、构建和实际安装来源，不安装或修改文件。"""
import json
from pathlib import Path
import sys
import tomllib
from urllib.parse import unquote, urlparse

import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
from place_lock import render


def check_build(item, file, env):
    name, version, build = file.name.removesuffix(".tar.bz2").removesuffix(".conda").rsplit("-", 2)
    if (item["name"], item["version"], item["build"], item["fn"]) != (name, version, build, file.name):
        raise ValueError(f"{env} 构建不一致 {name}")


def installed(root=BASE):
    if Path(sys.prefix).resolve() != root / ".pixi/envs/analysis":
        raise ValueError("请通过当前项目的 analysis 环境检查")
    manifest = tomllib.loads((root / "pixi.toml").read_text())
    raw = (root / "pixi.lock").read_text()
    if raw not in (render(root), render(root, True)):
        raise ValueError("本机锁与发行锁不符")
    lock = yaml.safe_load(raw)
    records = {r["conda"]: r for r in lock["packages"]}
    if len(records) != len(lock["packages"]):
        raise ValueError("重复锁记录")
    for env in manifest["environments"]:
        deps = manifest["feature"][env]["dependencies"]
        prefix = root / ".pixi/envs" / env
        if prefix.resolve(strict=True) != prefix:
            raise ValueError(f"{env} 环境根目录为外链")
        files = lock["environments"][env]["packages"]["rice-linux"]
        byname = {}
        for file in (prefix / "conda-meta").glob("*.json"):
            item = json.loads(file.read_bytes())
            name = item["name"]
            if name in byname:
                raise ValueError(f"{env} 重复安装 {name}")
            byname[name] = item
        if len(byname) != len(files) or not deps.keys() <= byname.keys():
            raise ValueError(f"{env} 缺包或存在额外包")
        for name, spec in deps.items():
            if isinstance(spec, str):
                spec = {"version": spec}
            data = byname[name]
            if spec["version"] != "==" + data["version"] or spec.get("build", data["build"]) != data["build"]:
                raise ValueError(f"{env} 依赖未精确锁定或不符 {name}")
        for entry in files:
            path = entry["conda"]
            file = Path(path)
            name = file.name.rsplit("-", 2)[0]
            item = byname.pop(name)
            check_build(item, file, env)
            if records[path]["sha256"] != item.get("sha256"):
                raise ValueError(f"{env} 软件登记不一致 {name}")
            local = file.is_absolute()
            if local:
                url = urlparse(item["url"])
                if (url.scheme != "file" or unquote(url.path) != path or not file.is_file()
                        or file.resolve() != file or root / "packages" not in file.parents):
                    raise ValueError(f"{env} 安装归档路径不符 {name}")
            elif item["url"] != path or not path.startswith("https://conda.anaconda.org/"):
                raise ValueError(f"{env} 公共渠道不符 {name}")
            private = local and root / "packages/public" not in file.parents
            yield env, name, item, file if local else None, private, name in deps


if __name__ == "__main__":
    from collections import Counter, defaultdict
    totals = defaultdict(Counter)
    for env, name, item, file, private, direct in installed():
        totals[env].update(direct=int(direct), records=1, private=int(private))
    print("环境\t直接依赖\t实际安装\t专用包\t核对")
    for env, n in totals.items():
        print(env, n["direct"], n["records"], n["private"], "PASS", sep="\t")
    total = sum(totals.values(), Counter())
    print("合计", total["direct"], total["records"], total["private"], "PASS", sep="\t")
