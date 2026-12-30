"""用 analysis 的 python -I -B tests/compare_software.py 旧01目录 新01目录，只读比较安装差异。"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tomllib


def inventory(root):
    envs = root / ".pixi/envs"
    names = set(tomllib.loads((root / "pixi.toml").read_text())["environments"])
    # Pixi --all 也会创建不含任何包的 default 空目录。真正有包时必须纳入核对。
    installed = {p.parent.name for p in envs.glob("*/conda-meta")
                 if p.parent.name != "default" or any(p.glob("*.json"))}
    if names != installed or not {"workflow", "gwas"} <= names:
        raise ValueError(f"{root} 环境清单与安装目录不符 {names ^ installed}")
    packages, registered = {}, {}
    for env in sorted(names):
        records = {}
        for path in (envs / env / "conda-meta").glob("*.json"):
            item = json.loads(path.read_bytes())
            name = item["name"]
            if name in records or not item.get("sha256"):
                raise ValueError(f"重复登记或缺少归档摘要 {path}")
            records[name] = item["version"], item["build"], item["sha256"]
            if env == "workflow":
                for row in item["paths_data"]["paths"]:
                    key = row["_path"]
                    if key.endswith(".pyc"):
                        registered[key] = row.get("sha256_in_prefix") or row["sha256"]
        if not records:
            raise ValueError(f"{env} 没有安装记录")
        packages[env] = records
    return packages, registered


def differences(root, registered):
    """以各自的安装记录为准，允许安装前缀不同。"""
    prefix = root / ".pixi/envs/workflow"
    changed, extra, seen = set(), set(), set()
    def fail(error):
        raise error
    for folder, _, files in os.walk(prefix, onerror=fail):
        for name in files:
            if not name.endswith(".pyc"):
                continue
            path = Path(folder) / name
            if path.is_symlink():
                raise ValueError(f"缓存不能是链接 {path}")
            key = str(path.relative_to(prefix))
            seen.add(key)
            if key not in registered:
                extra.add(key)
            elif hashlib.sha256(path.read_bytes()).hexdigest() != registered[key]:
                changed.add(key)
    missing = registered.keys() - seen
    if missing:
        raise ValueError(f"缺少登记缓存 {len(missing)} 个，例如 {min(missing)}")
    return changed, extra


def compare(old, new):
    before, old_files = inventory(old)
    after, new_files = inventory(new)
    if before.keys() != after.keys():
        raise ValueError(f"新旧环境集合不同 {before.keys() ^ after.keys()}")
    print("环境\t原包数\t新包数\t版本、构建、归档摘要一致的旧包数")
    for env, records in before.items():
        current = after[env]
        added = current.keys() - records.keys()
        changed = [name for name in records if current.get(name) != records[name]]
        if changed or added != ({"bpea"} if env == "gwas" else set()):
            raise ValueError(f"{env} 删除或变更 {changed}，新增 {sorted(added)}")
        print(env, len(records), len(current), len(records), sep="\t")
    print("保留原记录", sum(map(len, before.values())), "新增 gwas/bpea", *after["gwas"]["bpea"])
    if old_files.keys() != new_files.keys():
        raise ValueError("workflow 新旧登记缓存路径不同")
    changed, extra = differences(old, old_files)
    changed_now, extra_now = differences(new, new_files)
    print("workflow 登记缓存数", len(old_files))
    print("旧版内容不符", len(changed), "新版对应位置恢复", len(changed - changed_now))
    print("旧版未登记", len(extra), "新版对应位置不再存在", len(extra - extra_now))
    print("新版内容不符", len(changed_now), "新版未登记", len(extra_now))
    if changed_now or extra_now:
        raise ValueError(f"新版仍有缓存差异，例如 {min(changed_now | extra_now)}")
    print("PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    args = parser.parse_args()
    compare(args.old, args.new)
