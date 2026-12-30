"""把单个同版本的重建包或一批重建包放进全新的 01 目录。只准备文件，不安装。"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import tarfile

RECIPES = Path(__file__).resolve().parent
BASE = RECIPES.parent


def archive_info(file):
    with tarfile.open(file, "r:bz2") as tar:
        item = json.load(tar.extractfile("info/index.json"))
    expected = "{name}-{version}-{build}.tar.bz2".format(**item)
    if file.name != expected or item["subdir"] != "linux-64" or file.resolve() != file:
        raise ValueError("软件包名、平台或位置不符 " + str(file))
    with file.open("rb") as stream:
        item["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
    item["size"] = file.stat().st_size
    return item


def updated_lock(text, env, previous, old, file, item):
    # 仅更新这一份本地归档的位置、大小和散列。版本和依赖变化需要重新求解。
    prefix = "@PACKAGES@/" + env + "/linux-64/"
    path = prefix + previous
    blocks = text.split("\n- conda: ")
    found = [i for i, block in enumerate(blocks) if block.startswith(path + "\n")]
    if len(found) != 1 or text.count(path) != 2:
        raise ValueError("模板中包记录缺失或重复 " + path)
    i = found[0]
    for key in ("sha256", "size"):
        before = "  " + key + ": " + str(old[key])
        after = "  " + key + ": " + str(item[key])
        if before not in blocks[i].splitlines():
            raise ValueError("原锁与渠道登记不符 " + previous)
        blocks[i] = blocks[i].replace(before, after)
    return "\n- conda: ".join(blocks).replace(path, prefix + file.name)


def stage(destination):
    dest = destination.resolve()
    if destination.is_symlink() or dest.exists() or BASE in dest.parents:
        raise FileExistsError("目标必须在当前 01 外且尚不存在 " + str(destination))
    manifest = (BASE / "pixi.toml").read_text()
    lock = (BASE / "pixi.lock.in").read_text()
    rows = [s.split("\t") for s in (BASE / "软件清单.tsv").read_text().splitlines()]
    changes = {}
    indexes = {}
    for file in sorted((RECIPES / "channel").glob("*/linux-64/*.tar.bz2")):
        env = file.parent.parent.name
        directory = BASE / "packages" / env / "linux-64"
        index = directory / "repodata.json"
        if index not in indexes:
            indexes[index] = json.loads(index.read_text())
        packages = indexes[index]["packages"]
        item = archive_info(file)
        name = item["name"]
        matches = [key for key in packages if packages[key]["name"] == name]
        if len(matches) != 1:
            raise ValueError("仅支持重建一个现行版本 " + name)
        previous = matches[0]
        old = packages[previous]
        if any(item[k] != old[k] for k in ("version", "depends", "subdir")):
            raise ValueError("版本、依赖或平台变化，请另行求解 " + name)
        if item["build_number"] <= old["build_number"] or (env, name) in changes:
            raise ValueError("每个软件只接收一个更高构建号 " + name)
        row, = [row for row in rows if row[:2] == [env, name]]
        if row[2:4] != [old["version"], old["build"]]:
            raise ValueError("清单与原渠道不符 " + name)
        row[3] = item["build"]
        # 清单里有些同环境的软件共用一个构建标签，只修改对应软件的行。
        pattern = r"(?m)^(" + re.escape(name) + r' = \{[^\n]*build = ")' + re.escape(old["build"]) + '"'
        manifest = re.sub(pattern, lambda m: m[1] + item["build"] + '"', manifest)
        lock = updated_lock(lock, env, previous, old, file, item)
        changes[env, name] = (directory / previous, file)
        del packages[previous]
        packages[file.name] = item
    if not changes:
        raise ValueError("recipes/channel 中没有待验收的重建包")

    # 明确选择发行内容，不带已安装环境、旧锁、测试输出或构建中间文件。
    def keep_out(folder, names):
        return [n for n in names if n in (".pixi", "__pycache__", "channel", "pixi.lock")
                or n.startswith("compiled-") or n.endswith(".pyc")]

    dest.mkdir()
    for name in ("bin", "checks", "recipes"):
        shutil.copytree(BASE / name, dest / name, ignore=keep_out)
    for name in ("README.md", "place_lock.py", "protect_workflow.py", "run_env.sh", "r_libs.sh"):
        shutil.copy2(BASE / name, dest / name)
    skip = set(indexes) | {v[0] for v in changes.values()}
    shutil.copytree(BASE / "packages", dest / "packages",
                    ignore=lambda d, names: [n for n in names if Path(d) / n in skip])
    for old_path, file in changes.values():
        shutil.copy2(file, dest / old_path.parent.relative_to(BASE) / file.name)
    for path, index in indexes.items():
        (dest / path.relative_to(BASE)).write_text(json.dumps(index, indent=2))
    (dest / "pixi.toml").write_text(manifest)
    (dest / "pixi.lock.in").write_text(lock)
    (dest / "软件清单.tsv").write_text("".join("\t".join(row) + "\n" for row in rows))
    print("候选目录", dest, "重建包数", len(changes), "请单独定位、安装和验收")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="尚不存在的候选 01 目录")
    stage(parser.parse_args().destination)
