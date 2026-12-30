"""发布、迁移时单独执行。核对本地归档、全部登记链接及已安装文件内容，不生成校验清单。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
import subprocess
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_lock import BASE, installed


def check_file(path, expected):
    if path.is_symlink() or not path.is_file() or path.stat().st_nlink != 1:
        raise ValueError(f"文件缺失、替换为链接或存在硬链接 {path}")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError(f"实际内容不同 {path}")


def check_link(path, prefix):
    if not path.is_symlink() or not path.resolve(strict=True).is_relative_to(prefix):
        raise ValueError(f"断链或链接离开当前环境 {path}")


def check_libraries(prefix, binary):
    """ldd 只检查本项目中已核对的 Linux 动态程序。静态程序和私有加载器分开检查。"""
    binary = binary.resolve(strict=True)
    if not binary.is_relative_to(prefix):
        raise ValueError(f"程序不属于指定环境 {binary}")
    base = {"libc.so.6", "libpthread.so.0", "libm.so.6", "libdl.so.2", "librt.so.1",
            "libresolv.so.2", "libutil.so.1", "libnsl.so.1", "libcrypt.so.1"}
    # ldd 属于 Linux 诊断工具。固定语言，只接受已解析到真实文件的依赖。
    output = subprocess.check_output(["/usr/bin/ldd",binary],text=True,env=dict(os.environ, LC_ALL="C"))
    count = 0
    for row in output.splitlines():
        if " => " not in row:
            continue
        soname, target = row.strip().split(" => ",1)
        path = Path(target.rsplit(" (",1)[0])
        if not path.is_absolute() or not path.is_file():
            raise ValueError(f"动态库缺失 {row}")
        resolved = path.resolve()
        if resolved.is_relative_to(prefix):
            count += 1
        elif not (soname in base and resolved.parent in (Path("/lib64"),Path("/usr/lib64"),Path("/usr/lib/x86_64-linux-gnu"))):
            raise ValueError(f"加载其他环境的动态库 {row}")
    if not count:
        raise ValueError(f"未检查到预期的环境内动态库 {binary}")


def check_inventory(prefix, registered):
    """拒绝安装后额外插入的程序、模块和字体缓存。Pixi 自有记录不计入程序。"""
    def fail(error):
        raise error
    for folder, dirs, files in os.walk(prefix, onerror=fail):
        base = Path(folder)
        if base == prefix:
            if (base/"conda-meta").is_symlink():
                raise ValueError("环境元数据不能外链")
            dirs.remove("conda-meta")
        for name in files + [d for d in dirs if (base/d).is_symlink()]:
            path = base / name
            relative = str(path.relative_to(prefix))
            if relative == "CACHEDIR.TAG" and not path.is_symlink():
                continue
            if relative not in registered:
                raise ValueError(f"环境内存在未登记文件 {path}")


def check_batch(prefix, rows):
    stats = Counter()
    for r in rows:
        f = prefix / r["_path"]
        if not f.is_relative_to(prefix) or ".." in f.parts:
            raise ValueError(f"不合法路径 {f}")
        if r["path_type"] == "softlink":
            check_link(f, prefix)
            stats["links"] += 1
            continue
        # 二进制和脚本可能由 Pixi 重定位，应使用写入安装路径后的内容值。
        expected = r.get("sha256_in_prefix") or r.get("sha256")
        if not expected:
            raise ValueError(f"缺少实际文件的校验依据 {f}")
        check_file(f, expected)
        stats["files"] += 1
        stats["bytes"] += f.stat().st_size
    return stats


def verify():
    # 分批并发只读，保留原有全量检查。每批的异常在输出任何通过结论前传回。
    pending = []
    workers = min(8, os.process_cpu_count() or 1)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        checked = set()
        registered = defaultdict(set)
        counts = defaultdict(Counter)
        for env, name, item, archive, private, direct in installed():
            if archive and archive not in checked:
                check_file(archive, item["sha256"])
                checked.add(archive)
            prefix = BASE / ".pixi/envs" / env
            registered[env].update(item["files"])
            rows = item["paths_data"]["paths"]
            if sorted(item["files"]) != sorted(r["_path"] for r in rows):
                raise ValueError(f"{env}/{name} 路径记录不齐")
            for start in range(0, len(rows), 100):
                task = pool.submit(check_batch, prefix, rows[start:start+100])
                pending.append((env, task))
            counts[env]["packages"] += 1
        for env, task in pending:
            counts[env].update(task.result())
    for env, paths in registered.items():
        check_inventory(BASE / ".pixi/envs" / env, paths)
    print("环境\t包数\t实际文件\t内部链接\t读取字节数\t核对")
    for env, n in counts.items():
        print(env, n["packages"], n["files"], n["links"], n["bytes"], "PASS", sep="\t")
    print("归档实读", len(checked), "PASS", sep="\t")
    for env, tools in {"genotype":"bcftools bgzip tabix LDBlockShow PopLDdecay",
                       "analysis":"rsvg-convert pdfinfo pdftoppm pdftotext fc-match",
                       "annotation":"java bcftools", "rmvp":"R", "mrmlm":"R", "gapit":"R"}.items():
        prefix = BASE / ".pixi/envs" / env
        for tool in tools.split():
            path = "lib/R/bin/exec/R" if tool == "R" else "bin/" + tool
            check_libraries(prefix, prefix/path)
        print("动态库", env, tools, "PASS", sep="\t")


if __name__ == "__main__":
    verify()
