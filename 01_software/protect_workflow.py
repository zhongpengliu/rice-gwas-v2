"""离线安装后单独执行。保护 workflow 的 Python 库目录，避免绕过激活直接运行时重写缓存。"""
import os
from pathlib import Path
import sys
import sysconfig


def protect(library):
    def fail(error):
        raise error

    count = 0
    for folder, _, files in os.walk(library, onerror=fail):
        path = Path(folder)
        # CPython 先建临时文件再改名，因此保护缓存目录和可能新建缓存的源码目录。
        if path.name == "__pycache__" or any(name.endswith(".py") for name in files):
            mode = path.stat().st_mode
            if mode & 0o222:
                path.chmod(mode & ~0o222)
            if os.access(path, os.W_OK):
                raise PermissionError(f"仍有目录写权限 {path}")
            count += 1
    if not count:
        raise ValueError("未发现 Python 库目录")
    return count


if __name__ == "__main__":
    prefix = Path(__file__).resolve().parent / ".pixi/envs/workflow"
    library = Path(sysconfig.get_path("stdlib"))
    if (prefix != prefix.resolve(strict=True) or Path(sys.prefix).resolve() != prefix
            or not library.resolve(strict=True).is_relative_to(prefix)
            or not sys.flags.isolated or not sys.dont_write_bytecode):
        raise SystemExit("只允许本目录独立安装的 workflow/bin/python -I -B，不能操作共享链接")
    print("PASS workflow Python 只读目录", protect(library))
