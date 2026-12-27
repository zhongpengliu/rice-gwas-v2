"""所有路径由明确的工程根目录和相对位置决定，拒绝链接跳转和已有输出。"""
from pathlib import Path


def relative_name(value):
    return (type(value) is str and value.isprintable() and "\\" not in value
            and not Path(value).is_absolute()
            and all(part.strip() == part and part not in ("", ".", "..") for part in value.split("/")))


def inside(folder, relative):
    """数据、参数与输出逐级检查。不能借用同一项目内别的批次的软链接。"""
    if not relative_name(relative) or folder.is_symlink():
        raise ValueError(f"路径越界或包含无效分量 {folder} / {relative!r}")
    path = folder
    for part in relative.split("/"):
        path = path / part
        if path.is_symlink():
            raise ValueError(f"批次或资源路径不能经过软链接 {path}")
    return path


def required_file(folder, relative):
    path = inside(folder, relative)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"文件缺失或为空 {path}")
    return path


def distinct_files(files):
    """同一设备和 inode 表示同一文件。允许内容相同的独立副本。"""
    seen = {}
    for role, path in files.items():
        stat = path.stat()
        key = stat.st_dev, stat.st_ino
        if key in seen:
            raise ValueError(f"{seen[key]} 与 {role} 指向同一实际文件 {path}")
        seen[key] = role


def new_directory(folder, name):
    """一个任务一个新目录。已有目录或同名文件直接停止，禁止原地续写。"""
    target = inside(folder, name)
    try:
        target.mkdir(mode=0o700)
    except FileExistsError as exc:
        raise FileExistsError(f"输出已经存在，已停止。请使用新编号 {target}") from exc
    return target
