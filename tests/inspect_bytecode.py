"""共享 workflow 缓存的补充只读检查。核对可执行内容，不改变原 full 对文件差异的判定。"""
from pathlib import Path
import datetime
import hashlib
import importlib.util
import json
import marshal
import re
import sys
import types


def same(a, b):
    """逐层比较同版本 CPython 代码对象，包含指令、常量、行号和异常表。"""
    if type(a) is not type(b):
        return False
    if isinstance(a, types.CodeType):
        return all(same(getattr(a,key),getattr(b,key)) for key in dir(a)
                   if key.startswith("co_") and not callable(getattr(a,key)))
    if isinstance(a, tuple):
        return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    return a==b


def verify():
    root=Path(sys.prefix).resolve()
    if root != (Path(__file__).resolve().parents[1]/"01_software/.pixi/envs/workflow").resolve():
        raise ValueError("请用共享 01 的 workflow Python 运行")
    registered={}
    for item in (root/"conda-meta").glob("*.json"):
        for r in json.loads(item.read_bytes())["paths_data"]["paths"]:
            path=root/r["_path"]
            if path.suffix==".pyc":
                registered[path]=r.get("sha256_in_prefix") or r["sha256"]
    times=[]
    changed=extra=0
    for path in root.rglob("*.pyc"):
        if path.is_symlink():
            raise ValueError(f"缓存是链接 {path}")
        payload=path.read_bytes()
        if hashlib.sha256(payload).hexdigest()==registered.get(path):
            continue
        if path in registered:
            changed+=1
        else:
            extra+=1
        times.append(path.stat().st_mtime)
        src=Path(importlib.util.source_from_cache(str(path)))
        if not src.is_file() or src.is_symlink() or payload[:4]!=importlib.util.MAGIC_NUMBER:
            raise ValueError(f"缓存缺少对应源码或解释器版本错误 {path}")
        match=re.search(r"\.opt-(\d+)\.pyc$",str(path))
        opt=int(match[1]) if match else 0
        ref=compile(src.read_bytes(),str(src),"exec",dont_inherit=True,optimize=opt)
        if not same(ref,marshal.loads(payload[16:])):
            raise ValueError(f"编译内容不同 {src}")
    if times:
        print("cache mtime",datetime.datetime.fromtimestamp(min(times)),datetime.datetime.fromtimestamp(max(times)))
    print("PASS code objects",len(times),"different file hashes",changed,"additional files",extra)
    if times:
        raise ValueError("缓存与安装记录存在差异")


if __name__=="__main__":
    verify()
