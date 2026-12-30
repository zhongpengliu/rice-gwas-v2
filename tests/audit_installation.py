"""只读定位 01 完整性差异，保留原 full 检查的严格判定。请用共享 analysis 的 Python -I -B。"""
from pathlib import Path
import json
import os
import subprocess
import sys

software = (Path(__file__).resolve().parents[1]/"01_software/.pixi").resolve(strict=True).parent
sys.path.insert(0, str(software/"checks"))
from check_integrity import check_file, check_link, check_libraries
from verify_lock import installed

# 只比较相应解释器编译的内容，不运行被检查模块。
compare = r"""
from pathlib import Path
from importlib.util import source_from_cache, MAGIC_NUMBER
import json, sys, py_compile, tempfile, re
bad=[]
with tempfile.TemporaryDirectory() as td:
    dest=Path(td)/"ref.pyc"
    for name in json.load(sys.stdin):
        bytecode=Path(name)
        src=Path(source_from_cache(name))
        match=re.search(r"\.opt-(\d+)\.pyc$",name)
        opt=int(match[1]) if match else 0
        if not src.is_file() or src.is_symlink():
            bad.append(name)
            continue
        py_compile.compile(str(src),cfile=str(dest),doraise=True,optimize=opt)
        before,after=bytecode.read_bytes(),dest.read_bytes()
        if before[:4]!=MAGIC_NUMBER or before[16:]!=after[16:]:
            bad.append(name)
print(json.dumps(bad))
"""


def audit():
    archives, inventory = set(), {}
    caches, errors = {}, []
    for env, name, item, archive, private, direct in installed():
        if archive and archive not in archives:
            check_file(archive,item["sha256"])
            archives.add(archive)
        paths = item["paths_data"]["paths"]
        if sorted(item["files"]) != sorted(r["_path"] for r in paths):
            raise ValueError(f"{env}/{name} 路径记录不齐")
        inventory.setdefault(env,set()).update(item["files"])
        prefix=software/".pixi/envs"/env
        for row in paths:
            path=prefix/row["_path"]
            if not path.is_relative_to(prefix) or ".." in path.parts:
                raise ValueError(path)
            if row["path_type"]=="softlink":
                check_link(path,prefix)
                continue
            expected=row.get("sha256_in_prefix") or row.get("sha256")
            try:
                check_file(path,expected)
            except ValueError as exc:
                if (str(exc).startswith("实际内容不同") and path.suffix==".pyc"
                        and path.parent.name=="__pycache__"):
                    caches.setdefault(env,[]).append(str(path))
                else:
                    errors.append(str(exc))
    print("Verified archives",len(archives),flush=True)
    for env, registered in inventory.items():
        prefix=software/".pixi/envs"/env
        more=[]
        def fail(error):
            raise error
        for folder,dirs,files in os.walk(prefix,onerror=fail):
            base=Path(folder)
            if base==prefix:
                if (base/"conda-meta").is_symlink():
                    raise ValueError("conda-meta linked")
                dirs.remove("conda-meta")
            for name in files+[n for n in dirs if (base/n).is_symlink()]:
                p=base/name
                rel=str(p.relative_to(prefix))
                if rel in registered or (rel=="CACHEDIR.TAG" and not p.is_symlink()):
                    continue
                if not p.is_symlink() and p.parent.name=="__pycache__" and p.suffix==".pyc":
                    more.append(str(p))
                else:
                    errors.append(f"extra {p}")
        changed=caches.get(env,[])
        print(env,"registered",len(registered),"changed_pyc",len(changed),"extra_pyc",len(more),flush=True)
        if changed or more:
            stdout=subprocess.check_output([prefix/"bin/python","-I","-B","-c",compare],
                                          input=json.dumps(changed+more),text=True)
            mismatch=json.loads(stdout)
            print(env,"pyc_recompiled",len(more)+len(changed)-len(mismatch),"mismatch",len(mismatch),flush=True)
            errors.extend("pyc differs from source "+name for name in mismatch)
    print("Registered paths",sum(map(len,inventory.values())),"other discrepancies",len(errors),flush=True)
    for message in errors:
        print(message)
    if errors:
        raise ValueError("请核对差异项")
    for env,names in {"genotype":"bcftools bgzip tabix LDBlockShow PopLDdecay",
                      "analysis":"rsvg-convert pdfinfo pdftoppm pdftotext fc-match",
                      "annotation":"java bcftools","rmvp":"R","mrmlm":"R","gapit":"R"}.items():
        prefix=software/".pixi/envs"/env
        for name in names.split():
            check_libraries(prefix,prefix/("lib/R/bin/exec/R" if name=="R" else "bin/"+name))
        print("libraries",env,"PASS")
    print("Audit complete. Cache differences still count as differences in the original full check.")


if __name__=="__main__":
    audit()
