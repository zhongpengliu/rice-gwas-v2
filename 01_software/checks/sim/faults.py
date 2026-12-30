"""只操作新建的微型副本。逐一验证错版、损坏、同名外部程序和动态库的拒绝路径。"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

base = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/"checks"))
from check_integrity import check_file, check_libraries
from verify_lock import check_build

if Path(sys.prefix).resolve() != base/".pixi/envs/analysis":
    raise ValueError("请使用当前工程的 analysis 环境")


def reject(reason, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        print("PASS", reason, str(exc))
    else:
        raise AssertionError("没有拦截 " + reason)


def corrupt_copy(source, expected, reason):
    trial = scratch/source.name
    shutil.copyfile(source, trial)
    check_file(trial, expected)
    with trial.open("r+b") as f:
        byte = f.read(1)[0]
        f.seek(0)
        f.write(bytes([byte ^ 1]))
    reject(reason, check_file, trial, expected)


prefix = base/".pixi/envs/genotype"
meta, = (prefix/"conda-meta").glob("ldblockshow-*.json")
item = json.loads(meta.read_bytes())
archive = base/"packages/genotype/linux-64"/item["fn"]
check_build(item,archive,"genotype")
reject("软件版本不符",check_build,dict(item,version="0"),archive,"genotype")
with TemporaryDirectory() as tmp:
    scratch = Path(tmp)
    reject("文件缺失",check_file,scratch/"missing","")
    corrupt_copy(archive,item["sha256"],"归档单字节变化")
    row, = [p for p in item["paths_data"]["paths"] if p["_path"]=="bin/LDBlockShow"]
    binary = prefix/row["_path"]
    corrupt_copy(binary,row.get("sha256_in_prefix") or row["sha256"],"程序等长变化")
    # 不执行伪程序。预检查应先拦截放在 PATH 前面的同名程序。
    (scratch/"bcftools").symlink_to("/bin/false")
    env = dict(os.environ, CONDA_PREFIX=str(prefix), PATH=f"{scratch}:{prefix}/bin")
    test = subprocess.run([prefix/"bin/bash","checks/check_bins.sh","genotype"],cwd=base,env=env,
                          text=True,capture_output=True)
    assert test.returncode == 1 and "工具未由当前环境提供 bcftools" in test.stderr, test.stderr
    print("PASS 同名外部程序被拒绝")
    check_libraries(prefix,binary)
    # 只在这个测试进程中指定另一份库，ldd 读取链接信息，不运行被测程序。
    shutil.copyfile(prefix/"lib/libz.so.1",scratch/"libz.so.1")
    os.environ["LD_LIBRARY_PATH"] = str(scratch)
    reject("外部动态库", check_libraries,prefix,binary)
print("PASS 六种隔离反例")
