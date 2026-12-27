"""在已有 Pixi 环境中检查四个单步入口。只用临时模拟数据，配置仅读取两条软件路径。"""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "tests"))
from test_inputs import make_reference, make_panel, make_book


def launch(step, *args, reject=""):
    cmd = [str(BASE / "gwas"), "--project", str(project), step, *args]
    result = subprocess.run(cmd, text=True, capture_output=True)
    log = result.stdout + result.stderr
    if reject:
        if result.returncode == 0 or reject not in log:
            raise ValueError(f"本应拒绝 {cmd}\n{log}")
        print("PASS 按预期停止", step, reject)
    else:
        if result.returncode:
            raise ValueError(f"启动失败 {cmd}\n{log}")
        print("PASS", step, *args)


if __name__ == "__main__":
    setup = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE / "project.yaml"
    paths = yaml.safe_load(setup.read_text(encoding="utf8"))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        project = root / "project.yaml"
        project.write_text(f"data_root: {root}\npixi: {paths['pixi']}\nsoftware_manifest: {paths['software_manifest']}\n")
        ref, panel, study = root / "references" / "Demo", root / "panels" / "Set", root / "studies" / "Sheet"
        make_reference(ref)
        make_panel(panel, ids=["1", "001", "S01"], binary=True, extra=True)
        make_book(study)
        launch("02A", "Demo", "v8")
        if list(panel.glob("02*")):
            raise ValueError("发生未请求的面板步骤")
        launch("02B", "Set", "x", "--ref", "Demo@v8")
        if list(study.glob("02*")):
            raise ValueError("发生未请求的研究步骤")
        launch("02C", "Sheet", "measure2")
        if list(study.glob("02D*")):
            raise ValueError("发生未请求的合并")
        launch("02D", "Sheet", "z", "--panel", "Set@x", "--phenotype", "measure2")
        target = study / "02D_z" / "sample_map.tsv"
        with target.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        pairs = [(x["Sample_ID"], x["Phenotype_Row"]) for x in rows]
        if pairs != [("1", "5"), ("001", "3"), ("S01", "6"), ("other", "")]:
            raise ValueError(pairs)
        launch("02D", "Sheet", "z", "--panel", "Set@x", "--phenotype", "measure2", reject="输出已经存在")
        launch("02B", "Set", "other", "--ref", "Demo@none", reject="文件缺失")
        launch("02C", "Sheet", "../invalid", reject="invalid")
        if any(p.name.startswith("03") for p in root.rglob("*")):
            raise ValueError("出现范围外目录")
        print("PASS 独立执行、精确配对、错误传递和范围限制")
