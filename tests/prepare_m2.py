"""仅在空目录构造测试输入。各步骤用独立 Snakemake 目标，绝不使用正式配置。"""
import sys
from pathlib import Path
import yaml
from simulate_05 import build, CASES
from simulate_06 import prepare
from native import launch


def upstream(root, case):
    build(root, case)
    ref = root/"references/Plant"
    (ref/"annotations.yaml").write_text("assembly: Demo\ngff3: demo.gff3\n")
    with (ref/"demo.gff3").open("x") as f:
        print("##gff-version 3", file=f)
        for i,row in enumerate((ref/"map.tsv").read_text().splitlines()):
            print(row.split()[0],"demo","gene",1,25100,".","+",".","ID=gene"+str(i),file=f,sep="\t")
    cfg = yaml.safe_load((root/"demo.yaml").read_text())
    for name in ["hd_panel","sparse_panel","rmvp_shared","emmax_shared"]:
        cfg["population_structure"][name]["enabled"] = True
    project = root/"upstream.yaml"
    with project.open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    for step in ["input_annotations","population_structure"]:
        run = launch(project,step,cores=4)
        if run.returncode:
            raise RuntimeError((run.stdout+run.stderr)[-3000:])
    prepare(root,case,"Study")
    cfg = yaml.safe_load((root/"Study.yaml").read_text())
    for key, item in cfg["gwas"].items():
        if "enabled" in item:
            item["enabled"] = True
    cfg["gwas"]["emmax"]["sxx_check"] = True
    with (root/"all.yaml").open("x") as f:
        yaml.safe_dump(cfg, f, sort_keys=False)


if __name__ == "__main__":
    case = sys.argv[2]
    if case not in CASES:
        raise ValueError(case)
    upstream(Path(sys.argv[1]).resolve(),case)
