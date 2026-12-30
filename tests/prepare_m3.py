"""仅在全新目录准备独立的模拟对照。用交错编号、三亚群、负链基因与边界样本量验证 07A/B。"""
import csv
import gzip
from pathlib import Path
import sys

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import records,save
from native import launch
from simulate_05 import build


def execute(config,rule):
    task = launch(config,rule,cores=4)
    if task.returncode:
        raise RuntimeError((task.stdout+task.stderr)[-4000:])
    print("PASS",rule,flush=True)


def make(root):
    build(root,"Small")
    ref = root/"references/Plant"
    (ref/"annotations.yaml").write_text("assembly: Demo\ngff3: demo.gff3\n")
    # 第三条染色体不含基因。空隙基因在零扩窗对照中不含标记。
    with (ref/"demo.gff3").open("x") as f:
        print("##gff-version 3",file=f)
        for c,start,end,strand,gene in [
                (1,1,8000,"+","Start"),(1,15000,24100,"-","Reverse"),
                (2,500,600,"+","Gap"),(2,45000,56500,"-","End")]:
            print(f"LG_{c:02d}","demo","gene",start,end,".",strand,".","ID="+gene,sep="\t",file=f)
    for rule in ("input_annotations","population_structure"):
        execute(root/"demo.yaml",rule)
    study = root/"studies/Edge"
    study.mkdir(parents=True)
    (study/"study.yaml").write_text("phenotype: measurements.tsv\nid_column: Line\n")
    ids = [x.split()[1] for x in (root/"panels/Small/03E_r1/panel.fam").read_text().splitlines()]
    g = np.load(root/"truth.npy")
    rng = np.random.default_rng(75431)
    values = {}
    for i,size in enumerate((49,50,len(ids))):
        y = 12 + (.75+i/2)*g[3+i]+rng.normal(size=len(ids))
        y[rng.permutation(len(ids))[size:]] = np.nan
        values["Test"+str(size)] = y
    save(study/"measurements.tsv",["Line",*values],
         ([ids[i],*(format(v[i],".15g") if np.isfinite(v[i]) else "NA" for v in values.values())]
          for i in rng.permutation(len(ids))))
    save(study/"trait_plan.tsv","Source_Column Trait_ID Method Planned_Role Zero_Policy Unit Missing_Codes",
         ([k,k,"raw","PRIMARY","keep","mm","NA"] for k in values))
    cfg = yaml.safe_load((BASE/"tests/project.example").read_text())
    cfg.update(data_root=str(root),reference="Plant",panel="Small",study="Edge")
    cfg["genotype_qc"]["identity"]["min_shared_snps"] = 50
    cfg["phenotype_qc"]["columns"].update(max_missing=.6,min_samples=30)
    cfg["post_gwas"].update(magma=dict(enabled=True),consensus=dict(enabled=True,grading="summary"),
                            finemap=dict(enabled=False))
    project = root/"Edge.yaml"
    with project.open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    for rule in ("input_traits","input_match","phenotype_qc","gwas","post_gwas"):
        execute(project,rule)
    cfg["runs"] = {"07A":"zero"}
    cfg["post_gwas"]["magma"].update(upstream_bp=0,downstream_bp=0)
    with (root/"Zero.yaml").open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    execute(root/"Zero.yaml","post_magma")
    verify(study)


def verify(study):
    normal = study/"07A_r1"
    genes = {r["Gene_ID"]:r for r in records(normal/"gene_loc.tsv")}
    for name,a,b in [("Start",1,9000),("Reverse",14000,26100),("End",44000,56500)]:
        assert int(genes[name]["Window_Start"])==a and int(genes[name]["Window_End"])==b
    for path,count in ((normal,4),(study/"07A_zero",3)):
        summary = {int(r["N"]):r for r in records(path/"summary.tsv")}
        assert set(summary)=={49,50,90},summary
        assert summary[49]["Status"]=="INSUFFICIENT_N" and summary[49]["Tested"]=="NA"
        assert all(summary[n]["Status"]=="OK" and int(summary[n]["BH_N"])==count for n in (50,90))
        with gzip.open(path/"magma_genes.tsv.gz","rt") as f:
            gap = [r for r in csv.DictReader(f,delimiter="\t") if r["Gene_ID"]=="Gap" and r["N"]!="49"]
            assert len(gap)==2
            assert all(r["Status"]==("OK" if count==4 else "NO_MARKERS") for r in gap)
    b = study/"07B_r1"
    assert not list(records(b/"windows.tsv"))
    regions = list(records(b/"regions.tsv"))
    assert regions and all(r["Evidence_Tier"]=="NOT_GRADED" for r in regions)
    assert not any(r["Name"]=="meff_table" for r in records(b/"inputs.tsv"))
    print("PASS N=49 skipped, N=50 and 90 tested, both strands, edges, no marker, no gene, summary-only 07B")


if __name__=="__main__":
    make(Path(sys.argv[1]).resolve())
