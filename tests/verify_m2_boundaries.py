"""对 prepare_m2.py 的模拟面板新建一个表型恰为 PC1 的研究，验证不同模型独立判定。"""
from pathlib import Path
import sys
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import records,save,valid
from common.settings import load_yaml
from native import launch


def check(root, study):
    cfg = load_yaml(root/"Study.yaml")
    if not __debug__ or Path(cfg["data_root"])!=root or not (root/"truth.npy").is_file():
        raise ValueError("仅供模拟数据验收")
    panel = root/"panels"/cfg["panel"]
    pc = list(records(panel/"05B_r1/pcs.tsv"))
    dest = root/"studies"/valid(study)
    dest.mkdir()
    (dest/"study.yaml").write_text("phenotype: observations.tsv\nid_column: Line\n")
    save(dest/"observations.tsv","Line AliasPC",([row["Sample_ID"],row["PC1"]] for row in reversed(pc)))
    save(dest/"trait_plan.tsv","Source_Column Trait_ID Method Planned_Role Zero_Policy Unit Missing_Codes",
         [["AliasPC","AliasPC","raw","PRIMARY","keep","unitless","NA"]])
    cfg["study"] = study
    gwas = cfg["gwas"]
    for key in ("emmax","emmax_k","rmvp_mlm","farmcpu","loco","conditional","bpea","pcs"):
        gwas[key]["enabled"] = True
    gwas["pcs"]["counts"] = [0,2,4,100]
    project = root/(study+".yaml")
    with project.open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    for target in ("input_traits","input_match","phenotype_qc","gwas"):
        r = launch(project,target)
        if r.returncode:
            raise RuntimeError((r.stdout+r.stderr)[-3300:])

    def table(step, name="summary.tsv"):
        return list(records(dest/("06"+step+"_r1")/name))
    assert table("A","plan.tsv")[0]["Use"]=="RUN"
    for step in "BCDFKM":
        row, = table(step,"discovery/summary.tsv" if step=="D" else "summary.tsv")
        print(step,row["Status"],flush=True)
        assert row["Status"]=="CONSTANT_OR_CONFOUNDED"
    assert table("L")[0]["Status"]=="OK" and int(table("L")[0]["Valid"])>0
    assert not table("C","leads.tsv") and not table("E","signals.tsv")
    for step in "CE":
        assert "NO_VALID_TRAIT" in (dest/("06"+step+"_r1")/"report.md").read_text()
    assert table("P")[0]["Status"]=="SOURCE_UNAVAILABLE"
    assert {r["Analysis"]:r["Status"] for r in table("J")}=={
        "PC0":"OK","PC2":"CONSTANT_OR_CONFOUNDED","PC4":"BASELINE","PC100":"PC_UNAVAILABLE"}
    print("PASS PC1-confounded phenotype held only for affected models, K-only models estimable")


if __name__=="__main__":
    check(Path(sys.argv[1]).resolve(),sys.argv[2])
