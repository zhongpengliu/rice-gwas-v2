"""M4 模拟分支试验。仅在已准备的 Bench 上建立独立新编号，不运行已有批次。"""
from pathlib import Path
from copy import deepcopy
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common.files import records,valid,receive
from common.settings import load_yaml
from common.candidate_tables import read_gz
from common.post import POST
from m4_assets import coding
from m4_split import launch_sim


def verify(root,prefix,empty_tag):
    base=load_yaml(root/"main.yaml")
    assert root==Path(base["data_root"]) and (root/"truth.npy").is_file()
    ss=root/"studies"/base["study"]

    def run(branch,steps,change=None):
        cfg=deepcopy(base)
        tag=prefix+branch
        post=cfg["post_gwas"]
        for code,section in POST.items():
            post[section]["enabled"]=code[-1] in steps
            if code[-1] in steps:
                cfg["runs"][code]=tag
        if change:
            change(cfg)
        launch_sim(cfg,"post_gwas",tag)
        return {s:receive(root,ss/("07"+s+"_"+tag),ss.name) for s in steps}

    def complete(c):
        spec=dict(batch_id="complete")
        spec.update({"06A":"complete","07E":"complete07E","07F":"complete07F"})
        c["post_gwas"]["correction"]["source_runs"]=[spec]
    g=run("Whole","G",complete)["G"]
    assert all(r["M_Planned"]=="6" for r in records(g["coverage"]))
    print("PASS same-model undivided plan",flush=True)

    def modify(k,**args):
        return lambda c:c["post_gwas"][k].update(args)
    result=run("Limit","FG",modify("haplotype",min_total_samples=180))
    limited=list(records(result["G"]["corrected"]))
    assert len(limited)==6 and sum(r["QK_Net_Contrast_P"]=="NA" for r in limited)==3
    assert all(r["M_Planned"]=="6" and r["M_Batch"]=="6" for r in limited)
    assert all(r["BH_Planned"]=="NA" and r["M_Trait"]=="0" and r["BH_Batch"]=="NA"
               for r in limited if r["Haplotype_Test_Status"]=="TOO_FEW_SAMPLES")
    assert {r["Depth_Audit_Status"] for r in records(result["F"]["depth"])}=={"OK"}
    print("PASS inestimable 3/6 reserved for plan, DP still available",flush=True)

    result=run("Alt","EFG",modify("prioritize",source_model="gemma"))
    assert {r["Functional_Model"] for r in records(result["G"]["corrected"])}=={"gemma"}
    print("PASS explicit alternative GEMMA functional evidence",flush=True)

    result=run("Zero","BCDEFG",modify("consensus",min_hom=120))
    assert not list(records(result["B"]["windows"]))
    assert not list(read_gz(result["D"]["functional"])) and not list(read_gz(result["E"]["all_genes"]))
    assert all(not list(records(result[s][alias])) for s,alias in
               [("D","window_qc"),("D","scores"),("E","top"),("F","contrasts"),("F","depth"),
                ("F","missing"),("F","pairs"),("G","corrected")])
    cover=list(records(result["G"]["coverage"]))
    assert len(cover)==3 and all(r["M_Planned"]=="0" and r["Status"]=="ZERO_CANDIDATES" for r in cover)
    print("PASS no windows, 3 traits, M=0, no fictitious tests",flush=True)

    result=run("Tiles","BCDEFG",modify("consensus",max_snps=60))
    summary=list(records(result["C"]["summary"]))
    usable={(r["Trait_ID"],r["Window_ID"]) for r in summary if r["Score_Eligible"]=="1"}
    genes=list(read_gz(result["E"]["all_genes"]))
    assert len(summary)>len(usable)>0 and genes
    for row in genes:
        if row["Evidence_Window"]!="NA":
            assert (row["Trait_ID"],row["Evidence_Window"]) in usable
        else:
            assert row["Dim1"]=="NA"
    print("PASS tiles",len(summary),"eligible",len(usable),"genes",len(genes),flush=True)

    ref=root/"references"/base["reference"]
    if not (ref/("02E_"+empty_tag)).is_dir():
        coding(root,empty_tag)
        cfg=deepcopy(base)
        cfg["annotations"].update(enabled=True,manifest="annotations_"+empty_tag+".yaml")
        cfg["runs"]["02E"]=empty_tag
        launch_sim(cfg,"input_annotations",prefix+"Ref")
    def other(c):
        c["runs"]["02E"]=empty_tag
        c["annotations"].update(enabled=True,manifest="annotations_"+empty_tag+".yaml")
    result=run("GeneFree","ADEFG",other)
    states={r["Status"] for r in records(result["D"]["window_qc"])}
    cover={r["Trait_ID"]:r["Status"] for r in records(result["G"]["coverage"])}
    assert states=={"SCORED","NO_REFERENCE_GENES"} and cover["Reverse"]=="ZERO_CANDIDATES"
    print("PASS gene-free window distinct from unexpected empty output",flush=True)


if __name__=="__main__":
    verify(Path(sys.argv[1]).resolve(),valid(sys.argv[2]),"empty")
