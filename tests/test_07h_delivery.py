"""07H 文件级模拟。只构造上游交接，不执行 GWAS 或 07B。临时目录退出时释放。"""
from contextlib import redirect_stdout
from importlib import import_module
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import sys
import unittest

import numpy as np
import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests"),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from common import files
from common.association import Study
from common.post import FORMAL, CONSENSUS_FILES, post_parents
from robust_sources import check_sxx
from test_07b_flow import TRAIT, MODELS, POS, table, make_sources
H=import_module("07H_robustness")


def handoff(root,empty=False,unavailable=False,invalid="",reverse=False,missing=""):
    # 24 份材料。两个区间分别为 A1+B、仅 A2+B。每个 A 有 12 份 ALT 纯合，
    # B 从其中去掉 2 份。r²=10/14，故严格 LD 和去掉 06M 都会使两个区间降级。
    packed={1:[255]+[15]*5,8:[255]+[51]*5}
    n=16 if missing=="observed" else 24
    if missing=="observed":
        # 头 16 份均有表型，但两主峰各在不同的 8 份中有实测分型。85 的四个二位码均为缺失。
        packed.update({0:[15,15,85,85,15,15],1:[85,85,15,15,15,15]})
    if missing=="all":
        packed.update({0:[15]*3+[85]*3,1:[85]*3+[15]*3})
    base=make_sources(root,dense=False,signals=not empty,farm={1:1e-7,8:1e-8},packed=packed,observed=n,
        status="NOT_CONVERGED" if unavailable else "OK",unavailable=["06L"] if unavailable else [])
    folder=root/"studies"/base.study/"07B_manual"
    region,hits,inter,extra,comparison=[],[],[],[],[]
    for s,model in {**MODELS,"06N":"BLUPmrMLM"}.items():
        state="OK"
        if unavailable:
            state={"06L":"NO_VALID_TEST","06N":"NOT_CONVERGED"}.get(s,"OK")
        comparison.append(dict(Trait_ID=TRAIT,Layer="EXPLORATORY" if s=="06N" else "MODEL",Step=s,
            Analysis="discovery" if s=="06D" else model,N=n,Status=state,Tested=10,
            Valid=0 if state=="NO_VALID_TEST" else 10,Invalid=10 if state=="NO_VALID_TEST" else 0,
            Hit_N="NA" if state!="OK" else 2 if s in ("06B","06M") and not empty else 0))
    for idx,left,right,a,b,p,mp,tier,reason in [
            ("west",1,200002,0,1,1e-6,1e-7,1,"STRICT_AND_MULTI"),
            ("east",500001,710001,7,8,.005,1e-8,2,"LINKED_A2_AND_MULTI")]:
        first,second=[f"1:{POS[i]}:A:T" for i in (a,b)]
        strict=int(tier==1)
        keys=dict(Trait_ID=TRAIT,Region_ID=idx)
        region.append(dict(keys,CHR=1,VCF_Chrom="scaffold_ALFA",Start=left,End=right,Rep_BP=POS[a],
            Signal_Status="SINGLE",Minor_Hom=12,Minor_Hom_Pheno=12,Missing=0.,Missing_Pheno=0.,
            Rep_SNP=first,Rep_Priority=tier,Model_Leads=f"06B={first},06M={second}",Linked_Models="06B,06M",
            A=1,A1=strict,A2=1,B=1,Linked_A=1,Linked_A1=strict,Linked_A2=1,Linked_B=1,
            Evidence_Tier=f"Tier {tier}",Regional_Tier=f"Tier {tier}",Tier_Reason=reason,QC_Flag="PASS",
            InterChr_LD_Status="LD_NOT_TESTED",Fusion_Rule="v1.3.1"))
        inter.append(dict(keys,Rep_SNP=first,Reference="BONF",Anchor="NA",Panel_N="NA",Observed_N="NA",
            Panel_r2="NA",Observed_r2="NA",Status="LD_NOT_TESTED",Observed_Status="LD_NOT_TESTED"))
        for s,i,key,prob,hom,v in [("06B",a,first,p,12,1.),("06M",b,second,mp,10,10/14)]:
            hits.append(dict(keys,Step=s,Variant_ID=key,CHR=1,POS=POS[i],P=prob,Beta=.2,LOD="NA",Status="OK",
                Minor_Hom=hom,Missing=0.,Minor_Hom_Pheno=hom,Missing_Pheno=0.,GT_QC="PASS",Model_Lead=1,
                Direct_r2=v,Direct_Support=1,Rep_Priority=tier,Direct_Count=2,Exact_N=1,Candidate_A=1,
                Candidate_A1=strict,Candidate_A2=1,Candidate_B=1,Candidate_Missing_LD="NA",
                Candidate_Paired_N=f"{first}=24,{second}=24"))
        extra.append(dict(Trait_ID=TRAIT,Step="06M",Variant_ID=second,Layer="MODEL"))
    if missing=="observed":
        region[0].update(Minor_Hom=8,Minor_Hom_Pheno=4,Missing=8/24,Missing_Pheno=.5)
        region[1].update(Minor_Hom_Pheno=8)
        for i in (0,1):
            a,b=hits[i]["Variant_ID"],hits[1-i]["Variant_ID"]
            pairs=",".join(sorted([f"{a}=16",f"{b}=8"]))
            hits[i].update(Minor_Hom=8,Minor_Hom_Pheno=4,Missing=8/24,Missing_Pheno=.5,
                           Direct_r2=1.,Candidate_Paired_N=pairs)
        hits[2]["Minor_Hom_Pheno"],hits[3]["Minor_Hom_Pheno"]=8,6
    if missing=="all":
        region[0].update(Minor_Hom=6,Minor_Hom_Pheno=6,Missing=.5,Missing_Pheno=.5,
             Rep_Priority=4,QC_Flag="REVIEW_MISSING_LD",Tier_Reason="MISSING_REQUIRED_LD",
             Linked_B=0,Linked_Models="06B",Evidence_Tier="NOT_GRADED",Regional_Tier="NOT_GRADED")
        for i in (0,1):
            a,b=hits[i]["Variant_ID"],hits[1-i]["Variant_ID"]
            pairs=",".join(sorted([f"{a}=12",f"{b}=0"]))
            hits[i].update(Minor_Hom=6,Minor_Hom_Pheno=6,Missing=.5,Missing_Pheno=.5,
                Rep_Priority=4,Candidate_Paired_N=pairs,Candidate_Missing_LD=f"{b}=NO_COMMON_CALL",
                Direct_Count=1,Candidate_A=1-i,Candidate_A1=1-i,Candidate_A2=1-i,Candidate_B=i)
        hits[1].update(Direct_r2="NA",Direct_Support="NA")
    # 每种故障在签发合成输入前放入，使程序须核对业务内容，不能只依赖文件摘要。
    if invalid=="representative":
        region[0].update(Rep_SNP=hits[1]["Variant_ID"],Rep_BP=POS[1])
    if invalid=="tier":
        region[1]["Evidence_Tier"]="Tier 3"
    if invalid=="candidate":
        hits[1]["Direct_Count"]=1
    if invalid=="lead":
        hits[0]["Model_Lead"]=0
    if invalid=="ld":
        hits[1]["Direct_r2"]=.70
    if invalid=="signal":
        hits[0]["P"]=.0004
    if invalid=="counts":
        region[1]["Linked_A2"]=0
    if invalid=="qc":
        region[1]["QC_Flag"]="WARN_INTERCHR_LD"
    if invalid=="layer":
        comparison[-1]["Layer"]="MODEL"
    if invalid=="exploration":
        comparison.pop()
    if invalid=="version":
        region[0]["Fusion_Rule"]="V0"
    if invalid=="sxx":
        comparison.append(dict(comparison[1],Layer="ROBUSTNESS",Analysis="sxx_check"))
    outputs={}
    for name,rows in [("regions",region),("interchr",inter),("hit_qc",hits),("supplementary",extra),
                      ("comparison",comparison)]:
        kept=rows if not empty or name=="comparison" else []
        outputs[name]=table(folder,CONSENSUS_FILES[name],list(reversed(kept)) if reverse else kept,list(rows[0]))
    for name in ("windows","clusters"):
        outputs[name]=table(folder,CONSENSUS_FILES[name],[],["Trait_ID","Region_ID"])
    outputs["report"]=folder/"report.md"
    if invalid=="rule":
        base.settings["Fusion_Rule"]="V0"
    with patch.object(files,"RELEASE","5.0.0-f131.2"):
        files.finish(root,folder,base.study,"~~~yaml\n"+yaml.safe_dump(base.settings)+"~~~",
                     {**base.sources,**outputs})
    if invalid=="damage":
        outputs["hit_qc"].write_bytes(b"broken")
    settings=dict(strict_r2=.8,Fusion_Rule="v1.3.1",models=list(FORMAL))
    bound={alias:base.sources[alias] for s,alias in post_parents("07H",settings).items() if s!="07B"}
    return SimpleNamespace(root=root,study=base.study,run="example",jobs=1,reserved=None,settings=settings,
                           sources=dict(bound,consensus_table=folder/"inputs.tsv"))


class Handoff(unittest.TestCase):
    def run_case(self,**kwargs):
        with TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
            root=Path(tmp)
            args=handoff(root,**kwargs)
            before={p:p.read_bytes() for p in root.rglob("*") if p.is_file()}
            task=Study("07H",args)
            H.run(task)
            accepted=files.receive(root,task.out,args.study)
            self.assertTrue(all(p.read_bytes()==b for p,b in before.items()))
            self.assertEqual({p.name for p in task.out.iterdir()},
                             {"report.md","inputs.tsv","tier_robustness.tsv","leave_one_model_out.tsv"})
            with self.assertRaises(FileExistsError):
                Study("07H",args)
            return {k:list(files.records(accepted[k])) for k in ("tier","leave")}

    def test_actual_ld_and_both_downgrades(self):
        result=self.run_case()
        self.assertEqual(len(result["leave"]),14)
        for row in result["tier"]:
            left=row["Region_ID"]=="west"
            self.assertEqual(row["Strict_Tier"],"Tier 2" if left else "Tier 3")
            self.assertEqual(row["Observed_Tier"],row["Original_Tier"])
            self.assertEqual(row["Dependent_Models"],"06B,06M")
            self.assertEqual((row["LOO_Changed"],row["LOO_Tested"]),("2","7"))
            m,=[r for r in result["leave"] if r["Region_ID"]==row["Region_ID"] and r["Model"]=="06M"]
            self.assertEqual(m["Without_Tier"],row["Strict_Tier"])
            self.assertEqual(float(m["Panel_r2"]),10/14)
            self.assertEqual((m["Changed"],m["B"],m["Linked_B"]),("1","0","0"))

    def test_row_order_does_not_change_decisions(self):
        def normalize(data):
            return {k:sorted(v,key=lambda r:(r["Region_ID"],r.get("Model",""))) for k,v in data.items()}
        self.assertEqual(normalize(self.run_case()),normalize(self.run_case(reverse=True)))

    def test_unavailable_not_in_denominator(self):
        out=self.run_case(unavailable=True)
        self.assertEqual(len(out["leave"]),14)
        self.assertTrue(all(r["LOO_Tested"]=="6" for r in out["tier"]))
        absent=[r for r in out["leave"] if r["Model"]=="06L"]
        self.assertEqual([(r["Changed"],r["Status"]) for r in absent],[("NA","MODEL_UNAVAILABLE")]*2)

    def test_empty_issues_two_header_only_tables(self):
        self.assertEqual(self.run_case(empty=True),{"tier":[],"leave":[]})

    def test_subset_missing_no_reselection_and_boundary(self):
        out=self.run_case(missing="observed")
        west,east=out["tier"]
        self.assertEqual((west["Observed_N"],west["Observed_Status"],west["Observed_Tier"]),("16","MISSING_LD","NOT_GRADED"))
        self.assertEqual((west["Observed_Changed"],west["LOO_Tested"],west["Baseline_Tier"]),("NA","7","Tier 1"))
        self.assertEqual(east["Observed_Tier"],"Tier 2")
        west_m,east_m=[r for r in out["leave"] if r["Model"]=="06M"]
        self.assertEqual((west_m["Panel_Paired_N"],west_m["Observed_Paired_N"],west_m["Observed_r2"]),("8","0","NA"))
        self.assertEqual((east_m["Observed_r2"],east_m["Observed_Linked"]),("0.6","1"))

    def test_rank_four_in_both_tables(self):
        out=self.run_case(missing="all")
        west=out["tier"][0]
        self.assertEqual((west["Rep_Priority"],west["LOO_Tested"],west["LOO_Changed"]),("4","0","0"))
        self.assertTrue(all(west[s+"_Tier"]=="NOT_GRADED" for s in ("Original","Baseline","Strict","Observed")))
        rows=[r for r in out["leave"] if r["Region_ID"]=="west"]
        self.assertEqual(len(rows),7)
        self.assertTrue(all(r["Changed"]=="NA" and r["Without_Tier"]=="NOT_GRADED" for r in rows))

    def test_sxx_missing_and_swapped_ids(self):
        # 只验收 07H 调用的同 K 读表检查。已有模拟批次未作任何写入。
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            table(root,"branches",[dict(Branch="sxx_check",Source_Step="05C",Kinship="sXX",
                                         Status="COMPLETED",Source_Path="K")])
            ids=["g3","g12","g120"]
            d=SimpleNamespace(k=root/"K",task=SimpleNamespace(root=root,read=lambda step,name,*argv:root/name),
                              ids=ids,y={"t":np.array([1.,3.,np.nan])},cov=np.ones((3,1)))
            with self.assertRaises(FileNotFoundError):
                check_sxx(d,"t")
            (root/"sxx_check_phenotype_t").write_text("g3\tg3\t-1\ng12\tg12\t1\ng120\tg120\tNA\n")
            path=root/"sxx_check_covariates_t"
            path.write_text("".join(f"{i}\t{i}\t1\n" for i in ids))
            check_sxx(d,"t")
            path.write_text("".join(f"{i}\t{i}\t1\n" for i in reversed(ids)))
            with self.assertRaisesRegex(ValueError,"样本"):
                check_sxx(d,"t")

    def test_each_error_stops_before_publishing(self):
        errors=dict(representative="Rep_SNP",tier="Evidence_Tier",candidate="Direct_Count",
                    lead="Model_Lead",ld="Direct_r2",signal="统计或坐标",counts="Linked_A2",qc="QC_Flag",
                    layer="探索模型",exploration="探索模型",version="规则或范围",sxx="同 K",
                    rule="Fusion_Rule",damage="交接缺少或不匹配")
        for invalid,reason in errors.items():
            with self.subTest(invalid=invalid),TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
                root=Path(tmp)
                args=handoff(root,invalid=invalid)
                with self.assertRaisesRegex(ValueError,reason):
                    H.run(Study("07H",args))
                self.assertFalse(list(root.glob("studies/*/07H_*/inputs.tsv")))


if __name__=="__main__":
    unittest.main()
