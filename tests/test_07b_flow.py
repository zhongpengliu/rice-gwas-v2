"""07B 的微型上游交接。只创建临时合成材料和模型表，实际走 Study、PLINK 与 07B。
用 Pixi analysis 环境运行本文件。所有给定数字仅用于本组独立对照。
"""
from contextlib import redirect_stdout
from importlib import import_module
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import csv
import gzip
import sys
import unittest
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.association import Study
from common.files import finish, receive, records, save
from common.post import DEFAULTS, post_parents
consensus = import_module("07_post_gwas.scripts.07B_consensus")

TRAIT = "HeightX"
POS = [100001,100002,180001,200001,350000,515001,600000,600001,610001,980001]
MODELS = dict(zip("06B 06D 06K 06L 06M 06H 06I".split(),
                  "GEMMA EMMAX_PC RMVP_MLM EMMAX_K RMVP_FARMCPU BLINK MLMM".split(),strict=True))


def table(folder,name,rows,columns=None):
    path = folder/name
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = columns or list(rows[0])
    data = ([r[k] for k in fields] for r in rows)
    if path.suffix==".gz":
        with gzip.open(path,"xt") as f:
            writer = csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(data)
    else:
        save(path,fields,data)
    return path


def make_sources(root, *, explore=(), status="OK", signals=True, dense=True, invalid="", reverse=False,
                 packed=None, farm=None, unavailable=(), observed=None):
    """M=10，H=8 或全量，M_eff=5。在 500 kb 间距的两峰之间加入探索命中。"""
    n, m = 24, len(POS)
    ids = [f"id{j*9+7}" for j in range(n)]
    if reverse:
        ids.reverse()
    snps = [f"1:{p}:A:T" for p in POS]
    full, h = .05/m, m-2 if dense else m
    panel = root/"panels"/"P9"
    study = root/"studies"/"MyStudy"
    tables = {}

    def publish(step, files, cfg=None):
        folder = (panel if step < "06" else study)/(step+"_s")
        notes = "~~~yaml\n"+yaml.safe_dump(cfg or {})+"~~~"
        finish(root,folder,folder.parent.name,notes,dict(files,report=folder/"report.md"))
        tables[step] = folder/"inputs.tsv"

    def genotypes(step, indexes):
        folder = panel/(step+"_s")
        folder.mkdir(parents=True)
        files = {ext:folder/("panel."+ext) for ext in ("fam","bed","bim")}
        files["fam"].write_text("".join(f"{name} {name} 0 0 0 -9\n" for name in ids))
        files["bim"].write_text("".join(f"1 {snps[j]} 0 {POS[j]} T A\n" for j in indexes))
        # 首峰和邻近信号低 LD。反向排列时同步反转每四份材料中的分型。
        patterns = [0x0f,0x0f,0x33,0x33,0x0f,0x33,0x33,0x33,0x33,0x0f]
        values = [v for j in indexes for v in (packed or {}).get(j,[patterns[j] ^ (255 if reverse else 0)]*(n//4))]
        files["bed"].write_bytes(b"\x6c\x1b\x01"+bytes(values))
        return files

    base = genotypes("03E",range(m))
    publish("03E",base)
    chosen = [j for j in range(m) if not dense or j not in (7,9)]
    if dense:
        publish("05F",dict(genotypes("05F",chosen),export_table=tables["03E"]))
    publish("05G",dict(genotypes("05G",range(m)),export_table=tables["03E"]))
    folder = panel/"05H_s"
    meff = table(folder,"meff.tsv",[dict(M_full=m,M_eff=5,Window_SNPs=50,Step_SNPs=10,R2=.5)])
    publish("05H",dict(meff=meff,export_table=tables["03E"]),dict(window=50,step=10,r2=.5))
    folder = study/"06A_s"
    observed = n if observed is None else observed
    plan = dict(Trait_ID=TRAIT,Use="RUN",Family_N=1,N=observed,Panel_N=n,SNPs=m,
                Trait_Threshold=full,Study_Threshold=full)
    chrom = dict(Chrom_ID=1,VCF_Chrom="scaffold_ALFA",Length=1100000,SNPs=m)
    k = folder/"kinship.tsv"
    folder.mkdir(parents=True)
    k.write_text("".join("\t".join(str(int(i==j)) for j in range(n))+"\n" for i in range(n)))
    data = dict(base,export_table=tables["03E"],kinship=k,
                chromosomes=table(folder,"chromosomes.tsv",[chrom]),plan=table(folder,"plan.tsv",[plan]),
                kinship_ids=table(folder,"kinship_ids.tsv",[dict(Sample_ID=i) for i in ids]),
                covariates=table(folder,"covariates.tsv",[dict(Sample_ID=i,Intercept=1) for i in ids]),
                phenotypes=table(folder,"phenotypes.tsv",[dict(Sample_ID=i,HeightX=int(i[2:]) if j<observed else "NA")
                                                          for j,i in enumerate(ids)]))
    publish("06A",data,dict(alpha=.05,pcs=0,min_observed=12,scan={}))
    n=observed
    sites = [dict(Trait_ID=TRAIT,Variant_ID=k,CHR=1,POS=p,REF="A",ALT="T",N=n)
             for k,p in zip(snps,POS,strict=True)]
    for s,model in MODELS.items():
        folder = study/(s+"_s")
        files,params = dict(design_table=tables["06A"]),{}
        gapit = s in ("06H","06I")
        size = h if gapit else m
        prefix = ""
        summary = dict(Trait_ID=TRAIT,N=n,Status="OK",Model=model,Tested=size,Valid=size,Filtered=0,Invalid=0,
                       Collinear=0,Not_In_Model_Panel=m-size)
        if s=="06D":
            params["sxx_check"]=False
            files["branches"]=table(folder,"branches.tsv",[dict(Branch="discovery",Status="COMPLETED"),
                                                          dict(Branch="sxx_check",Status="DISABLED")])
            summary.update(Branch="discovery",Kinship="BN")
            prefix,folder = "discovery_",folder/"discovery"
        if gapit:
            params["markers"]="dense" if dense else "full"
            if dense:
                files["hd_table"]=tables["05F"]
            summary.update(H=h if dense else "NA",Full_SNPs=m,Panel_SNPs=h,Threshold_HD=.05/h,Threshold_Full=full)
        scan,hits = [],[]
        for i,site in enumerate(sites):
            # 第二个 GEMMA 恰到主检验线。BLINK 的第一个峰只过 HD，第二个恰到 HD。
            p = {"06B":{0:1e-6,7:full},"06M":farm if farm is not None else {0:1e-7,7:1e-8},
                 "06H":{2:.006,6:.05/h},"06I":{2:1e-12}}.get(s,{}).get(i,.5) if signals else .5
            covered = not gapit or i in chosen
            if invalid=="panel" and gapit and i in (7,8):
                covered = not covered
            passed = p < .05/size and s!="06I"
            row = dict(site,Model=model,Beta=.2,SE=.1,P=p,Status="OK",Scope="STUDY" if p<=full else "NONE",
                       Pass_Legacy=int(passed),Marker=site["Variant_ID"],Chrom_ID=1,Position=site["POS"],
                       Branch="discovery",Kinship="BN")
            if gapit:
                row.update(Pass_P_HD=int(p<.05/h),Pass_P_Full=int(p<full),Selected=0 if s=="06I" else "NA")
            if not covered:
                row.update(Status="NOT_IN_PANEL",P="NA",Beta="NA",SE="NA",Pass_Legacy="NA",Scope="NONE")
            if s=="06K" and i==5 and invalid:
                if invalid=="allele":
                    row["ALT"]="G"
                if invalid=="unknown":
                    row["Status"]="BAD_CODE"
                if invalid=="trait":
                    row["Trait_ID"]="Other"
            if covered and passed:
                hits.append(row)
            scan.append(row)
        if s in unavailable:
            summary.update(Status="NO_VALID_TEST",Valid=0,Invalid=size)
            for row in scan:
                row.update(P="NA",Beta="NA",SE="NA",Status="INVALID_STAT",Scope="NONE",Pass_Legacy="NA")
            hits=[]
        files[prefix+"stats_"+TRAIT]=table(folder,f"traits/{TRAIT}/statistics.tsv.gz",scan)
        if s in ("06H","06I","06M"):
            if gapit:
                summary["Hits"]=len(hits)
            if invalid=="lost" and s=="06M":
                hits.pop()
            files["hits"]=table(folder,"hits.tsv",hits,list(scan[0]))
        files[prefix+"summary"]=table(folder,"summary.tsv",[summary])
        publish(s,files,params)
    leads = [dict(Trait_ID=TRAIT,Lead=snps[i],Chrom_ID=1,VCF_Chrom=chrom["VCF_Chrom"],Start=POS[i]-1,
                  End=POS[i]+1,Position=POS[i],Beta=.2,P=p,Scope="STUDY") for i,p in [(0,1e-6),(7,full)]]
    if not signals:
        leads=[]
    folder = study/"06C_s"
    publish("06C",dict(scan_table=tables["06B"],
                       leads=table(folder,"leads.tsv",leads,None if leads else ["Trait_ID","Lead"]),
                       summary=table(folder,"summary.tsv",[dict(Trait_ID=TRAIT,Status="OK",N=n,Regions=len(leads))])))
    folder = study/"06N_s"
    valid = status=="OK"
    total = len(explore) if valid else "NA"
    final = [dict(sites[i],Model="BLUPmrMLM",Beta=-5,SE="NA",P="NA",Status="OK",
                  LOD=2.999 if invalid=="lod" else 3) for i in explore]
    audit = dict(Trait_ID=TRAIT,Status=status,Variance_Fit="CONVERGED" if valid else status,
                 Gradient=1e-5 if invalid=="gradient" else 1e-7 if valid else "NA",Tolerance=1e-5,
                 Screened=total,Selected=total,Hits=total)
    summary = dict(Trait_ID=TRAIT,Model="BLUPmrMLM",N=n,M_full=m,Panel_SNPs=m,Not_In_Model_Panel=0,
                   Filtered_In_Trait=0,Tested=m if valid else "NA",Valid=m if valid else "NA",
                   Invalid=0 if valid else "NA",Hits=total,Status=status)
    files = dict(design_table=tables["06A"],sparse_table=tables["05G"],
                 audit=table(folder,"fit_audit.tsv",[audit]), summary=table(folder,"summary.tsv",[summary]),
                 hits=table(folder,"hits.tsv",final,list(sites[0])+["Model","Beta","SE","P","Status","LOD"]))
    if valid:
        scan = [dict(site,Model="BLUPmrMLM",Status="OK",P=.03,Beta=1,SE=.8,
                     Stage="HIT" if i in explore else "NOT_SCREENED") for i,site in enumerate(sites)]
        files["stats_"+TRAIT]=table(folder,f"traits/{TRAIT}/statistics.tsv.gz",scan)
    publish("06N",files)
    cfg = dict(DEFAULTS["07B"], Fusion_Rule="v1.3.1",extensions=[s for s in MODELS if s!="06B"]+["06N"])
    sources = {name:tables[s] for s,name in post_parents("07B",cfg).items()}
    return SimpleNamespace(root=root,study=study.name,jobs=1,run="test",settings=cfg,sources=sources,reserved=None)


def make_study(root, **kwargs):
    args = make_sources(root,**kwargs)
    task = Study("07B",args)
    consensus.run(task)
    output = receive(root,task.out,args.study)
    result = {name:list(records(output[name])) for name in
              ("regions","windows","comparison","clusters","interchr","supplementary")}
    result["hit_qc"] = gzip.decompress(output["hit_qc"].read_bytes())
    return result


class SyntheticDelivery(unittest.TestCase):
    def deliver(self,**kwargs):
        with TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
            return make_study(Path(tmp),**kwargs)

    def test_only_exploratory(self):
        out = self.deliver(signals=False,explore=[0,4,9])
        for name in ("regions","windows","interchr","clusters"):
            self.assertEqual(out[name],[])
        self.assertEqual(len(out["supplementary"]),3)
        self.assertTrue(all(r["Region_ID"]=="NA" and r["LD_Status"]=="NO_REGION"
                            and r["Expected_N"]=="7" for r in out["supplementary"]))
        self.assertEqual(len(out["hit_qc"].splitlines()),1)

    def test_zero_and_unavailable(self):
        for status, count in (("OK","0"),("NOT_CONVERGED","NA"),("UNVERIFIED","NA")):
            out = self.deliver(signals=False,status=status)
            row, = [r for r in out["comparison"] if r["Layer"]=="EXPLORATORY"]
            self.assertEqual((row["Status"],row["Hit_N"]),(status,count))
            self.assertEqual(out["supplementary"],[])

    def test_isolate_exploration_and_thresholds(self):
        base = self.deliver()
        extra = self.deliver(explore=[0,1,3,4,7,9])
        for name in ("regions","windows","clusters","interchr","hit_qc"):
            self.assertEqual(base[name],extra[name],name)
        self.assertEqual([r for r in extra["supplementary"] if r["Step"]!="06N"],base["supplementary"])
        novel = [r for r in extra["supplementary"] if r["Step"]=="06N"]
        self.assertEqual([r["Region_ID"] for r in novel],["Q00001"]*3+["NA","Q00002","NA"])
        self.assertTrue(all(r["Pass_P_Full"]=="NA" and r["P"]=="NA" for r in novel))
        a,b = base["regions"]
        self.assertEqual((a["Evidence_Tier"],b["Evidence_Tier"]),("Tier 1","Tier 2"))
        self.assertEqual((b["Primary_Trait"],b["Primary_Study"],b["A1"],b["Linked_A2"]),("1","1","0","1"))
        self.assertEqual([r["Region_ID"] for r in base["windows"]],["Q00001","Q00002"])
        self.assertEqual([(r["Step"],r["Comparison_Status"]) for r in base["supplementary"]],
                         [("06H","UNIQUE_CONFIRMED"),("06M","SHARED"),("06M","PANEL_LIMITED")])
        self.assertEqual(base["supplementary"][0]["Pass_P_Full"],"0")
        self.assertEqual(base["supplementary"][-1]["Comparable_N"],"4")

    def test_full_and_permuted_materials(self):
        base = self.deliver(dense=False)
        permuted = self.deliver(dense=False,reverse=True)
        self.assertEqual(base,permuted)
        self.assertEqual([(r["Step"],r["Comparison_Status"]) for r in base["supplementary"]],
                         [("06M","SHARED"),("06M","UNIQUE_CONFIRMED")])
        self.assertEqual(base["supplementary"][-1]["Comparable_N"],"6")

    def test_corruptions_stop_before_delivery(self):
        for name,error in [("gradient","拟合"),("lod","LOD"),("panel","面板覆盖"),("allele","变异身份"),
                           ("trait","变异身份"),("unknown","未知位点状态"),("lost","命中表")]:
            with self.subTest(name=name),TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
                with self.assertRaisesRegex(ValueError,error):
                    make_study(Path(tmp),invalid=name,explore=[3])
                self.assertFalse(list(Path(tmp).glob("studies/*/07B_*/inputs.tsv")))


if __name__=="__main__":
    unittest.main()
