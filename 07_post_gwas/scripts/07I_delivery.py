"""07I 从同一批证据生成离线报告、论文图和两份工作簿。先看 index.html 的范围与警告。"""
from collections import Counter,defaultdict
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import RELEASE, records, unique
import delivery_audit as audit
import delivery_hits
from common.candidate_tables import REGION, WINDOW, key, index, read_gz
from common.post import DELIVERY_FILES
from common.delivery import checked_batch, check_figures
from common.settings import embedded
from post_data import Panel
from region_logic import Positions
from materials import groups, frequencies, breeding
from figures import render
from tables import workbooks
from report_text import methods,observations,report
from report_web import webpage,check_publication


def reference(d):
    seq={r["Chrom_ID"]:r for r in records(d.task.read("02A","sequences","sequences.tsv")) if r["Chrom_ID"] in d.chr}
    if set(seq)!=set(d.chr) or any(r["Length"]!=d.chr[c]["Length"] for c,r in seq.items()):
        raise ValueError("02A 与 06A 染色体或长度不符")
    d.genes=unique(records(d.task.read("02E","annotations","annotations.tsv")),"Gene_ID")
    d.resources=list(records(d.task.read("02E","compatibility","compatibility.tsv")))


def samples(d):
    task=d.task
    meta=unique(records(task.read("02D","sample_map","sample_map.tsv")),"Sample_ID")
    if any(s not in meta or not meta[s]["VCF_Order"] for s in d.ids):
        raise ValueError("02D 缺少正式面板样本")
    pcs=unique(records(task.read("05B","pcs","pcs.tsv")),"Sample_ID")
    if list(pcs)!=d.ids or task.read("06A","pcs")!=task.read("05B","pcs"):
        raise ValueError("05B 与 06A 的材料或协变量不符")
    d.pc=np.array([[float(r[k]) for k in r if k.startswith("PC")] for r in pcs.values()])
    if not np.isfinite(d.pc).all() or not np.array_equal(d.pc[:,:d.rules["pcs"]],d.cov[:,1:]):
        raise ValueError("05B PC 值与设计不一致")
    ancestry=None
    if "05D" in task.tables:
        ancestry=unique(records(task.read("05D","ancestry","ancestry.tsv")),"Sample_ID")
        if task.read("05D","export_table")!=task.sources["export_table"] or set(ancestry)!=set(d.ids):
            raise ValueError("05D 不属于当前面板")
    d.group_source,d.labels=groups(d.ids,meta,ancestry if task.cfg["population"]["ancestry_fallback"] else None)
    status=unique(records(task.read("04D","status","trait_status.tsv")),"Trait_ID")
    main=unique(records(task.read("06C","summary","summary.tsv")),"Trait_ID")
    if set(main)!=set(d.plan) or set(status)!=set(d.plan):
        raise ValueError("04D、06A、06C 的性状 ID 不一致")
    data=unique(records(task.read("04D","traits" if d.rules["role"]=="PRIMARY" else "sensitivity")),"Sample_ID")
    d.trait_rows=[]
    for t in d.traits:
        if any(status[t][k]!=d.plan[t][k] for k in ("Role","Direction","Method","Unit")) or any(
                main[t][k]!=v for k,v in d.plan[t].items()):
            raise ValueError("04D 与 06A/06C 的方向、单位或范围不同 "+t)
        original=np.array([np.nan if s not in data or data[s][t]=="NA" else float(data[s][t]) for s in d.ids])
        if not np.array_equal(original,d.y[t],equal_nan=True):
            raise ValueError("04D 与本批有效表型不符 "+t)
        if main[t]["Status"]!=d.main[t]["Status"]:
            raise ValueError("06C 主检验状态不符 "+t)
        cov=d.coverage[t]
        d.trait_rows.append({**main[t],"H2":status[t]["H2"],"Fit":status[t]["Fit"],
                             "Coverage_Status":cov["Status"],"Candidates":cov["Candidates"]})
    return meta


def regional(d):
    task=d.task
    d.regions=list(records(task.read("07B","regions","regions.tsv")))
    d.comparisons=list(records(task.read("07B","comparison","comparison.tsv")))
    d.robust=list(records(task.read("07H","tier","tier_robustness.tsv")))
    d.leave=list(records(task.read("07H","leave","leave_one_model_out.tsv")))
    d.fine=list(records(task.read("07C","summary","susie_summary.tsv")))
    d.magma=list(records(task.read("07A","summary","summary.tsv")))
    d.depth=list(records(task.read("07C","depth","depth_audit.tsv")))
    d.complete=list(records(task.read("07C","complete","complete_case.tsv")))
    d.split=list(records(task.read("07C","split","split_conditional.tsv")))
    d.window_qc=list(records(task.read("07D","window_qc","window_qc.tsv")))
    d.pairs=list(records(task.read("07F","pairs","candidate_pairs.tsv")))
    d.strata=list(records(task.read("07F","strata","haplotypes_stratified.tsv")))
    d.clusters=list(records(task.read("07B","clusters","ld_clusters.tsv")))
    d.interchr=list(records(task.read("07B","interchr","interchr_ld.tsv")))
    d.bpea=list(records(task.read("06P","intervals","intervals.tsv"))) if "06P" in task.tables else []
    d.interactions=[r for r in d.comparisons if r["Layer"]=="INTERACTION"]
    status=audit.roles(d)
    reg,fine=audit.regions(d,status)
    hits=audit.formal_hits(d,status)
    audit.primary(d,reg,fine,hits)
    delivery_hits.load(d,reg,status,hits)
    d.pips=defaultdict(list)
    for r in read_gz(task.read("07C","pips","susie_pips.tsv.gz")):
        if fine[key(r,WINDOW)]["Score_Eligible"]!="1" or not 0<=float(r["PIP"])<=1:
            raise ValueError("非收敛或无效的 PIP 不能进入图件")
        d.pips[key(r,REGION)].append(r)
    d.known=[]
    for r in read_gz(task.read("07E","all_genes","all_genes.tsv.gz")):
        if r["Known_Gene_Overlap"]=="YES":
            d.known.append(r)
    candidates=index(d.candidates)
    counts=audit.candidate_counts(reg,d.candidates,d.coverage,d.traits,d.settings["07E"]["top_n"])
    for k,r in candidates.items():
        q=reg[k[:2]]
        if (q["Rep_SNP"]!=r["Rep_SNP"] or q["Evidence_Tier"]!=r["Evidence_Tier"]
                or r["Mode"]!=d.info["Mode"] or k[2] not in d.genes
                or int(r["Score"])!=sum(int(r["Dim"+str(i)]) for i in range(1,int(r["Mode"][0])+1)
                                       if r["Dim"+str(i)]!="NA")):
            raise ValueError(f"候选证据或评分模式不一致 {k}")
    if any(key(r) not in candidates for r in d.strata+d.pairs):
        raise ValueError("07F 有计划外候选")
    d.warnings=Counter()
    for r in read_gz(task.read("07D","functional","functional_variants.tsv.gz")):
        if r["Warnings"] not in ("","NA","."):
            d.warnings[r["Warnings"]]+=1
    audit.depth_status(d,candidates)
    audit.summary(d,counts)


def run(task):
    d=Panel(task)
    d.info,d.candidates,d.coverage=checked_batch(task,d.traits)
    d.settings={s:embedded(task.read(s,"report","report.md")) for s in task.tables if s.startswith(("06","07"))}
    d.settings["07I"]=task.cfg
    audit.sources(task,d.settings)
    d.info.update(Release=RELEASE,Data_Use="SIMULATION" if task.cfg["simulation"] else "STUDY",Study=task.study,Panel=task.sources["export_table"].parent.parent.name,
                  Panel_N=d.n,SNPs=d.m,Source_07B=task.sources["consensus_table"].parent.name[4:],
                  Source_07G=task.sources["correction_table"].parent.name[4:],
                  Source_07H=task.sources["robustness_table"].parent.name[4:],
                  Role=d.rules["role"],Traits=", ".join(d.traits))
    reference(d)
    meta=samples(d)
    regional(d)
    idx=Positions(d)
    calls=idx.calls({r["Rep_SNP"] for r in d.kept})
    d.frequency,d.called=frequencies(d.kept,calls,d.group_source,d.labels,task.cfg["population"]["min_group_samples"])
    d.checks,d.markers,d.rankings,d.composite,d.scaled=breeding(d,d.kept,calls,meta,task.cfg["breeding"])
    d.info.update(Region_Count=len(d.regions),Tier12_Count=len(d.kept),Candidates=len(d.candidates),
                  Estimable=sum(r["Haplotype_Test_Status"]=="OK" for r in d.candidates),
                  Group_Source=d.group_source,Unassigned=d.labels.count(None))
    d.plots=render(d,idx)
    files=methods(d)
    workbooks(d)
    notes=observations(d)
    webpage(d,notes)
    text=report(d,notes)
    files.update({name:d.out/path for name,path in DELIVERY_FILES.items()})
    files["supplementary"]=delivery_hits.copy_original(d)
    for i,pic in enumerate(d.plots,1):
        for ext,path in pic["files"].items():
            files[f"figure_{i}_{ext}"]=path
    check_figures(d.out,files.values(),task.cfg["figures"]["formats"])
    check_publication(d,text)
    task.save(text,**files)


if __name__=="__main__":
    run(stage("07I"))
