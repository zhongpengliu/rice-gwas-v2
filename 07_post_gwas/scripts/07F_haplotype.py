"""07F。先在固定的 KEEP 材料上分组，再分别做主检验、深度复核和共享样本条件诊断。"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import records, save, unique
from common.settings import embedded
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np

from common.candidate_tables import index,REGION
from common.files import content,manifest
from common.paths import required_file
from hap_sites import Reader,AUDIT,DEPTH
from hap_model import compare,shared,test_contrast,fmt,HapTest,pairs
from study_data import Design

GROUPS=("Trait_ID Region_ID Gene_ID Scope Stratum Group Sequence N N_Pheno Mean SD Common")
TEST=("Trait_ID Region_ID Gene_ID Extraction_Region Input_Sites Qualified_Sites N_Panel N_Pheno "
      "N_Untyped N_Partial N_Het N_Rare N_Complete N_QK Groups DF Condition Haplotype_Test_Status "
      "QK_Net_Contrast_P Untyped_Test_Status Untyped_Sensitivity_QK_P Review High_N High_Status High_QK_P")
PAIR="Trait_ID Region_ID Gene_ID Other Model With_Peak N DF P Status Rep_SNP"


def validate(task,d):
    if (task.read("06A","kinship")!=task.read("05C","kinship")
            or task.read("06A","kinship_ids")!=task.read("05C","ids")
            or task.read("06A","pcs")!=task.read("05B","pcs")
            or task.read("07B","design_table")!=task.sources["design_table"]):
        raise ValueError("07F 设计与 PCA、K 或 07B 不一致")
    pca=unique(records(task.read("05B","pcs")),"Sample_ID")
    x=np.array([[1]+[float(r[f"PC{i+1}"]) for i in range(d.rules["pcs"])] for r in pca.values()])
    if list(pca)!=d.ids or not np.array_equal(x,d.cov):
        raise ValueError("06A 与 05B 的协变量不匹配")
    k=np.loadtxt(d.k,ndmin=2)
    if (k.shape!=(d.n,d.n) or not np.isfinite(k).all() or not np.allclose(k,k.T,atol=1e-8,rtol=0)
            or np.linalg.eigvalsh(k)[0]<-1e-6):
        raise ValueError("亲缘矩阵缺项、不对称或非半正定")
    role=d.rules["role"]
    y=unique(records(task.read("04D","traits" if role=="PRIMARY" else "sensitivity")),"Sample_ID")
    for t in d.traits:
        expected=[y[s][t] if s in y else "NA" for s in d.ids]
        values=np.array([float(v) if v!="NA" else np.nan for v in expected])
        if not np.array_equal(d.y[t],values,equal_nan=True):
            raise ValueError("06A 表型与 04D 不匹配 "+t)
    meta=unique(records(task.read("02D","sample_map")),"Sample_ID")
    subpop=np.array([meta[s]["Subspecies"] or "UNASSIGNED" for s in d.ids])
    if task.cfg["use_ancestry"]:
        ancestry=unique(records(task.read("05D","ancestry")),"Sample_ID")
        if set(ancestry)!=set(d.ids) or task.read("05D","export_table")!=task.sources["export_table"]:
            raise ValueError("05D 的材料或面板不同")
        subpop=np.array([ancestry[s]["Ancestry"] for s in d.ids])
    return k,subpop


def main_test(y,x,k,g,cfg):
    ok=np.isfinite(y)
    mask=shared(ok,[g.labels],cfg["min_group_samples"])
    main=compare(y,x,k,mask,g.labels,cfg) if g.status=="OK" else HapTest(g.status)
    return mask,main


def diagnostics(y,x,k,g,rates,cfg):
    measured=np.isfinite(y)
    count,dp,has_dp=g.depth
    state="OK"
    if not has_dp:
        state="FORMAT_DP_ABSENT"
    elif not count[0,measured].any():
        state="NO_OBSERVED_DP"
    elif not (count[0,measured]>0).all():
        state="PARTIAL_DP"
    untyped=g.labels=="Untyped"
    typed=np.array([s.startswith("Hap_") for s in g.labels])
    subset=measured&(untyped|typed)
    n=int(np.sum(measured&untyped))
    u=HapTest("INSUFFICIENT_DATA")
    if min(n,int(np.sum(measured&typed)))>=cfg["min_group_samples"]:
        u=test_contrast(y[subset],x[subset],untyped[subset,None].astype(float),k[np.ix_(subset,subset)],
                        cfg["min_total_samples"])
    reasons=[]
    if n>cfg["untyped_warning"]*int(measured.sum()):
        reasons.append("UNTYPED_RATE")
    if u.status=="OK" and u.p<cfg["untyped_p"]:
        reasons.append("UNTYPED_ASSOCIATION")
    available=(count[1]>0)&(count[2]>0)
    high=available&(rates>=cfg["high_call_rate"])&(np.minimum(dp[1],dp[2])>=cfg["high_flank_dp"])
    restricted=shared(measured&high,[g.labels],cfg["min_group_samples"])
    if state in ("FORMAT_DP_ABSENT","NO_OBSERVED_DP"):
        h=HapTest(state)
    elif not np.any(measured&available):
        h=HapTest("NO_FLANK_DP")
    else:
        h=compare(y,x,k,restricted,g.labels,cfg)
    return state,u,",".join(reasons) or "NONE",high,available,int(restricted.sum()),h


def phenotype_rows(labels,seqs,y,subpop,selected):
    for scope,group in [("Overall","All"),*(("Group",s) for s in sorted(set(subpop)))]:
        use=np.ones(len(y),bool) if scope=="Overall" else subpop==group
        for label in sorted(set(labels[use])):
            mask=use&(labels==label)
            values=y[mask&np.isfinite(y)]
            yield [scope,group,label,seqs.get(label,"NA"),int(mask.sum()),len(values),
                   float(values.mean()) if len(values) else "NA",
                   float(values.std(ddof=1)) if len(values)>1 else "NA",int(label in selected)]


def analyse(key,d,k,g,subpop,rates,cfg):
    y=d.y[key[0]]
    ok=np.isfinite(y)
    mask,test=main_test(y,d.cov,k,g,cfg)
    common=set(g.labels[mask])
    counts=Counter(g.labels[ok])
    complete=sum(n for label,n in counts.items() if label.startswith("Hap_"))
    nq=int(mask.sum())
    state,u,reason,high,available,nh,h=diagnostics(y,d.cov,k,g,rates,cfg)
    count,dp,_=g.depth
    depth=[]
    for i,s in enumerate(d.ids):
        metrics=[]
        for j in range(3):
            metrics.extend([int(count[j,i]),float(dp[j,i]) if count[j,i] else "NA"])
        depth.append([*key,s,int(ok[i]),g.labels[i],rates[i],*metrics,
                      int(high[i]) if available[i] else "NA",state])
    good=sum(1 for row in g.audit if row[-1]=="PASS")
    row=[*key,g.scope,len(g.audit),good,d.n,int(ok.sum()),counts["Untyped"],counts["Partial_Missing"],
         counts["Heterozygous"],complete-nq,complete,nq,len(common),test.df if test.df is not None else "NA",
         test.condition if np.isfinite(test.condition) else "NA",test.status,fmt(test),u.status,fmt(u),
         reason,nh,h.status,fmt(h)]
    strata=[[*key,*r] for r in phenotype_rows(g.labels,g.sequences,y,subpop,common)]
    return row,depth,strata


def run(task):
    candidates=index(records(task.read("07E","top","top_candidates.tsv")))
    regions=index(records(task.read("07B","regions","regions.tsv")),REGION)
    coords=unique(records(task.read("02E","annotations")),"Gene_ID")
    d=Design(task)
    k,subpop=validate(task,d)
    parent=task.read("07E","magma_table").parent
    record=manifest(parent,task.study)["report"]
    report=required_file(task.root,record["Path"])
    if report!=parent/"report.md" or content(report)!=record["Content_ID"]:
        raise ValueError("07A 参数来源变化")
    up=embedded(report)["upstream_bp"]
    genes={}
    by_region=defaultdict(dict)
    peak={}
    checks=[]
    with Reader(task,d) as reader:
        for key,row in sorted(candidates.items()):
            t,r,g=key
            q=regions[t,r]
            if (t not in d.traits or row["Selected"]!="1" or row["Is_TE"]!="NO" or
                    any(row[f]!=coords[g][f] for f in ("Start","End","Strand"))
                    or row["CHR"]!=coords[g]["Chrom_ID"] or row["CHR"]!=q["CHR"]
                    or row["Rep_SNP"]!=q["Rep_SNP"]):
                raise ValueError("候选基因身份不符 "+str(key))
            if g not in genes:
                genes[g]=reader.gene(row,up)
            calls=genes[g]
            checks.extend([*key,*a] for a in calls.audit)
            by_region[t,r][g]=calls.labels
            if (t,r) not in peak:
                peak[t,r]=reader.peak(q)
        rates=reader.rates
    contrasts,depth,strata,related=[],[],[],[]
    def evaluate(item):
        return analyse(item,d,k,genes[item[2]],subpop,rates,task.cfg)
    def pair_tests(item):
        t,r=item
        return [[t,r,*line,regions[item]["Rep_SNP"]] for line in
                pairs(d.y[t],d.cov,k,by_region[item],peak[item],task.cfg)]
    with ThreadPoolExecutor(max_workers=task.jobs) as pool:
        for row,samples,summary in pool.map(evaluate,sorted(candidates)):
            contrasts.append(row)
            depth.extend(samples)
            strata.extend(summary)
        for rows in pool.map(pair_tests,sorted(by_region)):
            related.extend(rows)
    if (len(contrasts)!=len(candidates) or len(depth)!=len(candidates)*d.n
            or len(related)!=6*sum(len(v)*(len(v)-1) for v in by_region.values())):
        raise ValueError("候选、样本或方向比较数未闭合")
    files={}
    for alias,name,cols,rows in (("strata","haplotypes_stratified",GROUPS,strata),
            ("contrasts","haplotype_contrasts",TEST,contrasts),("missing","missingness_audit",AUDIT,checks),
            ("depth","depth_diagnostics",DEPTH,depth),("pairs","candidate_pairs",PAIR,related)):
        files[alias]=task.out/(name+".tsv")
        save(files[alias],cols,rows)
    count=Counter(r[TEST.split().index("Haplotype_Test_Status")] for r in contrasts)
    task.save(f"{len(genes)} 个基因共用 {d.n} 份 KEEP 材料筛位点。{len(contrasts)} 条候选。"
              f"主检验状态 {dict(count)}。按 06A 的 {d.cov.shape[1]-1} 个 PC 和同批 sXX 做 Q+K 近似 Wald F 检验。"
              "基因体原本无记录才使用链向上游 "+str(up)+" bp。"
              "深度与缺失复核、共同样本和条件比较不参与正式校正。序列 0/2 依次表示 REF/ALT 纯合。",**files)


if __name__=="__main__":
    run(stage("07F"))
