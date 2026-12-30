"""07G。逐批核对候选、计划和模型，仅校正 07F 的原始主检验 P。"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import save
from collections import defaultdict,Counter
import csv
from common.batches import DIRECT,batch_sources,read_batches
from common.candidate_tables import write_rows

EXTRA=("Batch_ID Source_06A Source_07E Source_07F M_Trait M_Batch M_Planned "
       "BH_Trait BH_Batch BH_Planned Correction_Coverage Selection_Status").split()


def bh(values,denominator):
    """预留不可估计项的分母，按原始 P 排序并从后向前保证单调。"""
    observed=sorted((v,k) for k,v in values.items() if v is not None)
    if len(observed)>denominator or any(not 0<p<=1 for p,_ in observed):
        raise ValueError("BH 分母或原始 P 非法")
    result=dict.fromkeys(values,"NA")
    bound=1.
    for i in range(len(observed),0,-1):
        p,k=observed[i-1]
        bound=min(bound,p*(denominator/i))
        result[k]=bound
    return result


def correct(batches):
    family=batches[0].family
    source={t:b for b in batches for t in b.selected}
    covered=set().union(*(b.covered for b in batches))
    complete=covered==family
    values,rows,counts={},{},Counter()
    for b in batches:
        by_trait=defaultdict(dict)
        batch={}
        for key,r in b.tests.items():
            p=r["QK_Net_Contrast_P"]
            v=None if p=="NA" else float(p)
            by_trait[key[0]][key]=batch[key]=values[key]=v
            counts[key[0]]+=1
        batch_bh=bh(batch,len(batch))
        for trait,raw in by_trait.items():
            m=sum(p is not None for p in raw.values())
            trait_bh=bh(raw,m)
            for k in raw:
                rows[k]={**b.candidates[k],**b.tests[k],"Batch_ID":b.label,
                         **{"Source_"+s:b.paths[s].parent.name[4:] for s in DIRECT},
                         "M_Trait":m,"M_Batch":len(batch),"BH_Trait":trait_bh[k],"BH_Batch":batch_bh[k],
                         "Correction_Coverage":f"{len(covered)}/{len(family)}",
                         "Selection_Status":"POST_SELECTION_DISCOVERY_COHORT"}
    planned=len(rows) if complete else "NA"
    plan_bh=bh(values,planned) if complete else {}
    for k,row in rows.items():
        row.update(M_Planned=planned,BH_Planned=plan_bh.get(k,"NA"))
    coverage=[]
    for t in sorted(family):
        label=source[t].label if t in source else "NA"
        status=("COVERED" if counts[t] else "ZERO_CANDIDATES") if t in covered else (
                "HOLD" if t in source else "MISSING_BATCH")
        coverage.append([t,label,status,counts[t] if t in covered else "NA",len(covered),len(family),planned])
    return [rows[k] for k in sorted(rows)],coverage


def columns(batch):
    names=[]
    for s,alias in (("07E","top"),("07F","contrasts")):
        with batch.get(s,alias).open(encoding="utf-8-sig",newline="") as f:
            fields=next(csv.reader(f,delimiter="\t"))
        names.extend(x for x in fields if x not in names)
    if set(names)&set(EXTRA) or not {"Trait_ID","Region_ID","Gene_ID","QK_Net_Contrast_P",
            "Independent_Validation_Status","Haplotype_Test_Status","Selected","Mode"}<=set(names):
        raise ValueError("候选交接表头不符")
    return names+EXTRA


def run(task):
    sources=task.cfg["source_runs"]
    if not sources:
        runs={s:task.sources[alias].parent.name[4:] for s,alias in DIRECT.items()}
        sources=[{"batch_id":runs["06A"],**runs}]
    batches=read_batches(task.root,task.study,sources,task)
    if task.cfg["source_runs"]:
        task.sources.update(batch_sources(batches))
    header=columns(batches[0])
    if any(columns(b)!=header for b in batches[1:]):
        raise ValueError("候选交付的列不同")
    rows,coverage=correct(batches)
    result=task.out/"candidates_corrected.tsv"
    plan=task.out/"trait_coverage.tsv"
    write_rows(result,header,rows)
    save(plan,"Trait_ID Batch_ID Status Candidates Traits_Covered Traits_Planned M_Planned",coverage)
    n,total,m=coverage[0][-3:]
    valid=sum(r["QK_Net_Contrast_P"]!="NA" for r in rows)
    task.save(f"研究计划覆盖 {n}/{total}，{len(batches)} 批。入选 {len(rows)} 条，"
              f"可估计 {valid} 条。M_Planned = {m}。"
              "性状内用可估计检验数，批次和完整计划用全部入选行。计划未齐保留 NA。"
              "同一发现群体的筛选后复检可能存在选择偏倚，BH 结果用于研究优先级。"
              "独立验证需另一群体或实验。",corrected=result,coverage=plan)


if __name__=="__main__":
    run(stage("07G"))
