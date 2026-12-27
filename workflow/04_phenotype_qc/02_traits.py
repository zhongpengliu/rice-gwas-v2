"""04B 按预先声明的性状家系估计。一个家系的统计失败不改变其他性状的角色。"""
from itertools import combinations
import json
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save,unique
from common.phenotype import parameters,families,scale,as_text
from common.settings import load_yaml
from common.tools import tool


def single(stats,cfg):
    reasons=[]
    if float(stats["Missing"])>cfg["max_missing"]:
        reasons.append("MISSING")
    if int(stats["Distinct"])<max(2,cfg["min_distinct"]):
        reasons.append("DISTINCT")
    if stats["Group_R2"]!="NA" and float(stats["Group_R2"])>cfg["max_group_r2"]:
        reasons.append("GROUP_R2")
    return reasons


def multi(x,cfg,minimum,diag,reasons):
    repeats=np.isfinite(x).sum(axis=1)
    seen=repeats[repeats>0]
    overlap=[]
    correlations=[]
    for a,b in combinations(x.T,2):
        common=np.isfinite(a)&np.isfinite(b)
        n=int(common.sum())
        overlap.append(n)
        if n>=cfg["min_overlap"] and np.ptp(a[common]) and np.ptp(b[common]):
            correlations.append(np.corrcoef(a[common],b[common])[0,1])
    diag["Min_Overlap"]=min(overlap)
    diag["Repeat_Fraction"]=float((seen>1).mean()) if len(seen) else 0.
    if len(seen)<minimum:
        reasons.append("N_OBSERVED")
    if diag["Repeat_Fraction"]<cfg["min_repeat_fraction"]:
        reasons.append("REPEAT_FRACTION")
    if min(overlap)<cfg["min_overlap"]:
        reasons.append("OVERLAP")
    if len(correlations)!=len(overlap) or not np.isfinite(correlations).all():
        reasons.append("CORRELATION_UNAVAILABLE")
    else:
        diag["Mean_Correlation"]=float(np.mean(correlations))
        if diag["Mean_Correlation"]<cfg["min_mean_correlation"]:
            reasons.append("CORRELATION")
    return repeats


def blup(folder,x,cfg,repeats,diag,reasons):
    folder.mkdir()
    save(folder/"long.tsv","Line Site Value",([f"g{i}",f"e{j}",x[i,j]] for i,j in zip(*np.where(np.isfinite(x)))))
    tool("rmvp",["Rscript","--vanilla",Path(__file__).with_name("fit.R"),cfg["environment"]],folder,"lme4.log")
    diagnosis=folder/"diagnosis.tsv"
    if not diagnosis.is_file():
        reasons.append("MISSING_DIAGNOSTICS")
        return
    rows=list(records(diagnosis))
    if len(rows)!=1 or rows[0].get("State") not in {"OK","FIT_ERROR","SINGULAR","NONCONVERGED"}:
        reasons.append("INVALID_DIAGNOSTICS")
        return
    row=rows[0]
    diag["Fit"]=row["State"]
    if row["State"]!="OK":
        reasons.append(row["State"])
        return
    try:
        vg,ve=float(row["VG"]),float(row["VE"])
        if vg<=0 or ve<=0 or not np.isfinite([vg,ve]).all():
            raise ValueError
        if cfg["environment"]=="random" and not (0<float(row["VSite"])<float("inf")):
            raise ValueError
    except (ValueError,KeyError):
        reasons.append("INVALID_VARIANCE")
        return
    seen=repeats[repeats>0]
    harmony=len(seen)/np.sum(1/seen)
    diag.update(VG=vg,VE=ve,VSite=row["VSite"],H2=vg/(vg+ve/harmony))
    if diag["H2"]<cfg["min_h2"]:
        reasons.append("H2")
    pred=unique(records(folder/"prediction.tsv"),"Line")
    if set(pred)!={f"g{i}" for i in np.flatnonzero(repeats)}:
        raise ValueError("预测材料不符")
    result=np.asarray([float(pred[f"g{i}"]["Estimate"]) if count else np.nan for i,count in enumerate(repeats)])
    if not np.array_equal(np.isfinite(result),repeats>0):
        raise ValueError("预测值缺失状态错误")
    return result


def run(root,study_id,run,observation_run):
    out=fresh(location(root,"studies",study_id,"04B",run))
    a=location(root,"studies",study_id,"04A",observation_run)
    files=receive(root,a,study_id)
    info=unique(records(files["dictionary"]),"Source_Column")
    stats=unique(records(files["columns"]),"Source_Column")
    cfg=parameters(files["config"],info)
    minimum=load_yaml(files["study"])["multi_min_observed"]
    raw=unique(records(files["observations"]),"Sample_ID")
    ids=list(raw)
    roles=[]
    matrix={}
    fields="Fit Min_Overlap Repeat_Fraction Mean_Correlation VG VE VSite H2".split()
    for tid,cols in families(info).items():
        meta=info[cols[0]]
        method,unit,plan=meta["Method"],meta["Unit"],meta["Planned_Role"]
        x=np.array([[float(r[c]) if r[c]!="NA" else np.nan for c in cols] for r in raw.values()])
        observed=int(np.isfinite(x).any(axis=1).sum())
        reasons=[code for c in cols for code in stats[c]["Review"].split(",") if code]
        if plan not in ("PRIMARY","SENSITIVITY"):
            reasons.append("PLAN_"+plan)
        if meta["Scale"]=="ZSCORE":
            x=np.column_stack([scale(v) for v in x.T])
            unit="SD"
        diag=dict.fromkeys(fields,"NA")
        diag["Fit"]="NOT_FITTED" if method=="BLUP" else "NOT_APPLICABLE"
        estimate=None
        if method=="BLUP":
            rules=cfg["multi_environment"]
            repeats=multi(x,rules,minimum,diag,reasons)
            if not reasons:
                estimate=blup(out/("fit_"+tid),x,rules,repeats,diag,reasons)
        elif method in ("SINGLE","PRECOMPUTED"):
            reasons.extend(single(stats[cols[0]],cfg["single_environment"]))
            if not reasons:
                estimate=x[:,0]
        else:
            reasons.append("UNASSIGNED")
        if estimate is not None and (np.isfinite(estimate).sum()!=observed or np.nanstd(estimate)==0):
            reasons.append("INVALID_ESTIMATE")
        role=("EXCLUDE" if plan=="EXCLUDE" else "REVIEW_ONLY") if reasons else plan
        if role in ("PRIMARY","SENSITIVITY"):
            if estimate is None:
                raise ValueError("缺少估计 "+tid)
            matrix[tid]=estimate
        roles.append([tid,meta["Name_CN"],meta["Name_EN"],unit,meta["Direction"],meta["Scale"],method,
                      plan,role,observed,len(ids),json.dumps(cols,ensure_ascii=False),",".join(sorted(set(reasons))),
                      *[diag[k] for k in fields]])
    save(out/"traits.tsv",["Sample_ID",*matrix],([s,*[as_text(v[i]) for v in matrix.values()]]
         for i,s in enumerate(ids)))
    save(out/"trait_status.tsv",["Trait_ID","Name_CN","Name_EN","Unit","Direction","Scale","Method",
         "Planned_Role","Report_Role","N_Observed","N_Total","Columns","Reasons",*fields],roles)
    counts={role:sum(r[8]==role for r in roles) for role in ("PRIMARY","SENSITIVITY","REVIEW_ONLY","EXCLUDE")}
    note="，".join(f"{k} {v}" for k,v in counts.items())+"。只按 Report_Role 决定交付用途。"
    if not matrix:
        note+=" 无可用性状，禁止继续关联。"
    note+="\n\n单环境不估计 H²。组别不足时不估计组别解释率，见 04A 的 N_Group、Group_R2。"
    finish(root,out,study_id,note,dict(traits=out/"traits.tsv",status=out/"trait_status.tsv",
           config=files["config"],study=files["study"],dictionary=files["dictionary"],sample_map=files["sample_map"],
           panel_table=files["panel_table"],reference_table=files["reference_table"],input_table=files["input_table"],
           observation_table=a/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--observation-run",required=True)
    run(**vars(p.parse_args()))
