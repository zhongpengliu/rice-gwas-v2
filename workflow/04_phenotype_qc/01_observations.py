"""04A 读取 02D 和研究规则。另存数值副本、逐格记录和疑点。独立于 03 的筛选。"""
from collections import defaultdict
from itertools import combinations
import shutil
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save,unique
from common.phenotype import unknown,parameters,as_text,group_r2


def parse(value,reason,bounds):
    if reason in {"EMPTY","DECLARED_MISSING","EXCEL_ERROR_DECLARED","ZERO_MISSING","NO_PHENOTYPE_ROW"}:
        return np.nan,reason,False
    if reason and reason!="ZERO_KEEP":
        return np.nan,reason,True
    try:
        x=float(value)
    except ValueError:
        return np.nan,"UNKNOWN_TEXT",True
    if not np.isfinite(x) or (x==0 and reason!="ZERO_KEEP"):
        return np.nan,"OUTSIDE_NUMERIC_PRECISION",True
    if bounds and ((bounds["min"] is not None and x<bounds["min"]) or
                   (bounds["max"] is not None and x>bounds["max"])):
        if bounds["action"]=="MISSING":
            return np.nan,"RANGE_MISSING",False
        return x,"RANGE_REVIEW",True
    return x,reason,False


def runs(active,minimum):
    edges=np.flatnonzero(np.diff(np.r_[False,active,False]))
    for start,end in edges.reshape(-1,2):
        if end-start>=minimum:
            yield start,end


def review(x,cols,row_ids,cfg,flag):
    """检查原表的相邻关系，不能拿基因型文件里的相邻材料替代。"""
    diag=cfg["diagnostics"]
    order=np.argsort(row_ids)
    observed=order[row_ids[order]>0]
    consecutive=np.diff(row_ids[observed])==1
    tails=np.zeros(x.shape,dtype=bool)
    for j,c in enumerate(cols):
        values=x[observed,j]
        ramp=consecutive&(np.diff(values)==1)&(values[1:]==np.trunc(values[1:]))
        for a,b in runs(ramp,diag["min_serial_run"]-1):
            for i in observed[a:b+1]:
                flag(i,j,"SERIAL_RUN",True)
        v=values[np.isfinite(values)]
        if len(v)>=5:
            med=np.median(v)
            mad=np.median(abs(v-med))
            if mad>0:
                tails[:,j]=abs(x[:,j]-med)>diag["tail_mad"]*1.4826*mad
    for i in observed:
        for j in np.flatnonzero(tails[i]):
            flag(i,j,"TAIL_ONLY",False)
        for a,b in runs(tails[i],diag["min_adjacent_extremes"]):
            for j in range(a,b):
                flag(i,j,"ADJACENT_EXTREMES",True)
    for rule in cfg["ratios"]:
        a,b,c=[cols.index(rule[k]) for k in ("numerator","denominator","ratio")]
        for i in observed:
            u,v,w=x[i,[a,b,c]]
            if np.isfinite([u,v,w]).all() and (v==0 or abs(u/v-w)>rule["tolerance"]):
                for j in (a,b,c):
                    flag(i,j,"RATIO_MISMATCH",True)


def parallels(x,cols,cfg,flag):
    minimum=cfg["multi_environment"]["min_overlap"]
    diag=cfg["diagnostics"]
    rows=[]
    for a,b in combinations(range(len(cols)),2):
        shared=np.flatnonzero(np.isfinite(x[:,a])&np.isfinite(x[:,b]))
        if len(shared)<minimum:
            continue
        u,v=x[shared,a],x[shared,b]
        delta=v-u
        offset=float(np.median(delta))
        same=np.isclose(delta,offset,atol=1e-9,rtol=1e-12)
        t=diag["reciprocal_tolerance"]
        # 两个测量值各可有 t 的舍入误差。只标疑点，不反转、不替换。
        with np.errstate(over="ignore",invalid="ignore"):
            inverse=(abs(u*v-1)<=t*(abs(u)+abs(v))+t*t)&(u*v>0)&(u!=v)
        if same.mean()>=diag["duplicate_fraction"] and np.unique(u[same]).size>=3:
            why="DUPLICATE_OR_OFFSET"
            for j in (a,b):
                flag(None,j,why,True)
                for i in shared[inverse&~same]:
                    flag(i,j,"POSSIBLE_RECIPROCAL",True)
        elif inverse.mean()>=diag["duplicate_fraction"] and np.unique(u[inverse]).size>=3:
            why="RECIPROCAL_SERIES"
            for j in (a,b):
                flag(None,j,why,True)
        else:
            continue
        rows.append([cols[a],cols[b],len(shared),offset,int(same.sum()),int(inverse.sum()),why])
    return rows


def run(root,study_id,run,inputs_run,config):
    out=fresh(location(root,"studies",study_id,"04A",run))
    origin=location(root,"studies",study_id,"02D",inputs_run)
    data=receive(root,origin,study_id,"study","sample_map","dictionary","cell_notes","matrix",
                 "genotype_table","phenotype_table","reference_table")
    info=unique(records(data["dictionary"]),"Source_Column")
    cols=list(info)
    settings=out/"phenotype.yaml"
    shutil.copyfile(config,settings)
    cfg=parameters(settings,info)
    raw=unique(records(data["matrix"]),"Sample_ID")
    roster={r["Sample_ID"]:r for r in records(data["sample_map"]) if r["VCF_Order"]}
    ids=list(roster)
    groups=np.asarray([r["Subspecies"] for r in roster.values()])
    locs=np.array([int(raw[s]["Source_Row"]) if s in raw else 0 for s in ids])
    if not locs.any():
        raise ValueError("没有共同材料")
    notes={(r["Sample_ID"],r["Source_Column"]):r["Reason"] for r in records(data["cell_notes"])}
    x=np.full((len(ids),len(cols)),np.nan)
    cells=[]
    blocked=defaultdict(set)
    def flag(i,j,reason,hold):
        col=cols[j]
        if hold:
            blocked[col].add(reason)
        if i is not None:
            cells.append([ids[i],locs[i] or "",col,raw.get(ids[i],{}).get(col,""),as_text(x[i,j]),reason,int(hold)])
    for j,c in enumerate(cols):
        if unknown(info[c]["Unit"]):
            flag(None,j,"UNKNOWN_UNIT",True)
        for i,s in enumerate(ids):
            diagnosis=notes.get((s,c),"") if s in raw else "NO_PHENOTYPE_ROW"
            x[i,j],action,stop=parse(raw.get(s,{}).get(c,""),diagnosis,cfg["ranges"].get(c))
            if action:
                flag(i,j,action,stop)
    review(x,cols,locs,cfg,flag)
    pairs=parallels(x,cols,cfg,flag)
    summary=[]
    for j,c in enumerate(cols):
        good=np.isfinite(x[:,j])
        n=int(good.sum())
        labeled=int((good&(groups!="")).sum())
        summary.append([c,info[c]["Trait_ID"],len(ids),n,(len(ids)-n)/len(ids),len(np.unique(x[good,j])),
                        labeled,as_text(group_r2(x[:,j],groups)),",".join(sorted(blocked[c]))])
    save(out/"observations.tsv",["Sample_ID",*cols],([s,*map(as_text,x[i])] for i,s in enumerate(ids)))
    save(out/"cells.tsv","Sample_ID Source_Row Source_Column Raw_Value Numeric_Value Reason Review",cells)
    save(out/"columns.tsv","Source_Column Trait_ID N_Total N Missing Distinct N_Group Group_R2 Review",summary)
    save(out/"pairs.tsv","Column_1 Column_2 N Offset N_Offset N_Inverse Reason",pairs)
    note=(f"原始面板 {len(ids)} 份，表型匹配 {int((locs>0).sum())} 份。"
          f"面板外的 {len(raw)-int((locs>0).sum())} 份仅见 02D，未参与估计。"
          f"共 {len(cols)} 列，{sum(bool(r[-1]) for r in summary)} 列有须复核的疑点。"
          "未修改原表。请核对 cells.tsv 的列名和原行号，以及 pairs.tsv 的环境疑点。")
    finish(root,out,study_id,note,dict(config=settings,observations=out/"observations.tsv",
           cells=out/"cells.tsv",columns=out/"columns.tsv",pairs=out/"pairs.tsv",dictionary=data["dictionary"],
           sample_map=data["sample_map"],study=data["study"],panel_table=data["genotype_table"],
           reference_table=data["reference_table"],input_table=origin/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--inputs-run",required=True)
    p.add_argument("--config",type=Path,default=Path(__file__).resolve().parents[2]/"config/phenotype.yaml")
    run(**vars(p.parse_args()))
