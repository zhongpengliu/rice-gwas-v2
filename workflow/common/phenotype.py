"""连续性状的设计、数值范围及来源检查。"""
from collections import defaultdict
import numpy as np
from .settings import load_yaml,check_fields,fraction,positive,text,number


def parameters(path,columns):
    cfg=load_yaml(path)
    check_fields(cfg,dict(
        observations=dict(trait_type=lambda v:v=="continuous",unknown_token=lambda v:v=="hold_trait",
                          unknown_unit=lambda v:v=="hold_trait"),
        single_environment=dict(max_missing=fraction,min_distinct=positive,max_group_r2=fraction),
        multi_environment=dict(estimator=lambda v:v=="REML",environment=lambda v:v in ("fixed","random"),
                               min_overlap=lambda v:positive(v) and v>=3,min_repeat_fraction=fraction,
                               min_h2=fraction,min_mean_correlation=lambda v:number(v) and -1<=v<=1),
        diagnostics=dict(min_serial_run=lambda v:positive(v) and v>=3,tail_mad=lambda v:number(v) and v>0,
                         min_adjacent_extremes=lambda v:positive(v) and v>=2,
                         duplicate_fraction=lambda v:fraction(v) and v>0.5,
                         reciprocal_tolerance=lambda v:number(v) and 0<=v<1),
        ranges=lambda v:type(v) is dict,ratios=lambda v:type(v) is list),"phenotype")
    for col,s in cfg["ranges"].items():
        bound=lambda v:v is None or number(v)
        check_fields(s,dict(min=bound,max=bound,unit=text,action=lambda v:v in ("MISSING","REVIEW"),
                            source=text),"ranges."+col)
        if (col not in columns or s["unit"]!=columns[col]["Unit"] or unknown(s["unit"])
            or (s["min"] is None and s["max"] is None)
            or (None not in (s["min"],s["max"]) and s["min"]>=s["max"])):
            raise ValueError("范围、列名或单位错误 "+col)
    for s in cfg["ratios"]:
        col=lambda v:text(v) and v in columns
        check_fields(s,dict(ratio=col,numerator=col,denominator=col,tolerance=lambda v:number(v) and v>=0,
                            source=text),"ratios")
        if len({s["ratio"],s["numerator"],s["denominator"]})!=3:
            raise ValueError("比值校验须指定不同的三列")
    return cfg


def unknown(unit):
    return unit.strip().upper() in ("","UNKNOWN","NA","N/A","未注明","未核实","待核实","未确认","?")


def families(columns):
    groups=defaultdict(list)
    for col,r in columns.items():
        if r["Trait_ID"]=="Sample_ID":
            raise ValueError("性状编号不能占用 Sample_ID")
        groups[r["Trait_ID"]].append(col)
    return groups


def as_text(x):
    return float(x) if np.isfinite(x) else "NA"


def scale(x):
    ok=np.isfinite(x)
    if ok.sum()<2 or np.ptp(x[ok])==0:
        return np.full_like(x,np.nan)
    return (x-np.nanmean(x))/np.nanstd(x,ddof=1)


def group_r2(x,groups):
    # 完整标签子集上的单因素方差解释比例。一个组或无组不能估计。
    mask=np.isfinite(x)&(groups!="")
    labels=np.unique(groups[mask])
    if len(labels)<2 or mask.sum()<=len(labels):
        return np.nan
    mean=x[mask].mean()
    total=((x[mask]-mean)**2).sum()
    between=0.
    for label in labels:
        tmp=x[mask&(groups==label)]
        between+=len(tmp)*(tmp.mean()-mean)**2
    return between/total if total>0 else np.nan
