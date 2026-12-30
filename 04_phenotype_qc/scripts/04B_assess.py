"""04B 按来源列评估质量。极端值只标记，亚群差异不用于删除材料。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import skew, kurtosis

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import records, save, unique
from common.phenotype import stage
from common.settings import load_yaml
from common.workbook import source_rows


def measurements(rows, names):
    # 仅在数值矩阵内解析 NA，样本编号保持字符串，包括 001、1 和 NA。
    a = np.array([[np.nan if row[k]=="NA" else float(row[k]) for k in names]
                  for row in rows.values()],dtype=float)
    if np.isinf(a).any():
        raise ValueError("清理后的矩阵出现无限值")
    return dict(zip(names,a.T))


def subspecies(task, rows):
    if not task.cfg["use_groups"]:
        return {}
    table = task.read("match_table","sample_map","sample_map.tsv")
    if task.read("match_table","phenotype_table",None)!=task.read("clean_table","phenotype_table",None):
        raise ValueError("02D 与 04A 指向不同的 02C")
    match = unique(records(table),"Sample_ID")
    if {k:r["Phenotype_Row"] for k,r in match.items() if r["Phenotype_Row"]} != {
            k:r["Source_Row"] for k,r in rows.items()}:
        raise ValueError("02D 样本或原始行号与 04A 不一致")
    labels = np.array([match[s]["Subspecies"] for s in rows])
    return {g:labels==g for g in sorted(set(labels)-{"","UNKNOWN"})}


def serial_fields(task, rules, rows):
    keys = {r["Serial_Column"] for r in rules.values() if r["Serial_Column"]}
    if not keys:
        return {}
    task.links["phenotype_table"] = task.read("clean_table","phenotype_table",None)
    cfg = load_yaml(task.read("phenotype_table","study",None))
    if not keys <= set(cfg.get("metadata_columns",[])):
        raise ValueError("Serial_Column 只能引用 study.yaml 登记的材料信息列")
    source = task.read("phenotype_table","observations",None)
    data, position = {}, {}
    for i,cells in source_rows(source,cfg):
        if i==cfg.get("header_row",1):
            position = {key:[v for v,_ in cells].index(key) for key in keys}
        elif position:
            data[str(i)] = cells
    result = {}
    for name,j in position.items():
        numbers = []
        for item in rows.values():
            cells = data[item["Source_Row"]]
            v = cells[j][0] if j<len(cells) else ""
            try:
                numbers.append(float(v))
            except ValueError:
                numbers.append(np.nan)
        result[name] = np.asarray(numbers)
    return result


def runs(mask, minimum):
    edges = np.flatnonzero(np.diff(np.r_[0,mask,0]))
    for start,end in edges.reshape(-1,2):
        if end-start>=minimum:
            yield start,end


def group_metrics(y, groups):
    detail, rates, usable = {}, [], []
    for name,mask in groups.items():
        values = y[mask & np.isfinite(y)]
        rates.append((int(mask.sum())-values.size)/int(mask.sum()))
        detail[name] = dict(n=int(mask.sum()),valid=values.size,missing=rates[-1])
        if values.size:
            usable.append(values)
    r2 = None
    if len(usable)>1:
        all_y = np.concatenate(usable)
        total = np.sum((all_y-all_y.mean())**2)
        if total>0:
            r2 = sum(len(v)*(v.mean()-all_y.mean())**2 for v in usable)/total
    gap = max(rates)-min(rates) if len(rates)>1 else None
    return r2,gap,json.dumps(detail,ensure_ascii=False,separators=(",",":"))


def summary(y, groups, cfg):
    valid = np.isfinite(y)
    v = y[valid]
    n = v.size
    missing = (y.size-n)/y.size
    distinct = np.unique(v).size
    med = np.median(v) if n else np.nan
    mad = np.median(np.abs(v-med)) if n else np.nan
    extremes = np.flatnonzero(np.abs(y-med)*0.67448975 > cfg["outlier_mad_z"]*mad) if mad>0 else []
    q = np.percentile(v,[0,25,50,75,100]) if n else [None]*5
    moments = [v.mean() if n else None, v.std(ddof=1) if n>1 else None,
               skew(v,bias=False) if distinct>1 and n>2 else None,
               kurtosis(v,bias=False) if distinct>1 and n>3 else None]
    r2,gap,detail = group_metrics(y,groups)
    fields = [y.size,n,missing,distinct,*q,*moments,mad,len(extremes),r2,gap,detail]
    fields = ["NA" if a is None or isinstance(a,float) and not np.isfinite(a) else a for a in fields]
    return fields,extremes,r2,gap


def compare_pairs(plan, values, cfg, add):
    """先比较同一分析性状的原始环境，避免重复测量被当成独立重复。"""
    families = defaultdict(list)
    for r in plan:
        families[r["Trait_ID"]].append(r["Source_Column"])
    for target,keys in families.items():
        for a,b in combinations(keys,2):
            x,y = values[a],values[b]
            ok = np.isfinite(x) & np.isfinite(y)
            n = int(ok.sum())
            if n<cfg["min_overlap"]:
                add(a,"LOW_OVERLAP",other=b,detail=f"n={n}",target=target)
                continue
            # 只容许浮点运算的有效位误差，微小量纲不能因固定小数位而被判成重复。
            offsets = np.sort(x[ok]-y[ok])
            scale = max(np.max(np.abs(x[ok])),np.max(np.abs(y[ok])))
            tol = np.finfo(float).eps*scale*16
            spans = np.searchsorted(offsets,offsets+tol,side="right") - np.arange(n)
            start = np.argmax(spans)
            count = int(spans[start])
            mode = np.median(offsets[start:start+count])
            if count/n >= cfg["review_constant_offset"]:
                add(a,"DUPLICATE_ENV" if abs(mode)<=tol else "FIXED_OFFSET",other=b,
                    detail=f"{count}/{n}, delta={mode}",target=target)


def plots(path, values, groups):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.font_manager import fontManager, FontProperties
    # 使用已有的系统中文字体，异地缺字库时仍保留原列序号以便回查。
    cjk = next((f.fname for f in fontManager.ttflist if Path(f.fname).name in (
        "NotoSansCJK-Regular.ttc","SourceHanSansSC-Regular.otf","simhei.ttf","wqy-zenhei.ttc")),None)
    title = FontProperties(fname=cjk,size=9)
    label_font = FontProperties(fname=cjk,size=7)
    matplotlib.rcParams["text.parse_math"] = False
    names = list(values)
    with PdfPages(path) as pdf:
        for start in range(0,len(names),6):
            subset = names[start:start+6]
            fig,axes = plt.subplots(len(subset),2,squeeze=False,figsize=(10,11.7))
            for j,name in enumerate(subset):
                hist,box = axes[j]
                y = values[name]
                v = y[np.isfinite(y)]
                limit = 38 if name.isascii() else 20
                label = name[:limit] if cjk or name.isascii() else "see columns.tsv"
                hist.set_title(f"{start+j+1}. {label}   n={len(v)}",loc="left",fontproperties=title)
                if len(v):
                    hist.hist(v,bins=min(24,int(len(v)**0.5)+1),color="#267461")
                    chunks = [("全体" if cjk else "All",v)]+[(g,y[m & np.isfinite(y)]) for g,m in groups.items()]
                    items = [(g[:12] if cjk or g.isascii() else f"G{i}",d) for i,(g,d) in enumerate(chunks) if len(d)]
                    box.boxplot([d for _,d in items],orientation="horizontal",
                                tick_labels=[g for g,_ in items],flierprops={"markersize":2})
                    for tick in box.get_yticklabels():
                        tick.set_fontproperties(label_font)
                else:
                    hist.text(.3,.5,"无有效观测" if cjk else "No observed values",fontproperties=title)
                    box.set_axis_off()
                for ax in hist,box:
                    ax.tick_params(labelsize=7)
                    ax.spines[["top","right"]].set_visible(False)
            fig.subplots_adjust(left=.08,right=.96,bottom=.06,top=.95,hspace=.68,wspace=.36)
            pdf.savefig(fig)
            plt.close(fig)


def run(task):
    plan = list(records(task.read("clean_table","plan","trait_plan.tsv")))
    rules = {r["Source_Column"]:r for r in plan}
    rows = unique(records(task.read("clean_table","clean","clean.tsv")),"Sample_ID")
    ids = list(rows)
    if not ids or list(next(iter(rows.values())))!=["Sample_ID","Source_Row",*rules]:
        raise ValueError("04A 设计表与数据列不一致")
    cfg = task.cfg
    values = measurements(rows,rules)
    groups = subspecies(task,rows)
    serials = serial_fields(task,rules,rows)
    notes, columns = [], []
    held, flags, row_errors = defaultdict(set),defaultdict(set),defaultdict(set)

    def add(name,code,i=None,other="",detail="",target="",hold=False):
        sid = ids[i] if i is not None else ""
        notes.append([name,sid,rows[sid]["Source_Row"] if sid else "",code,other,detail,target])
        flags[name].add(code)
        if hold:
            held[name].add(code)

    for change in records(task.read("clean_table","changes","changes.tsv")):
        name,why = change["Source_Column"],change["Reason"]
        if why=="OUT_OF_RANGE":
            row_errors[change["Sample_ID"]].add(name)
        if why in ("ZERO_REVIEW","UNRESOLVED_TEXT","INVALID_NUMBER","FORMULA_UNEVALUATED","BOOLEAN","DATE"):
            flags[name].add(why)
            if why=="ZERO_REVIEW":
                held[name].add(why)
    for sid,keys in row_errors.items():
        if len(keys)>=2:
            add(sorted(keys)[0],"ROW_CLUSTER",ids.index(sid),detail=" | ".join(sorted(keys)))
    compare_pairs(plan,values,cfg,add)
    with ThreadPoolExecutor(max_workers=task.jobs) as pool:
        summaries = list(pool.map(lambda y:summary(y,groups,cfg),values.values()))
    for j,(name,r) in enumerate(rules.items()):
        y = values[name]
        fields,extremes,r2,gap = summaries[j]
        _,n,missing,distinct = fields[:4]
        single = []
        if n<cfg["min_samples"]:
            single.append("LOW_N")
        if missing>cfg["max_missing"]:
            single.append("MISSING")
        if distinct<=1:
            add(name,"NO_VARIATION",hold=True)
        if r["Type"]=="continuous" and distinct<cfg["min_unique"]:
            single.append("LOW_UNIQUE")
        if r2 is not None and r2>cfg["review_group_r2"]:
            add(name,"GROUP_R2",detail=str(r2))
        if gap is not None and gap>cfg["review_group_missing_gap"]:
            add(name,"MISSING_GAP",detail=str(gap))
        for i in extremes:
            add(name,"MAD_OUTLIER",i,detail=str(y[i]))
        size = cfg["min_serial_run"]
        for start,end in runs(np.diff(y)==1,size-1):
            if np.all(y[start:end+1]%1==0):
                add(name,"SEQUENCE",start,detail=f"end={ids[end]}, n={end-start+1}")
        if r["Serial_Column"]:
            ref = serials[r["Serial_Column"]]
            for start,end in runs(y==ref,size):
                add(name,"COPIED_SERIAL",start,r["Serial_Column"],f"end={ids[end-1]}, n={end-start}",hold=True)
        tol = float(r["Tolerance"] or 0)
        if r["Numerator"]:
            a,b = values[r["Numerator"]],values[r["Denominator"]]
            expected = np.divide(a,b,out=np.full_like(y,np.nan),where=b!=0)
            bad = np.isfinite(y+a+b) & ((b==0)|(np.abs(y-expected)>tol))
            if bad.any():
                for ref in (r["Numerator"],r["Denominator"]):
                    flags[ref].add("RATIO_SOURCE_REVIEW")
            for i in np.flatnonzero(bad):
                add(name,"RATIO_MISMATCH",i,r["Numerator"]+"/"+r["Denominator"],
                    f"value={y[i]}, expected={expected[i]}",hold=True)
        if r["Reciprocal_With"]:
            other = r["Reciprocal_With"]
            x = values[other]
            for i in np.flatnonzero((x!=y)&(np.abs(x*y-1)<=tol)):
                add(name,"POSSIBLE_RECIPROCAL",i,other,f"{y[i]} / {x[i]}",hold=True)
                held[other].add("POSSIBLE_RECIPROCAL")
                flags[other].add("POSSIBLE_RECIPROCAL")
        for why in single:
            add(name,why)
        columns.append([j+1,name,*fields,";".join(single)])
    for row in columns:
        name = row[1]
        row.extend([";".join(sorted(held[name])),";".join(sorted(flags[name]))])
    out = task.out
    save(out/"columns.tsv", "Index Source_Column Total Valid Missing_Fraction Unique Min Q1 Median Q3 Max "
         "Mean SD Skew Excess_Kurtosis MAD Outliers Group_R2 Group_Missing_Gap Groups Single_Fail Hold Flags",columns)
    save(out/"review.tsv","Source_Column Sample_ID Source_Row Reason Other Detail Trait_ID",notes)
    plots(out/"distribution.pdf",values,groups)
    h = sum(bool(row[-2]) for row in columns)
    info = f"共 {len(ids)} 份材料、{len(columns)} 个测量列，{h} 列需先核实。"
    info += f"单列未达标 {sum(bool(row[-3]) for row in columns)} 列。原始值未变更。\n\n"
    info += f"已知亚群 {len(groups)} 个。“NA” 表示无法计算。亚群差异、统计尾部只标记。"
    info += "\n\n同一性状的环境配对按设计表检查。未声明的公式、材料序号或环境关系不推断。"
    info += "分布图序号对应 columns.tsv 的 Index，零值及原始编码见 04A/changes.tsv。"
    task.save(info,columns=out/"columns.tsv",review=out/"review.tsv",distribution=out/"distribution.pdf")


if __name__=="__main__":
    run(stage("04B"))
