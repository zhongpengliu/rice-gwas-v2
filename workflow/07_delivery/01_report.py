"""07A 按 06H 的清单生成自包含离线图册、原始尺度统计表和方法记录。无需历史对照。"""
import base64
from collections import Counter,defaultdict
import json
import os
import shutil
from tempfile import TemporaryDirectory
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common.files import RELEASE,arguments,fresh,location,records,unique,save,finish,receive
from common.paths import required_file
from common.settings import load_yaml
from figures import plot

HERE=Path(__file__).resolve().parent


def compare(path,current):
    old=unique(records(path),"Trait_ID")
    fields="Trait_ID Report_Role N Study_Hits Regions".split()
    if not old or any(any(k not in r for k in fields) or r["Report_Role"] not in ("PRIMARY","SENSITIVITY")
                      or any(int(r[k])<0 for k in fields[2:]) for r in old.values()):
        raise ValueError("历史对照表应为同口径的逐性状汇总")
    result=[]
    for tid in sorted(old.keys()|current.keys()):
        a,b=old.get(tid),current.get(tid)
        state="NEW" if not a else "OLD_ONLY" if not b else "ROLE_CHANGED" if a["Report_Role"]!=b["Report_Role"] else "SHARED"
        result.append([tid,state,*[(row or {}).get(k,"NA") for k in fields[1:] for row in (a,b)]])
    return result


def cost(path,study,run):
    rows=unique(records(path),"Job_ID")
    total=0
    for r in rows.values():
        if list(r)!="Job_ID Study_ID Result_Run Module CPUs Elapsed_Seconds State".split():
            raise ValueError("核时输入表头不符")
        if (r["Study_ID"],r["Result_Run"])!=(study,run) or r["Module"] not in ("06","07"):
            raise ValueError("核时只接受明确归入本批次 06、07 的记录，不能重复累计历史制备")
        if int(r["CPUs"])<1 or int(r["Elapsed_Seconds"])<0 or not r["State"]:
            raise ValueError("资源用量不合法")
        total+=int(r["CPUs"])*int(r["Elapsed_Seconds"])
    if not rows:
        raise ValueError("核时表为空")
    return dict(jobs=len(rows),hours=total/3600,states=dict(Counter(r["State"] for r in rows.values())))


def detail(root,owner,files):
    data=defaultdict(dict)
    for r in records(files["sources"]):
        key=files[r["Key"]]
        t,name=r["Trait_ID"],r["Component"]
        if name in data[t] or key.name!="inputs.tsv":
            raise ValueError("来源重复或不是交接表")
        data[t][name]=receive(root,key.parent,owner)
    return data


def methods(meta,plans,summary,details,pan,cfg):
    study,batch=meta["study"],meta["batch"]
    analyses=list(summary.values())
    k=meta["chosen_k"] or "未执行"
    origin=meta["group_source"]
    scope=meta["role"]
    r=cfg["regions"]
    fine=cfg["finemapping"]
    s=cfg["scan"]
    lines=[
        f"# {study} · {batch} · Rice GWAS {RELEASE}",
        f"本批角色为 {scope}，面板为 {meta['panel']}，参考为 {meta['reference']}。实际纳入 {len(analyses)} 个性状。"
        f"主面板有 {meta['n']} 份材料和 {meta['markers']} 个双等位 SNP。每个性状按有效表型取子集。"
        "原始测序文件、屏蔽后分型与最终质控面板属于三个阶段。本报告的关联结果由最终面板产生。",
        f"协变量为截距和前 {pan['population']['pca_use']} 个主成分。亲缘矩阵为 GEMMA -gk 2 的全主面板估计。"
        f"本批选用的祖源 K 为 {k}，频率分组来源为 {origin}。祖源类别不等同于亚种。",
        f"主模型 GEMMA LMM 使用 Wald 检验。最大位点缺失比例 {s['gemma_max_missing']}，最小等位频率 {s['gemma_min_maf']}。"
        f"ALT 为效应等位基因。单性状阈值为 {s['alpha']} / {meta['markers']}，研究内阈值再除以 {meta['family']}。"
        "过滤和无效值分别报告。无效值不参与选峰，不从校正分母中扣除。",
        f"达到单性状阈值的位点各向两侧扩展 {r['seed_pad_bp']} bp，裁剪到序列范围，合并间隙至多 {r['merge_gap_bp']} bp。"
        f"染色体内主位点按 r² ≥ {r['samechr_high_ld_r2']} 定义 LD 连通分量。区间数和分量数都不代表已证实的因果信号数。",
        "曼哈顿图展示有效检验，超过 60000 个点时每个物理分箱保留最高点并抽取背景。"
        "Q–Q 图显示经验分位数和独立均匀分布假设下的点态 95% 参考带。λGC 为一自由度卡方换算的描述统计，未用于修正 P。"
    ]
    if meta["simulation"]:
        lines.insert(1,"模拟数据软件验收演示，不能解释为真实研究发现。")
    if any("conditional" in details[t] for t in summary):
        lines.append(f"条件分析按区间分别控制主标记，范围为主标记两侧 {r['conditional_pad_bp']} bp，使用相同的 PC 和亲缘。")
    if any("finemap" in details[t] for t in summary):
        lines.append(f"精细定位使用与零模型匹配的 LD 和得分，SuSiE-inf profile MLE，L={fine['effects']}，"
                     f"覆盖率 {fine['coverage']}，纯度 {fine['purity']}。主窗口按距人为切口的净距选择。只报告收敛主窗口的 PIP。")
    if any("genes" in details[t] for t in summary):
        lines.append("区间基因使用另行提供的同参考坐标表。MAGMA 数值如有提供，是未经基因层多重校正的原始 P 值。"
                     "区间重叠或外部功能证据不足以确认因果基因。")
    lines.append("## 性状及实际运行范围")
    for tid,row in summary.items():
        models=[key[6:] for key in details[tid] if key.startswith("model_")]
        note=", ".join(models) if models else "无"
        lines.append(f"- {tid}，{row['Method']}，单位 {plans[tid]['Unit']}，有效材料 {row['N']}，"
                     f"有效检验 {row['Valid']}，无效统计量 {row['Invalid']}，补充模型 {note}。")
    lines.append("相同材料上的补充模型不构成独立重复。未检验、未收敛、缺失和零分分别保留。"
                 "历史表如有提供，只比较登记字段，不推断不同设计和参考间的等价性。")
    if meta["usage"]:
        lines.append(f"提供了 {meta['usage']['jobs']} 条 06、07 本批作业，共 {meta['usage']['hours']:.4f} 分配核时。"
                     "包括登记的失败尝试，未重复加入面板制备成本。核时不等于费用。")
    return "\n\n".join(lines)+"\n"


def write_page(out,data):
    # JSON 只作数据读取。用户文本不能结束脚本标签，也不作为 HTML 插入。
    raw=json.dumps(data,ensure_ascii=False,separators=(",",":"),allow_nan=False)
    raw=raw.replace("<",r"\u003c").replace(">",r"\u003e").replace("&",r"\u0026")
    html=(HERE/"report.html").read_text()
    html=html.replace("/*STYLE*/",(HERE/"report.css").read_text())
    html=html.replace("/*INTERACTIVE*/",(HERE/"report.js").read_text())
    html=html.replace("__PAYLOAD__",raw)
    (out/"index.html").write_text(html,encoding="utf8")


def run(root,study_id,run,result_run,comparison,usage,simulation):
    out=fresh(location(root,"studies",study_id,"07A",run))
    plots=out/"figures"
    tables=out/"tables"
    plots.mkdir()
    tables.mkdir()
    source=location(root,"studies",study_id,"06H",result_run)
    files=receive(root,source,study_id)
    parts=detail(root,study_id,files)
    summary=unique(records(files["summary"]),"Trait_ID")
    plan=unique(records(files["plan"]),"Trait_ID")
    dims=unique(records(files["sizes"]),"Chrom_ID")
    cfg=load_yaml(files["config"])
    control=load_yaml(files["panel_config"])
    study=load_yaml(files["study"])
    selected={k for k,r in plan.items() if r["Use"]=="RUN"}
    if (not selected or selected!=summary.keys() or parts.keys()!=selected or study["study_id"]!=study_id
            or len({r["Report_Role"] for r in summary.values()})!=1):
        raise ValueError("计划、范围与实际交付不一致")
    loci=list(records(files["loci"]))
    groups=list(records(files["panel"]))
    labels=Counter(r["Comparison_Group"] or "UNASSIGNED" for r in groups)
    cv=list(records(files["cv"]))
    first=next(iter(summary.values()))
    meta=dict(study=study_id,panel=study["panel_id"],reference=study["reference_id"],batch=result_run,
              version=RELEASE,simulation=simulation,role=first["Report_Role"],n=len(groups),markers=sum(int(r["Markers"]) for r in dims.values()),
              family=len(plan),groups=dict(labels),group_source=groups[0]["Group_Source"],
              chosen_k=next((r["K"] for r in cv if r["Selected"]=="1"),None),usage=None,
              ld=next(records(files["ld_summary"])),pcs=control["population"]["pca_use"])
    if usage:
        meta["usage"]=cost(required_file(root,usage),study_id,result_run)
    exports={}
    def copy(label,path):
        dst=tables/(label+".tsv")
        shutil.copyfile(path,dst)
        exports[label]=dst
    for name in ("plan","summary","loci","status","support","models","interaction","ld","ld_summary","cv","pruning","sizes"):
        copy(name,files[name])
    historical=[]
    if comparison:
        historical=compare(required_file(root,comparison),summary)
        exports["comparison"]=tables/"comparison.tsv"
        save(exports["comparison"],"Trait_ID Status Old_Role New_Role Old_N New_N Old_Hits New_Hits Old_Regions New_Regions",historical)
    datasets=[]
    available=("conditional","residual_hits","windows","credible","ties","pip","overlap","coverage",
               "genes","frequencies","contrasts","lead_ld","interaction","lod","selected")
    for i,(t,row) in enumerate(summary.items(),1):
        info=plan[t]
        links=parts[t]
        entry=links["scan"]
        match=next(records(entry["summary"]))
        if (any(match[k]!=row[k] for k in match.keys()&row.keys()) or info["Report_Role"]!=row["Report_Role"]
                or int(info["N_Panel"])!=len(groups) or int(info["Markers"])!=meta["markers"]
                or int(info["Family_Size"])!=len(plan)):
            raise ValueError("图册与原检验不一致 "+t)
        label=f"T{i:03}"
        image=plots/(label+".png")
        stats=plot(image,entry["statistics"],info,row,dims)
        exports[label+"_plot"]=image
        details=[r for r in loci if r["Trait_ID"]==t]
        if len(details)!=int(row["Regions"]) or any(not 1<=int(r["Start"])<=int(r["Position"])<=int(r["End"])
                 <=int(dims[r["Chrom_ID"]]["Length"]) for r in details):
            raise ValueError("区间计数或坐标错误 "+t)
        more={}
        for component,mapping in links.items():
            for field in available:
                if field not in mapping:
                    continue
                src=mapping[field]
                if field=="lod":
                    dst=tables/(label+"_lod.csv")
                    shutil.copyfile(src,dst)
                    exports[label+"_lod"]=dst
                else:
                    copy(label+"_"+field,src)
                if field in ("windows","contrasts","frequencies","coverage","overlap","conditional"):
                    more[field]=list(records(src))
        datasets.append(dict(id=t,summary=row,plan=info,stats=stats,regions=details,detail=more,
                             image=base64.b64encode(image.read_bytes()).decode("ascii")))
    text=methods(meta,plan,summary,parts,control,cfg)
    (out/"methods.md").write_text(text,encoding="utf8")
    write_page(out,dict(meta=meta,traits=datasets,methods=text,history=historical,
               models=list(records(files["models"])),support=list(records(files["support"])),
               interactions=list(records(files["interaction"]))))
    note=(f"已交付 {len(summary)} 个性状、{len(loci)} 个区间，角色 {meta['role']}。打开 index.html，"
          "方法见 methods.md，图表在 figures 和 tables。未提供的历史记录与核时不填零。"
          "完整单标记扫描、日志和原始数据保留在上游，不随离线报告复制。")
    finish(root,out,study_id,note,dict(exports,html=out/"index.html",methods=out/"methods.md"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--result-run",required=True,help="06H 批次")
    p.add_argument("--simulation",action="store_true",help="标明此份报告使用模拟数据")
    p.add_argument("--comparison",help="可选，数据根下的历史性状汇总")
    p.add_argument("--usage",help="可选，数据根下的本批资源记录")
    with TemporaryDirectory() as fonts:
        os.environ["MPLCONFIGDIR"]=fonts
        run(**vars(p.parse_args()))
