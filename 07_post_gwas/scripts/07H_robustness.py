"""07H。只读 07B 固定区间及其正式来源。先查基线和变级原因，再查逐设置明细。"""
from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.candidate_tables import REGION, index, write_rows
from common.files import RELEASE, records
from common.post import FUSION_RULE, ROBUSTNESS_FILES, FORMAL
from post_data import Panel
from region_logic import Positions, plink_ld, counts
from robust_sources import sources, summaries, read_evidence, check_genotypes
from robust_parallel import verify_all
from robust_logic import (assess, model_peaks, paired, flag, cross_status, reproduce_rep,
                          reproduce_baseline, text)

HEAD = "Trait_ID Region_ID CHR Start End Rep_SNP Original_Tier "
FIELDS = HEAD+("Baseline_r2 Strict_r2 Panel_N Observed_N Baseline_Tier Strict_Tier Observed_Tier "
              "Baseline_Models Strict_Models Observed_Models LOO_Tested LOO_Changed Dependent_Models "
              "QC_Flag Observed_Status Rep_Priority Baseline_Reason Strict_Reason Observed_Reason "
              "Strict_Changed Observed_Changed Observed_Missing_LD LOO_With_Hit Fusion_Rule")
LOO = HEAD+("Model Model_Status Lead Lead_Status Panel_Paired_N Panel_r2 Observed_Paired_N Observed_r2 "
           "Linked Strict_Linked Observed_Linked Remaining_A A1 A2 B Linked_A Linked_A1 Linked_A2 Linked_B "
           "Without_Tier Changed Status Without_Models Without_Reason Fusion_Rule")


def head(q):
    return {**{k:q[k] for k in HEAD.split()[:-1]},"Original_Tier":q["Evidence_Tier"]}


def changed(original,result):
    if "NOT_GRADED" in (original,result):
        return "NA"
    return int(original!=result)


def leave_one_out(q,hits,peaks,pairs,models,status,base,strict,bonf,peff):
    """固定原坐标。去掉提名该坐标的设置时，只保留其余设置的票。"""
    original = q["Evidence_Tier"]
    full = {s:v[0][1] for s,v in pairs.items()}
    for s in models:
        state = status[q["Trait_ID"],s]["Status"]
        row = dict.fromkeys(LOO.split(),"NA")
        row.update(head(q),Model=s,Model_Status=state,Fusion_Rule=FUSION_RULE)
        if s in peaks:
            h = peaks[s]
            (n,x),(m,y) = pairs[s]
            row.update(Lead=h["key"],Panel_Paired_N=n,Observed_Paired_N=m)
            if h["qc"]!="PASS":
                row["Lead_Status"]="QC_REJECTED"
            else:
                row.update(Lead_Status="MISSING_LD" if x is None or y is None else "OK",
                           Panel_r2=text(x),Observed_r2=text(y),Linked=flag(x,base),
                           Strict_Linked=flag(x,strict),Observed_Linked=flag(y,base))
        else:
            row["Lead_Status"]="NO_REGIONAL_HIT" if state=="OK" else "UNAVAILABLE"
        if original=="NOT_GRADED":
            # 即便移除恰好消除了缺失配对，原基线仍不具备可比等级。
            row.update(Status="NOT_GRADED",Without_Tier="NOT_GRADED",Without_Reason=q["Tier_Reason"])
        elif state!="OK":
            row.update(Status="MODEL_UNAVAILABLE",Without_Reason=state)
        else:
            result = assess(hits,full,base,bonf,peff,q["QC_Flag"],omit=s)
            if s not in peaks and result.tier!=original:
                raise ValueError("移除无区间命中的设置改变了原等级 "+s)
            reason = "NO_REGIONAL_HIT" if s not in peaks else "OK"
            row.update(Status=reason,Without_Tier=result.tier,Changed=changed(original,result.tier),
                       Without_Models=result.models,Without_Reason=result.reason)
            fields = "Remaining_A A1 A2 B Linked_A Linked_A1 Linked_A2 Linked_B".split()
            row.update(zip(fields,(*result.regional,*result.direct),strict=True))
        yield row


def contrasts(q,hits,peaks,pairs,original,obs,models,status,base,strict,bonf,peff):
    """三个对照互不叠加。子集里的缺失配对不影响全体面板的逐一移除。"""
    full = {s:v[0][1] for s,v in pairs.items()}
    subset = {s:v[1][1] for s,v in pairs.items()}
    missing = [s for s,v in subset.items() if v is None and peaks[s]["qc"]=="PASS"]
    harder = assess(hits,full,strict,bonf,peff,q["QC_Flag"])
    observed = assess(hits,subset,base,bonf,peff,q["QC_Flag"])
    obs_status = "NOT_GRADED" if original.tier=="NOT_GRADED" else "MISSING_LD" if missing else "OK"
    detail = list(leave_one_out(q,hits,peaks,pairs,models,status,base,strict,bonf,peff))
    tested = [r for r in detail if r["Changed"]!="NA"]
    dependent = [r["Model"] for r in tested if r["Changed"]==1]
    result = head(q)
    result.update(Baseline_r2=base,Strict_r2=strict,Panel_N=len(obs),Observed_N=int(obs.sum()),
        Baseline_Tier=original.tier,Strict_Tier=harder.tier,Observed_Tier=observed.tier,
        Baseline_Models=original.models,Strict_Models=harder.models,Observed_Models=observed.models,
        LOO_Tested=len(tested),LOO_Changed=len(dependent),Dependent_Models=",".join(dependent) or "NA",
        QC_Flag=q["QC_Flag"],Observed_Status=obs_status,Rep_Priority=q["Rep_Priority"],
        Baseline_Reason=original.reason,Strict_Reason=harder.reason,Observed_Reason=observed.reason,
        Strict_Changed=changed(original.tier,harder.tier),Observed_Changed=changed(original.tier,observed.tier),
        Observed_Missing_LD=",".join(sorted(missing)) or "NA",
        LOO_With_Hit=sum(r["Lead_Status"] in ("OK","MISSING_LD") for r in tested),Fusion_Rule=FUSION_RULE)
    return result,detail


def check_delivery(regions,models,rows,details):
    """逐个区间核对键集合和比较分母，防止同样的总数掩盖缺行、重行或错层。"""
    result = index(rows,REGION)
    tests = index(details,(*REGION,"Model"))
    if (not set(models)<=set(FORMAL) or len(set(models))!=len(models) or result.keys()!=regions.keys()
            or set(tests)!={(*k,s) for k in regions for s in models}):
        raise ValueError("07H 固定区间或逐模型移除集合不一致")
    for k,q in regions.items():
        row = result[k]
        group = [tests[(*k,s)] for s in models]
        comparable = [r for r in group if r["Changed"]!="NA"]
        altered = [r["Model"] for r in comparable if r["Changed"]==1]
        if (any(r[key]!=value for r in [row,*group] for key,value in head(q).items())
                or row["Baseline_Tier"]!=q["Evidence_Tier"]
                or row["LOO_Tested"]!=len(comparable) or row["LOO_Changed"]!=len(altered)
                or row["Dependent_Models"]!=(",".join(altered) or "NA")):
            raise ValueError(f"07H 原值、有效分母或依赖设置不一致 {k}")
        for r in group:
            valid = r["Status"] in ("OK","NO_REGIONAL_HIT")
            if (valid!=(r["Changed"]!="NA") or valid and r["Changed"]!=changed(r["Original_Tier"],r["Without_Tier"])
                    or r["Status"]=="NO_REGIONAL_HIT" and r["Changed"]!=0):
                raise ValueError(f"07H 变级标记错误 {k} {r['Model']}")


def audit_trait(d,t,idx,settings,peff,status,regions,groups,hits,anchors):
    base,strict = settings["direct_r2"],d.task.cfg["strict_r2"]
    bonf = float(d.plan[t]["Trait_Threshold"])
    models = d.task.cfg["models"]
    obs = np.isfinite(d.y[t])
    raw = [h for s in models for h in hits[t,s].values()]
    calls = idx.calls({h["key"] for h in raw})
    check_genotypes(t,regions,groups,raw,calls,obs,settings["min_hom"])
    keys = [k for k in regions if k[0]==t]
    peaks = {k:model_peaks(groups[k]) for k in keys}
    # 全部原始正式主峰用 PLINK 交叉核对，不使用 07B 的主峰标签或档位作输入。
    plink_ld(d,{h["key"] for group in peaks.values() for h in group.values()},calls)
    reps = {k:reproduce_rep(regions[k],peaks[k],calls,base,bonf,peff) for k in keys}
    strong = {k for k in keys if counts(groups[k],bonf,peff)[1]}
    frozen = {}
    for k in keys:
        q = regions[k]
        refs = {reps[j] for j in strong if regions[j]["CHR"]!=q["CHR"]}
        inter = cross_status(q,refs,anchors[k],calls,obs,settings["interchr_r2"])
        pairs = {s:paired(reps[k],h["key"],calls,obs) for s,h in peaks[k].items()}
        original = reproduce_baseline(q,groups[k],peaks[k],pairs,calls,obs,base,bonf,peff,inter)
        frozen[k] = pairs,original
    for k in keys:
        pairs,original = frozen[k]
        yield contrasts(regions[k],groups[k],peaks[k],pairs,original,obs,models,status,base,strict,bonf,peff)


def run(task):
    d = Panel(task)
    settings,peff = sources(d)
    status,info = summaries(d,settings)
    regions,groups,hits = read_evidence(d,status)
    anchors = defaultdict(dict)
    for row in records(task.read("07B","interchr","interchr_ld.tsv")):
        if row["Reference"]!="BONF":
            continue
        k = row["Trait_ID"],row["Region_ID"]
        if k not in regions or row["Anchor"] in anchors[k]:
            raise ValueError(f"07B 跨染色体主参照重复或区间不符 {k}")
        anchors[k][row["Anchor"]] = row
    workers,nfiles = verify_all(d,info,hits)
    idx = Positions(d)
    models = task.cfg["models"]
    rows,details,coverage = [],[],[]
    for t in d.traits:
        start = len(rows)
        for row,tests in audit_trait(d,t,idx,settings,peff,status,regions,groups,hits,anchors):
            rows.append(row)
            details.extend(tests)
        current = rows[start:]
        unavailable = [s+"="+status[t,s]["Status"] for s in models if status[t,s]["Status"]!="OK"]
        exploration = status.get((t,"06N"),{}).get("Status","DISABLED")
        coverage.append(f"| {t} | {d.plan[t]['N']} | {len(models)-len(unavailable)}/{len(models)} | "
            f"{', '.join(unavailable) or '无'} | {exploration} | {len(current)} | "
            f"{sum(r['Strict_Changed']==1 for r in current)} | {sum(r['Observed_Changed']==1 for r in current)} | "
            f"{sum(r['LOO_Tested'] for r in current)} | {sum(r['LOO_Changed'] for r in current)} |")
    check_delivery(regions,models,rows,details)
    files = {name:task.out/file for name,file in ROBUSTNESS_FILES.items()}
    write_rows(files["tier"],FIELDS.split(),rows)
    write_rows(files["leave"],LOO.split(),details)
    totals = Counter(r["Status"] for r in details)
    def ratio(field,table=rows):
        valid = [r[field] for r in table if r[field]!="NA"]
        return f"{sum(valid)}/{len(valid)}" if valid else "NA（有效比较 0）"
    task.save(f"版本 {RELEASE}，单步目标 `snakemake post_robustness`，Fusion_Rule={FUSION_RULE}。来源 {task.sources['consensus_table'].parent.name}，"
        f"模式 {settings['grading']}。固定 {len(rows)} 个区间和原代表。正式设置 {', '.join(models)}。"
        f"核验 {nfiles} 份可用扫描表，最多 {workers} 个并行进程。"
        f"06N 及同 K 对照不参加移除。各步来源见 inputs.tsv。"
        f"\n\n基线与 07B 一致。原直接 LD r² ≥ {settings['direct_r2']}，严格 r² ≥ {task.cfg['strict_r2']}。"
        f"变级数/可比区间数，严格门槛 {ratio('Strict_Changed')}，有表型子集 {ratio('Observed_Changed')}。"
        f"逐一移除 {len(details)} 行，变级数/可比行数 {ratio('Changed',details)}。"
        f"各状态 {', '.join(f'{s} {n}' for s,n in sorted(totals.items())) or '无记录'}。"
        "\n\n先看 tier_robustness.tsv 的等级、原因和有效分母，再查 leave_one_model_out.tsv 的逐对实测人数和支持。"
        "NO_REGIONAL_HIT 是有模型但本区无命中，核实等级不变后计入有效比较。"
        "LOO_With_Hit 单列实际移除合格命中的可比行。不可用或未分级的 Changed 留 NA。"
        "固定区间复核不重新建区，不改变原等级。"
        "\n\n| 性状 | 有表型 N | 可用正式设置 | 不可用原因 | 06N | 区间 | 严格变级 | 子集变级 | 有效移除 | 移除变级 |\n"
        "|---|---:|---:|---|---|---:|---:|---:|---:|---:|\n"+"\n".join(coverage),**files)


if __name__=="__main__":
    run(stage("07H"))
