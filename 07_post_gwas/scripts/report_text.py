"""07I 双语方法与报告。摘要指标使用同一份已核对的当前批次记录。"""
from collections import Counter
from importlib.metadata import version
import json
import sys
import re

from common.association import STEPS
from common.files import content,manifest
from common.paths import required_file
from common.settings import embedded
from model_evidence import MODELS

NA="NA"


def summary(counter):
    return ", ".join(f"{k}={n}" for k,n in sorted(counter.items())) or "0"


def banner(d):
    m=d.info
    return (f"{m['Data_Use']} · {m['Fusion_Rule']} · {m['Delivery_Scope']} {m['Delivery_Coverage']}  ·  来源批次 {m['Batch_ID']}  ·  {m['Mode']}  ·  "
            f"07G 校正覆盖 {m['Correction_Coverage']}  ·  M_Planned = {m['M_Planned']}")


def coverage_text(d):
    m=d.info
    return (f"正式设置 {m['Formal_Settings']} 项，探索设置 {m['Exploratory_Settings']} 项。"
            f"可用正式设置与性状组合 {m['Available_Formal_Trait_Models']}/{m['Formal_Trait_Models']}，"
            f"参与移除 {m['LOO_Settings']} 项设置。GEMMA 显著位点 {m['Primary_Hits']} 条，"
            f"其中研究级 {m['Primary_Study_Hits']} 条，未入窗 {m['Primary_No_Window']} 条。"
            f"本批 {m['Region_Count']} 个区间、{m['LD_Clusters']} 个连锁簇、{m['Windows']} 个窗口，"
            f"仅单位点一致 {m['Strict_Single_Only']} 个。实际入选候选 {m['M_Batch']} 条，可估计 {m['Estimable']} 条。"
            f"多位点附表 {m['Supplementary_Rows']} 条。共享 {m['SHARED']}，确认独有 {m['UNIQUE_CONFIRMED']}，"
            f"面板受限 {m['PANEL_LIMITED']}，位点受限 {m['QC_LIMITED']}，设置不可用 {m['MODEL_UNAVAILABLE']}，"
            f"混合受限 {m['MIXED_LIMITATION']}。仅受面板限制且全量过线 {m['Panel_Limited_Full']} 条，"
            f"06N 可核验的探索命中 {m['Exploratory_Hits']} 条。"
            f"可比较移除 {m['LOO_Tested']} 行，实际移除合格命中 {m['LOO_With_Hit']} 行，变级 {m['LOO_Changed']} 行。"
            f"独立验证状态 {m['Independent_Status']}。")


def report(d,notes):
    m=d.info
    return (banner(d)+"\n\n单步命令 `snakemake post_delivery`。软件交接号 "+m["Release"]+
            "。原始批号见 inputs.tsv，参数见下方配置，软件版本和统计口径见 Methods_CN_EN.md。"
            "\n\n本批性状 "+m["Traits"]+"。"+coverage_text(d)+
            f"\n\n正式设置 {m['Formal_Models']}。探索层 {m['Exploratory_Models']} 不参与移除。"
            f"图件 {len(d.plots)} 张。先打开 index.html，多位点明细见 supplementary_hits.tsv。"
            "\n\n| 性状 | 有效 N | 可用正式设置 | 06N 状态 | 区间 | 窗口 | 候选 | 交付状态 |\n"
            "|---|---:|---:|---|---:|---:|---:|---|\n"+
            "\n".join(f"| {r['Trait_ID']} | {r['N']} | {r['Formal_Available']} | {r['Exploratory_Status']} | "
                      f"{r['Consensus_Regions']} | {r['Windows']} | {r['Candidates']} | {r['Coverage_Status']} |"
                      for r in d.trait_rows)+"\n\n"+"\n".join("- "+n for n in notes))


def source_methods(d):
    """追溯 03E 的源报告。早期未登记的 03A 报告在 07I 明示来源，不伪造历史哈希。"""
    task=d.task
    refs={}
    notes=[]
    for code,alias in (("03A","calls_table"),("03C","decision_table"),("03D","site_table")):
        folder=task.read("03E",alias).parent
        rows=manifest(folder,folder.parent.name)
        if not folder.name.startswith(code+"_"):
            raise ValueError("03E 的来源错误 "+code)
        path=folder/"report.md"
        if "report" in rows:
            item=rows["report"]
            if required_file(task.root,item["Path"])!=path or content(path)!=item["Content_ID"]:
                raise ValueError(code+" 交付报告不一致")
        elif not path.is_file():
            notes.append(code+" NOT_RECORDED")
            continue
        else:
            path=required_file(folder,"report.md")
            notes.append(f"{folder.name} 源报告未在旧清单中登记。本次引用时单列，原始身份未经历史摘要验证。")
            refs["legacy_"+code+"_report"]=path
        task.track(path)
        d.settings[code]=embedded(path)
    return notes,refs


def methods(d):
    m,s=d.info,d.settings
    notes,refs=source_methods(d)
    dp=s.get("03A",{}).get("calls",{})
    sites=s.get("03D",{})
    qc=f"DP ≥ {dp.get('min_dp','NOT_RECORDED')}, GQ ≥ {dp.get('min_gq','NOT_RECORDED')}"
    qc+=f", MAF ≥ {sites.get('min_maf','NOT_RECORDED')}, missing ≤ {sites.get('max_missing','NOT_RECORDED')}"
    params=s["07I"]
    breed=params["breeding"]
    group=params["population"]["min_group_samples"]
    model_names=", ".join(dict.fromkeys(r["Step"]+" "+MODELS[r["Step"]] for r in d.models))
    model_status=summary(Counter(r["Status"] for r in d.models))
    snp=d.plan[d.traits[0]]
    alpha=d.rules["alpha"]
    refs_text=", ".join(f"{k} {v}" for k,v in m.items() if k.startswith("Source_"))
    cohort=(", ".join(d.traits))
    role=m["Role"]
    bk=s["07B"]
    h=s["07H"]
    a,c,e,f=(s[step] for step in ("07A","07C","07E","07F"))
    size=f"{d.n:,} / {d.m:,}"
    n1=sum(r["Evidence_Tier"]=="Tier 1" for r in d.regions)
    n2=sum(r["Evidence_Tier"]=="Tier 2" for r in d.regions)
    windows=summary(Counter(r["Status"] for r in d.fine))
    available=summary(Counter(r["Haplotype_Test_Status"] for r in d.candidates))
    growth=summary(Counter(r["Direction"] for r in d.trait_rows))
    branch="ENABLED" if "06P" in s else "DISABLED"
    epi=summary(Counter(r["Status"] for r in d.interactions)) if "06O" in s else "DISABLED"
    independent=summary(Counter(r["Independent_Validation_Status"] for r in d.candidates))
    extra=" ".join(notes)
    legacy=(", ".join(x.split("_")[1] for x in refs) or "none")
    pilaf="RicePilaf" if m["Mode"]=="4D" else "RicePilaf DISABLED"
    aux=", ".join(f"{step} "+("ENABLED" if step in s else "DISABLED") for step in ("06E","06F","06G","06J"))
    sections=[f"""# Rice GWAS · {m['Study']} · 07I

**{banner(d)}**

{coverage_text(d)}

{role} · {cohort}

{refs_text}

## 中文方法

### 研究范围与质控

本报告仅涵盖上列性状。材料按编号对齐，面板保留 {d.n:,} 份材料和 {d.m:,} 个 SNP。源批次质控门槛为 {qc}。{extra} 每个性状的有效人数与单位见 S1。未将缺失表型计入有效观测。

### 关联与定位

主检验使用 GEMMA、sXX 亲缘矩阵和 {d.rules['pcs']} 个主成分。按 ALT 报告效应。α = {alpha}，性状内和研究级阈值分别为 {snp['Trait_Threshold']} 和 {snp['Study_Threshold']}，研究分母包含同一用途计划的 {snp['Family_N']} 个性状。参与的发现模型为 {model_names}。模型与性状组合的状态为 {model_status}。

07B 按每侧 {bk['seed_bp']} bp 和合并间距 {bk['merge_gap_bp']} bp 构建种子区间。BPEA 状态为 {branch}。正式设置共 {m['Formal_Settings']} 项。单独登记探索层 06N BLUPmrMLM（最终 LOD ≥ 3），不参与建区、选代表、计票和逐一移除。模型可用状态与零命中分开。同 K 对照、条件分析、LOCO、分组与 PC 复核不加票，后四项启用情况依次为 {aux}。REMMAX 状态为 {epi}，严格互作与仅 BH 命中分列。

正式设置每区各取一个主峰。先按全体实测 LD 完整性和候选局部证据选代表，直接支持取 r² ≥ {bk['direct_r2']}。单位点提示先取 P < 1/M，A1、A2 再分别取 P < α/M、P < α/M_eff。FarmCPU 要求 P < α/M，BLINK 和 MLMM 用各自实际面板的严格线，MLMM 还须入选。质控通过后，至少一个直接 A1 与正式多位点 B 共同支持，或三个及以上直接 A1 一致，列 Tier 1。其余具有区域 A1，或直接 A2 和 B 共同支持的区间列 Tier 2。共 {n1} 个 Tier 1 和 {n2} 个 Tier 2。等级为验证优先顺序，不表示已校准的错误发现率。

07H 固定区间和代表，将直接 r² 提高到 {h['strict_r2']}，另用有表型子集及逐一移除正式设置复核。严格 LD 有 {m['Strict_Tested']} 个区间可比，其中 {m['Strict_Changed']} 个变级。子集有 {m['Observed_Tested']} 个可比，其中 {m['Observed_Changed']} 个变级。逐一移除以 Changed 为 0 或 1 的记录计分母，包括已核实本区无命中的行。没有可比证据不作稳定结论。同位点独有必须在全部正式对照可比且均未命中时确认，区域重叠与直接 LD 分列。详见 supplementary_hits.tsv。

MAGMA 按链方向扩展基因上游 {a['upstream_bp']} bp 和下游 {a['downstream_bp']} bp。在有效表型与主检验匹配的样本中使用 SuSiE-inf，L = {c['effects']}，可信集覆盖目标 {c['coverage']}。窗口状态为 {windows}。仅使用符合收敛标准的窗口。共享物理区间不证明统计共定位。

### 候选与检验范围

按 {m['Mode']} 计分，使用精细定位、MAGMA 和 SnpEff 功能变异关联证据。外部证据为 {pilaf}。以内部切口净距选主窗。功能变异的关联来源为 {e['source_model']}，每区间最多取 {e['top_n']} 个合格非转座子基因，允许少选或零入选。校正分母使用实际候选行，多位点附表不增加检验数。07F 先在 03C 保留材料中检查位点，缺失与杂合上限分别为 {f['site_max_missing']} 和 {f['site_max_het']}。Q+K 主检验使用完整纯合且达到人数门槛的单倍型，原始深度另作诊断。主检验状态为 {available}。

07G 从原始主检验 P 计算性状内、批次和计划级 BH。性状内只计可估计项，批次及计划分母保留不可估计项。未覆盖全计划时计划分母与最终 q 为 NA。零候选性状参与覆盖统计。同一群体筛选后复检存在选择偏倚。已知基因重叠、统计筛选和独立验证分列。独立验证记录为 {independent}。

### 亚群与材料

分组来源为 {d.group_source}。逐位点比较所有有效分型数均达到 {group} 的组对。使用 ALT 频率和等权 Wright 分化描述量 (p₁−p₂)²/[(p₁+p₂)(2−p₁−p₂)]，分母为零时记 NA。育种方向为 {growth}。按主检验区间最小 P 选择最多 {breed['max_loci']} 个 Tier 1/2 代表位点，同染色体间距至少 {breed['min_distance_bp']} bp。每个位点至少 {breed['min_samples']} 个有效观测，每材料分型覆盖比例至少 {breed['min_call_rate']}。优先材料每性状最多 {breed['top_n']} 份。计分等位基因的纯合子计 1 分，杂合子计 0.5 分，缺失位点按已测比例折算。按舍入分数、有效位点数、目标方向表型和材料编号依次排序。未知方向不排名、不计入综合分。固定位点后的五折复核只评价方向和斜率，保留负 R²。全样本参与了位点筛选，结果不能解释为独立育种预测精度。

## English methods

### Scope and discovery

This delivery covers {m['Delivery_Coverage']} traits in batch {m['Batch_ID']} ({m['Delivery_Scope']}). The 07G correction covers {m['Correction_Coverage']}, with M_Planned = {m['M_Planned']}. The accession and SNP counts were {size}, respectively. Recorded filters were {qc}. Legacy reports without a historical digest are listed separately ({legacy}). Trait-specific sample counts are listed in S1. GEMMA used an sXX relationship matrix and {d.rules['pcs']} PCs. Effects refer to ALT. The per-trait and study thresholds were {snp['Trait_Threshold']} and {snp['Study_Threshold']} at α = {alpha}. The model set comprised {model_names}. Model statuses were {model_status}.

Fusion rule {m["Fusion_Rule"]} distinguishes {m["Formal_Settings"]} formal settings from exploratory 06N BLUPmrMLM (verified final LOD ≥ 3). The latter does not define regions, nominate leads, vote or enter omission tests. {m["Available_Formal_Trait_Models"]} of {m["Formal_Trait_Models"]} formal trait-setting combinations were available. Seed regions extended {bk['seed_bp']} bp on each side with a merge gap of {bk['merge_gap_bp']} bp. BPEA was {branch}. A1 and A2 require single-marker P < 1/M followed by P < α/M and P < α/M_eff, respectively. FarmCPU uses P < α/M. BLINK and MLMM use their panel-specific cutoffs, with selection required for MLMM. Representatives were chosen by LD completeness and local support. At r² ≥ {bk['direct_r2']}, Tier 1 requires directly linked A1 plus a formal multilocus lead or at least three directly linked A1 settings. Tier 2 retains regional A1 or joint direct A2 and multilocus support. These tiers express research priority without calibrated false discovery rates.

07H retained the original coordinates. Raising the cutoff to {h['strict_r2']} changed {m['Strict_Changed']} of {m['Strict_Tested']} comparable grades. Restricting LD to phenotyped accessions changed {m['Observed_Changed']} of {m['Observed_Tested']}. Omission of {m['LOO_Settings']} formal settings changed {m['LOO_Changed']} of {m['LOO_Tested']} comparable records, including {m['LOO_With_Hit']} comparisons removing an actual regional hit. Non-estimable comparisons carry NA. The supplement retains {m['Supplementary_Rows']} multilocus records. Exact-site uniqueness requires complete evaluability. Panel limitations and regional LD support remain separate. Conditional, LOCO, subgroup and PC checks were {aux}, respectively. REMMAX status was {epi}. Bonferroni and BH-only interactions are distinct.

### Gene evidence and interpretation

MAGMA extended genes by {a['upstream_bp']} bp upstream and {a['downstream_bp']} bp downstream. Matched SuSiE-inf used L = {c['effects']} and credible-set coverage {c['coverage']}. Only eligible converged windows supported scoring. Candidate scoring used {m['Mode']} evidence (fine mapping, MAGMA, SnpEff, {pilaf}), with window selection by geometric clearance and variant associations from {e['source_model']}. Haplotype site filters capped missingness and heterozygosity at {f['site_max_missing']} and {f['site_max_het']}. Common complete homozygous haplotypes entered the Q+K test. Depth was audited separately.

07G used the original haplotype P values. There were {m['M_Batch']} selected rows in this batch, with a maximum of {e['top_n']} per region. Regions may have fewer eligible genes or none. Supplementary hits do not enter these denominators. The per-trait denominator counts estimable contrasts. Batch and plan denominators retain non-estimable rows. Incomplete plans have no final plan q. Re-testing after selection in the discovery panel may introduce selection bias. Independent validation status was {independent}. Physical overlap alone cannot demonstrate colocalization.

### Population comparisons

All group pairs with at least {group} observed calls each were compared using ALT frequencies and an equally weighted Wright differentiation statistic. Scores used up to {breed['max_loci']} representatives separated by at least {breed['min_distance_bp']} bp within a chromosome and required call coverage of {breed['min_call_rate']}. Only declared high or low directions entered rankings. Up to {breed['top_n']} accessions were ranked by rounded score, observed locus count, phenotype in the target direction and accession ID. Five-fold checks re-estimated direction and slope on training folds while retaining markers selected on the full panel. Negative R² values were retained. Independent breeding accuracy remains untested.
"""]

    sections.append("## 软件与来源 / Software provenance\n")
    sections.append(f"07I · Python {sys.version.split()[0]} · "+ " · ".join(
        f"{p} {version(p)}" for p in ("numpy","scipy","matplotlib","openpyxl"))+"\n")
    sections.append("以下摘录来自实际源报告。缺少记录的工具版本保留 NOT_RECORDED。未启用的可选步骤标为 DISABLED。\n")
    for code in [*STEPS,"07A","07B","07C","07D","07E","07F","07G","07H"]:
        if code not in d.task.tables:
            sections.append(f"- {code} DISABLED")
            continue
        path=d.task.read(code,"report")
        note=next((line for line in path.read_text().splitlines()[1:] if line.strip() and not line.startswith("#")),"")
        versions=re.findall(r"(?:GEMMA|rMVP|EMMAX|MAGMA|SnpEff|GAPIT|mrMLM|LDBlockShow|SuSiE-inf|BPEA) v?[0-9]+(?:\.[0-9]+)*[a-z]?",note)
        sections.append(f"- {path.parent.name} · "+(", ".join(versions) if versions else "NOT_RECORDED"))
    sections.append("\n## 实际参数 / Recorded settings\n\n~~~json\n"+json.dumps(
        d.settings,ensure_ascii=False,indent=2,sort_keys=True)+"\n~~~")
    with (d.out/"Methods_CN_EN.md").open("x") as f:
        print("\n".join(sections),file=f)
    return refs



def observations(d):
    out=["Tier 表示验证优先级，不能直接解释为错误发现率。模型一致性来自同一发现群体。"]
    if d.info["M_Planned"]==NA:
        out.append("07G 的计划尚未齐全。最终计划级分母和 q 值均为 NA。")
    if d.info["Delivery_Scope"]=="BATCH_SUBSET":
        out.append("图件、附表和共享区间仅覆盖当前批次。跨批校正覆盖数在页首单列。")
    zero=[r["Trait_ID"] for r in d.trait_rows if r["Coverage_Status"]=="ZERO_CANDIDATES"]
    if zero:
        out.append("已分析且零候选的性状为 "+"、".join(zero)+"。这些性状已计入覆盖。")
    for role,items,field,ok in [
        ("正式设置",d.models,"Status",{"OK"}),("探索设置",d.exploration,"Status",{"OK"}),("互作模型",d.interactions,"Status",{"OK"}),
        ("精细定位",d.fine,"Status",{"CONVERGED"}),("单倍型主检验",d.candidates,"Haplotype_Test_Status",{"OK"}),
        ("成对条件复核",d.pairs,"Status",{"OK"}),("五折复核",d.checks,"CV5_Status",{"OK"}),
        ("功能证据窗口",d.window_qc,"Status",{"SCORED","DISABLED_3D"})]:
        note=Counter(r[field] for r in items if r[field] not in ok)
        if note:
            out.append(f"{role}共 {len(items)} 条，其中 {summary(note)}。")
    if d.warnings:
        out.append("SnpEff 后果记录中的警告为 "+summary(d.warnings)+"。")
    unknown=[r["Trait_ID"] for r in d.trait_rows if r["Direction"]=="unknown"]
    if unknown:
        out.append(f"{len(unknown)} 个性状的育种方向未知，不进入优异材料榜或综合分。")
    if not d.frequency:
        out.append("未得到合格的亚群比较。请查看 Groups 和 Group_Calls 的实际人数。")
    if not d.shared:
        out.append("当前批次内没有可比较的跨性状 Tier 1/2 物理重叠。")
    else:
        out.append("共享区间图与附表 S4 仅比较实际重叠的性状和同一 SNP。物理重叠不能证明共定位。")
    out.append("候选来自发现群体内筛选后复检。已知基因重叠、共享区间和本批五折结果均不能替代独立验证。")
    return out
