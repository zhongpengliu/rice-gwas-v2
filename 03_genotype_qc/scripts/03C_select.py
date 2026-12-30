"""03C 只从已验收的 03B 选择材料。没有基因型文件读写。
单步运行  snakemake qc_select
结果见 03C_新版本/decisions.tsv、keep.txt 和 report.md。
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import csv
import gzip
import re
import sys
import json

import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent)]
from importlib import import_module
calls = import_module("03A_calls")
samples = import_module("03B_samples")
import policy
from common.files import arguments, fresh, finish, location, manifest, receive, records, save, unique, valid
from common.inputs import sample_id
from common.paths import distinct_files, required_file
from common.settings import embedded, text

DEFAULT = policy.DEFAULT
REASONS = {
    "WARN": {"ALL_MISSING","CORE_WARNING","NO_LOW_CALLS","NO_DIAGNOSTIC_CALLS",
             "NO_GROUP","SMALL_GROUP","FEW_CALLS"},
    "REVIEW": {"SHARED_MISSING","CHR_MISSING","CHR_NO_CALLS","GROUP_HET","LOW_BACKGROUND_HET",
               "LIMITED_IDENTITY","SIMILAR_PRIORITY","SIMILAR_REVIEW"},
    "HOLD": {"CORE_MISSING","CORE_HET","CHR_NO_CALLS","NO_CORE_CALLS","NO_COMPARABLE"}
}
FIELDS = ("Sample_ID VCF_Order Subspecies Core_Missing Core_Het Low_Background_Het "
          "High_Quality_Called Shared_Missing QC_Recommendation QC_Reason Similarity_Group "
          "Representative_ID Decision Decision_Reason Decision_Source").split()


def parameters(path):
    return policy.selection_rules(policy.parameters(path, "03C"))


def previous(root, panel, step, table):
    folder = table.parent
    version = folder.name.removeprefix(step+"_")
    if table != location(root,"panels",panel,step,version)/"inputs.tsv":
        raise ValueError(f"面板或上游步骤不匹配 {table}")
    return version


def source_files(root, panel, version):
    """仅查 03B 的十项小文件，包括 03A 的登记表。03C 不读 BCF 或原始 VCF。"""
    b = location(root,"panels",panel,"03B",version)
    table = required_file(b,"inputs.tsv")
    reg = manifest(b,panel)
    paths = {key:required_file(root,r["Path"]) for key,r in reg.items()}
    original = calls.source_identity([table,*paths.values()])
    upstream = {}
    for step,key in (("02B","panel_table"),("03A","calls_table")):
        previous(root,panel,step,paths[key])
        upstream[step] = manifest(paths[key].parent,panel)
    ref = paths["reference_table"]
    if ref != location(root,"references",ref.parent.parent.name,"02A",ref.parent.name[4:])/"inputs.tsv":
        raise ValueError("参考交接表路径不符")
    p,a = paths["panel_table"].parent,paths["calls_table"].parent
    expected = dict(panel_table=p/"inputs.tsv", samples=p/"samples.tsv", chromosomes=p/"chromosomes.tsv",
                    reference_table=ref, calls_table=a/"inputs.tsv", calls=a/"calls.tsv",
                    sample_qc=b/"samples.tsv", pairs=b/"pairs.tsv.gz", review=b/"review.tsv", report=b/"report.md")
    if paths!=expected:
        raise ValueError("03B 交接路径或文件项目不符")
    for step,items in upstream.items():
        for k in (["samples","chromosomes","reference_table"] if step=="02B" else
                  ["panel_table","samples","chromosomes","reference_table","calls"]):
            if any(items[k][s]!=reg[k][s] for s in ("Path","Bytes","Content_ID")):
                raise ValueError(f"03B 与 {step} 来源不一致 {k}")
    distinct_files(paths)
    if receive(root,b,panel)!=paths:
        raise ValueError("03B 交接文件已改变")
    paths["sample_table"] = table
    return paths, original


def check_samples(files):
    meta = unique(records(files["samples"]),"Sample_ID")
    typed = [r for r in meta.values() if r["VCF_Order"]]
    rows = unique(records(files["sample_qc"]),"Sample_ID")
    if not typed or list(rows)!=[sample_id(r["Sample_ID"]) for r in typed]:
        raise ValueError("03B 样本 ID 与 02B 顺序不符")
    for n,(r,m) in enumerate(zip(rows.values(),typed,strict=True),1):
        if r["VCF_Order"]!=str(n) or any(r[k]!=v for k,v in m.items()):
            raise ValueError(f"03B 与 02B 元数据不符 {r['Sample_ID']}")
        for key in ("Core","Shared","Low"):
            sites,called,het,miss = (int(r[key+"_"+s]) for s in ("Sites","Called","Het_N","Missing_N"))
            label = "Low_Background_Het" if key=="Low" else key+"_Het"
            if not (0<=het<=called<=sites and called+miss==sites and
                    r[key+"_Missing"]==samples.ratio(miss,sites) and r[label]==samples.ratio(het,called)):
                raise ValueError(f"03B 计数或分母错误 {key} {r['Sample_ID']}")
        if not 0<=int(r["High_Quality_Called"])<=int(r["Core_Called"]):
            raise ValueError("高质量分型数量错误")
    return rows


def read_reviews(files, rows):
    issues = defaultdict(list)
    pairs = {}
    with files["review"].open(encoding="utf-8-sig",newline="") as f:
        reader = csv.reader(f,delimiter="\t",strict=True)
        if next(reader,None)!="Type Sample_ID Partner_ID Chrom Level Reason Detail".split():
            raise ValueError("03B 复核表头不符")
        for kind,i,j,chrom,level,code,detail in reader:
            if i not in rows or not detail:
                raise ValueError(f"复核证据或材料未知 {i}")
            if kind=="SAMPLE" and not j and code in REASONS.get(level,set()):
                issues[i].append((code,level,chrom))
            elif (kind=="PAIR" and j in rows and code=="SIMILAR" and not chrom and
                  level in ("PRIORITY","REVIEW") and (i,j) not in pairs):
                pairs[i,j]=(level,detail)
            else:
                raise ValueError(f"未知或重复复核记录 {i} {j} {code}")
    for i,r in rows.items():
        flags = issues[i]
        level = max((v for _,v,_ in flags),key=samples.LEVELS.index,default="PASS")
        codes = ",".join(dict.fromkeys(k for k,_,_ in flags))
        if (len(flags)!=len(set(flags)) or r["Recommendation"]!=level or r["Reason"]!=codes or
            (int(r["Comparable_N"])==0)!=("NO_COMPARABLE" in codes.split(","))):
            raise ValueError(f"03B 的建议与原因不符 {i}")
    return pairs


def pair_graph(files, rows, cfg):
    """顺序检查每一个无序配对，只保存复核边。全范围均达标的边才参与选代表。"""
    flagged = read_reviews(files,rows)
    profile = embedded(files["report"])
    if profile["population_type"]!="selfing_diploid":
        raise ValueError("仅支持自交二倍体")
    # v2.3.1 将各范围有标记的染色体数保存在交接报告内。
    line, = [s for s in files["report"].read_text().splitlines() if s.startswith("有标记的染色体数")]
    coverage = {k:int(v) for k,v in re.findall(r"(LD|Core|Shared) (\d+)",line)}
    required = cfg["similarity"]["required_scopes"]
    labels = ("INSUFFICIENT","OK","REVIEW","PRIORITY")
    active = defaultdict(set)
    neighbors = defaultdict(list)
    comparable = Counter()
    totals = {}
    levels = Counter()
    columns = [scope+"_"+name for scope in samples.SCOPES
               for name in ("Sites","Both","Different","Chrom","Concordance","Evidence")]
    with gzip.open(files["pairs"],"rt",encoding="utf8",newline="") as f:
        reader = csv.reader(f,delimiter="\t",strict=True)
        if next(reader,None)!=["Sample_A","Sample_B",*columns,"Status"]:
            raise ValueError("03B 配对表头异常")
        for (i,j),r in zip(combinations(rows,2),reader,strict=True):
            if len(r)!=len(columns)+3 or r[:2]!=[i,j]:
                raise ValueError(f"配对缺失、重复或顺序错误，预期 {i} {j}")
            codes = {}
            for n,scope in enumerate(samples.SCOPES):
                col = 2+6*n
                size,both,diff,nchr = map(int,r[col:col+4])
                if (size!=totals.setdefault(scope,size) or (size>0)!=(coverage[scope]>0) or
                        (both>0)!=(nchr>0) or nchr>both):
                    raise ValueError(f"位点或覆盖数量错误 {i} {j} {scope}")
                code = samples.evidence(both,diff,nchr,size,coverage[scope],profile["identity"])
                score = "NA" if code=="INSUFFICIENT" else samples.ratio(both-diff,both)
                if r[col+4:col+6]!=[score,code]:
                    raise ValueError(f"一致率或证据分级不符 {i} {j} {scope}")
                codes[scope] = code
            status = max(codes.values(),key=labels.index)
            levels[status]+=1
            if status!=r[-1]:
                raise ValueError(f"配对总分级不符 {i} {j}")
            if status!="INSUFFICIENT":
                comparable[i]+=1
                comparable[j]+=1
            if status in ("PRIORITY","REVIEW"):
                detail = " ".join(f"{k}={codes[k]}({r[6+6*t]},n={r[3+6*t]})"
                                  for t,k in enumerate(samples.SCOPES))
                if flagged.pop((i,j),None)!=(status,detail):
                    raise ValueError(f"复核表缺少配对或与原始证据不符 {i} {j}")
                neighbors[i].append((status,j))
                neighbors[j].append((status,i))
                if all(codes[k]==cfg["similarity"]["required_evidence"] for k in required):
                    active[i].add(j)
                    active[j].add(i)
    if flagged:
        raise ValueError("复核表中存在无来源的配对")
    groups = [{"Sample_ID":i} for i in rows]
    samples.priority_groups(groups,[neighbors[i] for i in rows])
    for rec in groups:
        i = rec["Sample_ID"]
        r = rows[i]
        checks = {kind for kind,_ in neighbors[i]}
        if (int(r["Comparable_N"])!=comparable[i] or int(r["Similar_N"])!=len(neighbors[i]) or
                r["Priority_Group"]!=rec["Priority_Group"] or
                any((k in checks)!=("SIMILAR_"+k in r["Reason"].split(",")) for k in ("PRIORITY","REVIEW")) or
                any(totals and int(r[k+"_Sites"])!=totals[k] for k in ("Core","Shared"))):
            raise ValueError(f"配对与样本统计不符 {i}")
    return active,levels


def manual_choices(path, rows, cfg):
    if not path:
        return {}
    if not cfg["manual"]["allow_evidence"]:
        raise ValueError("当前策略禁止人工证据")
    entries = unique(records(path),"Sample_ID")
    if not entries:
        raise ValueError("未提供证据记录，请省略 --evidence")
    for i,r in entries.items():
        if (i not in rows or list(r)!=["Sample_ID","Decision","Reason"] or
                r["Decision"] not in ("KEEP","HOLD","EXCLUDE") or not text(r["Reason"])):
            raise ValueError(f"人工证据编号、表头、决定或理由错误 {i}")
        if rows[i]["Recommendation"]=="HOLD" and r["Decision"]=="KEEP":
            raise ValueError(f"不能绕过 03B 的质量暂缓 {i}")
    return entries


def rank(row, order):
    """用原始整数分数比较，缺少分母的一项排在有证据的材料之后。"""
    scores = {"Sample_ID":row["Sample_ID"],"High_Quality_Called":int(row["High_Quality_Called"])}
    for label,num,den in [("Core_Missing","Core_Missing_N","Core_Sites"),
                          ("Shared_Missing","Shared_Missing_N","Shared_Sites"),
                          ("Low_Background_Het","Low_Het_N","Low_Called")]:
        scores[label] = Fraction(int(row[num]),int(row[den])) if int(row[den]) else None
    result = []
    for item in order:
        field,direction = next(iter(item.items()))
        value = scores[field]
        if direction=="desc" and value is not None:
            value = -value
        result.append((value is None,value))
    return result


def components(graph, candidates):
    """质量暂缓和已人工判定的材料不作桥接。按稳定的 ID 顺序遍历。"""
    todo = set(candidates)
    for i in sorted(candidates):
        if i not in todo or not graph.get(i):
            continue
        cluster,stack = set(),[i]
        while stack:
            member = stack.pop()
            if member in todo:
                todo.remove(member)
                cluster.add(member)
                stack.extend(graph[member] & todo)
        if len(cluster)>1:
            yield sorted(cluster)


def decide(rows, graph, cfg, manual):
    policy = cfg["quality"]
    decisions = {}
    eligible = set()
    for i,r in rows.items():
        rec = r["Recommendation"]
        if i in manual:
            action,reason,src = manual[i]["Decision"],manual[i]["Reason"],"MANUAL"
        elif (rec=="HOLD" or rec=="WARN" and policy["warning_action"]=="hold" or
              rec=="REVIEW" and policy["review_action"]=="hold"):
            action,reason,src = "HOLD","QC_"+rec,"AUTO"
        else:
            action,reason,src = "KEEP","QC_"+rec,"AUTO"
            eligible.add(i)
        decisions[i] = {**{k:r[k] for k in FIELDS[:8]}, "QC_Recommendation":rec,
                        "QC_Reason":r["Reason"],"Similarity_Group":r["Priority_Group"],
                        "Representative_ID":"","Decision":action,"Decision_Reason":reason,"Decision_Source":src}

    clusters = []
    for group in components(graph,eligible):
        if not all(j in graph[i] for i,j in combinations(group,2)):
            action = "HOLD" if cfg["similarity"]["incomplete_group_action"]=="hold" else "KEEP"
            for i in group:
                decisions[i].update(Decision=action,Decision_Reason="CHAIN_REVIEW")
            clusters.append((group,""))
            continue
        winner = min(group,key=lambda i:rank(rows[i],cfg["representative"]["ranking"]))
        for i in group:
            decisions[i].update(Representative_ID=winner,Decision="KEEP" if i==winner else "HOLD",
                                Decision_Reason="REPRESENTATIVE" if i==winner else "SIMILAR_ALTERNATE")
        clusters.append((group,winner))
    return decisions,clusters


def report(src, rows, decisions, cfg, clusters, levels):
    counts = Counter(r["Decision"] for r in decisions.values())
    actions = Counter(r["Decision_Reason"] for r in decisions.values() if r["Decision_Source"]=="AUTO")
    lines = [f"来源 03B_{src}，原始 {len(rows):,} 份。KEEP {counts['KEEP']:,}，HOLD {counts['HOLD']:,}，"
             f"EXCLUDE {counts['EXCLUDE']:,}。仅 KEEP 写入 keep.txt，保留 VCF 顺序。",
             f"\n已逐对核对 {sum(levels.values()):,} 对，证据不足 {levels['INSUFFICIENT']:,} 对。"
             "未修改分型。身份相似只是复核线索，非代表材料暂缓。",
             "\n| 亚群 | 全部 | KEEP | HOLD | EXCLUDE | 保留率 |",
             "|---|---:|---:|---:|---:|---:|"]
    groups = defaultdict(Counter)
    for d in decisions.values():
        groups[d["Subspecies"]][d["Decision"]]+=1
    for g,t in groups.items():
        size = sum(t.values())
        name = g.replace("|","\\|") or "未登记"
        lines.append(f"| {name} | {size} | {t['KEEP']} | {t['HOLD']} | {t['EXCLUDE']} | {t['KEEP']/size:.2%} |")
    lines += ["\n## 决策依据","\n"+"，".join(f"{k} {v}" for k,v in sorted(actions.items()))+
              f"，人工 {len(rows)-sum(actions.values())} 份。逐份查 decisions.tsv 的 QC_Reason 和 Decision_Reason。"]
    for reason,title in (("CORE_MISSING","核心高缺失"),("CORE_HET","核心高杂合"),
                         ("NO_COMPARABLE","无可靠比较对象"),("LOW_BACKGROUND_HET","低背景高杂合")):
        matches = [i for i,r in rows.items() if reason in r["Reason"].split(",")]
        lines.append(f"\n{title} {len(matches)} 份（原因可重叠）　"+("、".join(matches[:30]) or "无"))
    lines += ["\n## 相似材料","\n以下按配置范围逐对判断。只有完整相似组才按配置次序选择代表。"
              "未同时达标的优先组保留原复核标记。"]
    for group,winner in clusters:
        lines.append("\n- "+"、".join(group)+"　"+("代表 "+winner if winner else "不完全相似，需复核"))
    other = [i for i,r in decisions.items() if r["Similarity_Group"] and not r["Representative_ID"]]
    lines.append("\n原优先组中未自动归并的成员　"+("、".join(other) or "无"))
    q = sum(r["Recommendation"]!="HOLD" for r in rows.values())
    strict = sum(r["Decision"]=="KEEP" and "LOW_BACKGROUND_HET" not in r["QC_Reason"].split(",")
                 for r in decisions.values())
    lines += ["\n## 策略对照（只写一份正式名单）",
              f"\n只暂缓 03B 的 HOLD 时保留 {q} 份，本次保留 {counts['KEEP']} 份，"
              f"若再暂缓保留名单中低背景高杂合材料则剩 {strict} 份。",
              "\n## 实际配置","\n~~~yaml",yaml.safe_dump(cfg,sort_keys=False).rstrip(),"~~~"]
    return "\n".join(lines)


def run(root,panel_id,run,source,config=DEFAULT,evidence=None, reserved=None):
    target = location(root,"panels",panel_id,"03C",run)
    if reserved is None and target.exists():
        raise FileExistsError(f"输出已经存在，请使用新编号 {target}")
    cfg = parameters(config)
    files, original = source_files(root,panel_id,source)
    rows = check_samples(files)
    evidence_path = required_file(target.parent,evidence) if evidence else None
    if evidence_path:
        original.update(calls.source_identity([evidence_path]))
    manual = manual_choices(evidence_path,rows,cfg)
    graph,levels = pair_graph(files,rows,cfg)
    decisions,groups = decide(rows,graph,cfg,manual)
    kept = [i for i,d in decisions.items() if d["Decision"]=="KEEP"]
    if not kept:
        raise ValueError("没有可保留的材料。请检查 03B 证据与样本策略，未发布空名单")
    if calls.source_identity(original)!=original:
        raise ValueError("决策期间输入发生变化")
    out = fresh(target, reserved)
    save(out/"decisions.tsv",FIELDS,([d[k] for k in FIELDS] for d in decisions.values()))
    with (out/"keep.txt").open("x",encoding="utf8") as f:
        for i in kept:
            print(i,file=f)
    notes = report(source,rows,decisions,cfg,groups,levels)
    products = {k:files[k] for k in ("sample_table","sample_qc","review","pairs","calls_table")}
    if evidence_path:
        products["evidence"] = evidence_path
    products.update(source_report=files["report"],decisions=out/"decisions.tsv",keep=out/"keep.txt",
                    report=out/"report.md")
    finish(root,out,panel_id,notes,products)


if __name__=="__main__":
    parser = arguments(__doc__,"panel_id")
    parser.add_argument("--from",dest="source",type=valid,required=True,help="03B 的运行编号")
    parser.add_argument("--settings", dest="config", type=json.loads, default=policy.DEFAULT, help="Snakemake 传入本步参数")
    parser.add_argument("--evidence",help="面板内的相对路径，表头 Sample_ID、Decision、Reason")
    try:
        run(**vars(parser.parse_args()))
    except (OSError,ValueError,KeyError,TypeError,EOFError,csv.Error,yaml.YAMLError) as exc:
        sys.exit(f"03C 停止，{exc}")
