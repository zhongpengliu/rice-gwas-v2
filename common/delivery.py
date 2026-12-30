"""07I 只显示与当前 06A、07E、07F 三份交接完全一致的批次。"""
from .batches import DIRECT, read_batches, batch_sources
from .candidate_tables import index
from .files import records, unique
from .settings import embedded


def source_label(specs,runs):
    if not specs:
        return runs["06A"]
    matched=[x["batch_id"] for x in specs if all(x[k]==runs[k] for k in DIRECT)]
    if len(matched)!=1:
        raise ValueError("07G 没有唯一匹配本批 06A、07E、07F 的来源，请核对 source_runs 和 runs")
    return matched[0]


def coverage_scope(family,selected,current,traits):
    if not selected or not selected<=family or selected!=current or len(traits)!=len(set(traits)) or set(traits)!=current:
        raise ValueError("07I 交付性状与 06A 实际计划不一致，检查缺失、重复或错配 ID")
    return "FULL_STUDY_PLAN" if current==family else "BATCH_SUBSET"


def checked_batch(task,traits):
    """先核验每个来源和整份校正表，再仅取当前批。零候选仍按交接表定位来源。"""
    rules=embedded(task.read("07G","report","report.md"))
    specs=rules["source_runs"]
    runs={s:task.sources[alias].parent.name[4:] for s,alias in DIRECT.items()}
    label=source_label(specs,runs)
    batches=read_batches(task.root,task.study,specs or [dict(batch_id=label,**runs)],task)
    links=batch_sources(batches) if specs else {name:batches[0].paths[s] for s,name in DIRECT.items()}
    if set(task.tables["07G"])!=set(links)|{"report","corrected","coverage"}:
        raise ValueError("07G 交接来源缺项或混入其他批次")
    if any(task.read("07G",name)!=path for name,path in links.items()):
        raise ValueError("07G 批次交接与声明来源不同")
    batch=next(b for b in batches if b.label==label)
    for s,path in batch.paths.items():
        if s in task.parents and task.sources[task.parents[s]]!=path:
            raise ValueError("07I 与本批上游不符 "+s)
    if task.read("07H","consensus_table")!=task.sources["consensus_table"]:
        raise ValueError("07H 引用另一份 07B")
    table=unique(records(task.read("07G","coverage","trait_coverage.tsv")),"Trait_ID")
    rows=index(records(task.read("07G","corrected","candidates_corrected.tsv")))
    owners={t:b for b in batches for t in b.selected}
    covered=set().union(*(b.covered for b in batches))
    if table.keys()!=batch.family or rows.keys()!=set().union(*(b.tests.keys() for b in batches)):
        raise ValueError("07G 计划性状或候选键错配")
    from collections import Counter
    counts=Counter(k[0] for k in rows)
    valid=Counter(k[0] for k,r in rows.items() if r["QK_Net_Contrast_P"]!="NA")
    planned=str(len(rows)) if covered==batch.family else "NA"
    correction=f"{len(covered)}/{len(batch.family)}"
    for t,r in table.items():
        state=("COVERED" if counts[t] else "ZERO_CANDIDATES") if t in covered else (
            "HOLD" if t in owners else "MISSING_BATCH")
        if (r["Batch_ID"]!=(owners[t].label if t in owners else "NA") or r["Status"]!=state
                or r["Candidates"]!=(str(counts[t]) if t in covered else "NA")
                or r["M_Planned"]!=planned or r["Traits_Covered"]!=str(len(covered))
                or r["Traits_Planned"]!=str(len(batch.family))):
            raise ValueError("07G 的覆盖数、候选数或批次不一致 "+t)
    current={t for t,r in table.items() if r["Batch_ID"]==label and r["Status"] in ("COVERED","ZERO_CANDIDATES")}
    scope=coverage_scope(batch.family,batch.covered,current,traits)
    selected=[]
    for k,r in rows.items():
        b=owners[k[0]]
        expected={**b.candidates[k],**b.tests[k],"Batch_ID":b.label,
                  **{"Source_"+s:b.paths[s].parent.name[4:] for s in DIRECT},
                  "Correction_Coverage":correction,"M_Planned":planned,
                  "M_Trait":str(valid[k[0]]),"M_Batch":str(len(b.tests))}
        if any(r[field]!=v for field,v in expected.items()):
            raise ValueError(f"07G 与 07E/07F 的来源或内容不一致 {k}")
        for field in ("BH_Trait","BH_Batch","BH_Planned"):
            missing=(r["QK_Net_Contrast_P"]=="NA" or field=="BH_Planned" and planned=="NA")
            if (r[field]=="NA")!=missing or not missing and not 0<float(r[field])<=1:
                raise ValueError(f"07G 校正状态与检验不一致 {field} {k}")
        if b is batch:
            selected.append(r)
    return dict(Delivery_Scope=scope,Delivery_Coverage=f"{len(current)}/{len(batch.family)}",
                Batch_ID=label,Correction_Coverage=correction,M_Planned=planned,
                Mode=batch.mode,**{"Source_"+s:runs[s] for s in DIRECT}),selected,table


def check_figures(folder,registered,formats):
    """07I 图数取决于本批区间数。图件逐一登记，并与离线页链接对应。"""
    from html.parser import HTMLParser
    from urllib.parse import unquote
    class Images(HTMLParser):
        def handle_starttag(self,tag,attrs):
            link=dict(attrs).get({"a":"href","img":"src"}.get(tag),"")
            if link.startswith("figures/"):
                links.add(folder/unquote(link))
    links=set()
    html=Images()
    html.feed((folder/"index.html").read_text(encoding="utf-8"))
    html.close()
    saved={p for p in registered if folder/"figures" in p.parents}
    expected={p.with_suffix("."+ext) for ext in formats for p in saved}
    if not saved or saved!=links or saved!=expected:
        raise ValueError("07I 图件格式、交接清单与页面链接不一致")
