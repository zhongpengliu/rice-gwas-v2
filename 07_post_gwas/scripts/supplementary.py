"""07B 多位点附表。先在同一变异键上比较，再用已冻结的区间附注 LD。"""
from collections import Counter

from common.files import records, unique
from common.post import FORMAL, B_MODELS, EXPLORATORY
from region_logic import r2

SITE_LIMITS = {"MISSING", "MAF", "MONOMORPHIC", "COLLINEAR", "MODEL_COLLINEAR",
               "INVALID_STAT", "UNDERFLOW", "INTERNAL_FLOOR"}
UNAVAILABLE = {"TOO_FEW_OBSERVATIONS", "DEPENDENT_COVARIATES", "CONSTANT_OR_CONFOUNDED",
               "TOO_FEW_MARKERS", "NO_VALID_MARKER", "NO_VALID_TEST", "NO_VARIABLE_MARKERS",
               "NOT_CONVERGED", "UNVERIFIED"}
LIMIT = {**dict.fromkeys(SITE_LIMITS, "QC_LIMITED"),
         **dict.fromkeys(UNAVAILABLE | {"DISABLED"}, "MODEL_UNAVAILABLE"),
         "NOT_IN_PANEL": "PANEL_LIMITED"}
UNIQUE = {"SHARED": 0, "UNIQUE_CONFIRMED": 1, "PANEL_LIMITED": "NA",
          "QC_LIMITED": "NA", "MODEL_UNAVAILABLE": "NA", "MIXED_LIMITATION": "NA"}

COLUMNS = (
    "Trait_ID Step Variant_ID Model Layer CHR POS REF ALT Effect_Allele N Beta P LOD Selected "
    "Threshold Pass_P_HD Pass_P_Full GT_QC Minor_Hom Missing Minor_Hom_Pheno Missing_Pheno "
    "Expected_N Comparable_N Other_Hit_N Other_Hit_Models Limitation_Reasons Unique_Hit Comparison_Status "
    "Region_ID Evidence_Tier QC_Flag Other_Regional_Models Partner_N LD_Comparable_N "
    "Direct_LD_Models LD_Status Partner_Details"
).split()


def compare(source, states):
    """states 为各正式设置在这一 SNP 的实际结果。未启用也保留在分母中。"""
    if source not in B_MODELS + EXPLORATORY or set(states) != set(FORMAL):
        raise ValueError("多位点来源或正式模型清单不完整")
    expected = [s for s in FORMAL if s != source]
    shared, reasons, kinds = [], [], set()
    for step in expected:
        state = states[step]
        if state == "HIT":
            shared.append(step)
        elif state != "TESTED_NEGATIVE":
            if state not in LIMIT:
                raise ValueError(f"{step} 未知的同位点状态 {state}")
            reasons.append(f"{step}={state}")
            kinds.add(LIMIT[state])
    if shared:
        status = "SHARED"
    elif not reasons:
        status = "UNIQUE_CONFIRMED"
    else:
        status = next(iter(kinds)) if len(kinds) == 1 else "MIXED_LIMITATION"
    n = len(expected)
    return [n, n-len(reasons), len(shared), ",".join(shared) or "NA",
            ",".join(reasons) or "NA", UNIQUE[status], status]


def native_hits(d, step, trait):
    """原生汇总表只作逐键核对。06M hits.tsv 含等于全量线的记录，分级仍严格小于。"""
    path = d.task.read(step, "hits", "hits.tsv")
    def selected():
        for r in records(path):
            if r["Trait_ID"] not in d.traits:
                raise ValueError(f"{step} 命中表存在计划外性状")
            if r["Trait_ID"] == trait:
                yield r
    return unique(selected(), "Variant_ID")


def check_layers(reports, trait, steps):
    """逐性状核对层次，避免 06N 漏交或混入正式模型分母。"""
    expected = Counter((s, "MODEL" if s in FORMAL else "EXPLORATORY") for s in steps)
    actual = Counter((r[2], r[1]) for r in reports
                     if r[0] == trait and r[1] in ("MODEL", "EXPLORATORY"))
    if actual != expected or any(n != 1 for n in actual.values()):
        raise ValueError(f"{trait} 模型汇总缺件、重复或层次错误")


def check_totals(trait, rows, reports, hit_column):
    """原生键已在读表时核过。交付前再核对各模型行数和六类状态，空表同样核对。"""
    by_step = Counter(r[1] for r in rows)
    for r in reports:
        if r[0]==trait and r[1] in ("MODEL","EXPLORATORY") and r[2] in B_MODELS + EXPLORATORY:
            if by_step.pop(r[2],0) != (int(r[hit_column]) if r[hit_column]!="NA" else 0):
                raise ValueError(f"{trait} {r[2]} 附表与命中数不符")
    status = COLUMNS.index("Comparison_Status")
    flag = COLUMNS.index("Unique_Hit")
    if by_step or any(len(r)!=len(COLUMNS) or r[0]!=trait or r[status] not in UNIQUE
                      or UNIQUE[r[status]]!=r[flag] for r in rows):
        raise ValueError(f"{trait} 附表来源、列数或独有状态不符")


def partners(h, q, calls, cutoff):
    """区域证据只查同区其他正式模型的合格位点；记录实际比较范围及共同实测数。"""
    if q is None:
        return ["NA", "NA", "NA", "NA", 0, 0, "NA", "NO_REGION", "NA"]
    others = [p for p in q["hits"] if p["step"] != h["step"] and p["qc"] == "PASS"]
    models, linked, detail = set(), set(), []
    valid = 0
    for p in sorted(others, key=lambda x: (x["step"], x["pos"], x["key"])):
        models.add(p["step"])
        n, ld = r2(calls[h["key"]], calls[p["key"]])
        if ld is not None:
            valid += 1
            if ld >= cutoff:
                linked.add(p["step"])
        detail.append(f"{p['step']}@{p['key']}@{n}@{ld if ld is not None else 'NA'}")
    if not others:
        status = "NO_OTHER_REGIONAL_HIT"
    elif not valid:
        status = "NO_COMPARABLE_PAIR"
    elif linked:
        status = "DIRECT_SUPPORT"
    elif valid < len(others):
        status = "PARTIAL_LD"
    else:
        status = "BELOW_THRESHOLD"
    return [q["id"], q["tier"], q["qc_flag"], ",".join(sorted(models)) or "NA",
            len(others), valid, ",".join(sorted(linked)) or "NA", status, ";".join(detail) or "NA"]


def rows(trait, hits, exploratory, regions, calls, cutoff):
    """每条原生命中一行，包含分型受限和区间外命中。不写回任何正式证据。"""
    queries = [h for h in hits if h["step"] in B_MODELS] + exploratory
    seen = set()
    for h in sorted(queries, key=lambda x: (x["step"], int(x["c"]), x["pos"], x["key"])):
        s, k = h["step"], h["key"]
        if (s, k) in seen:
            raise ValueError(f"{trait} {s} 重复命中 {k}")
        seen.add((s, k))
        r = h["raw"]
        inside = [q for q in regions if q["c"] == h["c"] and q["start"] <= h["pos"] <= q["end"]]
        if len(inside) > 1:
            raise ValueError(f"{trait} 正式区间重叠 {k}")
        region = partners(h, inside[0] if inside else None, calls, cutoff)
        layer = "MODEL" if s in B_MODELS else "EXPLORATORY"
        comparison = h["comparison"]
        expected, comparable, matched = comparison[:3]
        if not (0 <= matched <= comparable <= expected and comparison[-2] == UNIQUE[comparison[-1]]):
            raise ValueError(f"{trait} {s} 同位点比较不闭合 {k}")
        yield [trait, s, k, r["Model"], layer, r["CHR"], r["POS"], r["REF"], r["ALT"],
               r["ALT"], r["N"], r["Beta"], r["P"], r.get("LOD", "NA"), r.get("Selected", "NA"),
               h["threshold"], r.get("Pass_P_HD", "NA"), h["pass_full"], h["qc"], *h["gt"],
               *comparison, *region]
