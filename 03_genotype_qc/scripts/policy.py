"""模块三的唯一参数入口。各步只看自己的部分，交接时保留原有报告格式。"""
import math
from pathlib import Path

from common.settings import check_fields, integer, load_yaml, positive

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parents[1] / "project.yaml"
SCOPES = ("LD", "Core", "Shared")
RANK = ("Core_Missing", "High_Quality_Called", "Shared_Missing", "Low_Background_Het", "Sample_ID")


def read_config(path):
    cfg = load_yaml(path)
    # 独立 Python 测试也可传入仅含质控规则的参数文件。
    return structure(cfg.get("genotype_qc", cfg))


def structure(cfg):
    table = lambda x: type(x) is dict
    check_fields(cfg, {
        "population_type": lambda x: x == "selfing_diploid",
        "calls": table, "core": table, "samples": table, "identity": table,
        "selection": table, "sites": table,
    }, "genotype_qc")
    if "population_type" in cfg["sites"]:
        raise ValueError("population_type 只在配置开头填写一次")
    return cfg


def section(cfg, step):
    if step == "03A":
        return {k: cfg[k] for k in ("population_type", "calls")}
    if step == "03B":
        return {k: cfg[k] for k in ("population_type", "calls", "core", "samples", "identity")}
    if step == "03C":
        return cfg["selection"]
    if step == "03D":
        return dict(population_type=cfg["population_type"], **cfg["sites"])
    return {}  # 03E 使用上游报告中记录的实际参数。


def parameters(source, step):
    # Snakemake 已传入该步参数时无需重新打开配置。Python 测试也可传入完整配置路径。
    if isinstance(source, dict):
        return dict(source)
    return section(read_config(source), step)


def project_sections(cfg, through="03E"):
    """预览和执行共用下方的参数校验。每步仅接收所需字段。"""
    structure(cfg)
    validators = {"03A": call_rules, "03B": sample_rules, "03C": selection_rules, "03D": site_rules}
    return {step: validate(section(cfg, step)) for step, validate in validators.items() if step <= through}


def call_rules(cfg):
    # 只校验本步使用的参数。03B 的三个段由 sample_rules 单独校验。
    for key in ("core", "samples", "identity"):
        cfg.pop(key, None)
    def cutoff(x):
        return integer(x) and x <= 2147483647

    check_fields(cfg, dict(population_type=lambda x: x == "selfing_diploid", calls=dict(
        min_dp=cutoff, min_gq=cutoff, missing_quality=lambda x: x == "mask",
        half_missing_gt=lambda x: x == "mask", filter_pass_only=lambda x: type(x) is bool,
        biallelic_snp_only=lambda x: x is True)), "genotype_qc.03A")
    return cfg


def sample_rules(cfg):
    # 03B 必须沿用 03A 的分型规则。
    call_rules(dict(cfg))

    def rate(x):
        return type(x) in (float, int) and 0 <= x <= 1

    check_fields(cfg, {
        "population_type": lambda x: x == "selfing_diploid", "calls": lambda x: type(x) is dict,
        "core": dict(max_missing=rate, min_maf=lambda x: rate(x) and 0 < x <= 0.5,
                     max_group_missing=rate, low_background_max_het=rate),
        "samples": dict(warning_missing=rate, hold_missing=rate, review_chr_missing=rate,
                        hold_heterozygosity=rate, review_background_het=rate,
                        group_mad_multiplier=lambda x: type(x) in (float,int) and 0 < x < math.inf,
                        min_group_samples=lambda x: positive(x) and x >= 2, min_chr_sites=positive,
                        diagnostic_dp=integer, diagnostic_gq=integer),
        "identity": dict(max_group_missing=rate, max_group_het=rate, ld_window=positive,
                         ld_step=positive, ld_r2=lambda x: rate(x) and 0 < x < 1,
                         min_shared_snps=positive, min_shared_fraction=rate,
                         review_concordance=rate, priority_concordance=rate)
    }, "genotype_qc.03B")
    s, i = cfg["samples"], cfg["identity"]
    if not s["warning_missing"] < s["hold_missing"]:
        raise ValueError("warning_missing 必须小于 hold_missing")
    if i["ld_window"] < 2 or i["ld_step"] > i["ld_window"]:
        raise ValueError("LD 窗口至少 2 个位点，步长不能超过窗口")
    if not 0 < i["review_concordance"] <= i["priority_concordance"]:
        raise ValueError("一致率复核阈值须大于 0 且不能超过优先核查阈值")
    if any(s["diagnostic_"+key] < cfg["calls"]["min_"+key] for key in ("dp","gq")):
        raise ValueError("诊断阈值不能低于 03A 已采用的分型阈值")
    return cfg


def selection_rules(cfg):
    yes = lambda x: x is True
    check_fields(cfg, {
        "quality": dict(hold_on_03b_hold=yes, warning_action=lambda x:x in ("keep","hold"),
                        review_action=lambda x:x in ("keep_flagged","hold")),
        "similarity": dict(required_scopes=lambda v:isinstance(v,list) and bool(v) and
                           all(k in SCOPES for k in v) and len(v)==len(set(v)),
                           required_evidence=lambda v:v=="PRIORITY", require_all_pairs=yes,
                           representative_count=lambda v:type(v) is int and v==1,
                           nonrepresentative_action=lambda v:v=="hold",
                           incomplete_group_action=lambda v:v in ("review","hold")),
        "representative": dict(ranking=lambda v:isinstance(v,list)),
        "manual": dict(allow_evidence=lambda v:type(v) is bool, require_reason=yes)
    }, "genotype_qc.03C")
    order = cfg["representative"]["ranking"]
    if not order or any(type(x)!=dict or len(x)!=1 or next(iter(x.values())) not in ("asc","desc")
                        for x in order):
        raise ValueError("ranking 每行只写一项 asc 或 desc")
    keys = [next(iter(x)) for x in order]
    if len(keys)!=len(set(keys)) or set(keys)-set(RANK) or order[-1]!={"Sample_ID":"asc"}:
        raise ValueError("排序字段必须合法且唯一，最后按 Sample_ID 升序")
    return cfg


def site_rules(cfg):
    def rate(v):
        return type(v) in (int,float) and 0<=v<=1
    rules = dict(max_missing=rate, max_group_missing=lambda v:v is None or rate(v),
                 min_maf=lambda v:rate(v) and 0<v<=0.5, max_heterozygosity=rate)
    def series(rule):
        return lambda values: (type(values) is list and len(values)>0 and all(rule(v) for v in values)
                               and len(set(values))==len(values))
    check_fields(cfg, dict(population_type=lambda v:v=="selfing_diploid",min_group_samples=positive,
                           min_homozygotes=integer, sensitivity={k:series(v) for k,v in rules.items()},
                           **rules),"genotype_qc.sites")
    return cfg
