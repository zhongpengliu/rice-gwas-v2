"""07A–I 的配置与依赖。预览时只读设置和已交付清单，不导入统计软件。"""
import math

from .settings import check_fields, integer, positive

POST = {"07A": "magma", "07B": "consensus", "07C": "finemap",
        "07D": "functional", "07E": "prioritize", "07F": "haplotype", "07G": "correction",
        "07H": "robustness", "07I": "delivery"}
A_MODELS = ("06B", "06D", "06K", "06L")
B_MODELS = ("06M", "06H", "06I")
FORMAL = A_MODELS + B_MODELS
EXPLORATORY = ("06N",)
MAIN_EFFECTS = FORMAL + EXPLORATORY
FUSION_RULE = "v1.3.1"
FUSION_STEPS = frozenset(POST) - {"07A"}
CONSENSUS_FILES = dict(regions="regions.tsv", windows="windows.tsv", hit_qc="hit_qc.tsv.gz",
                       clusters="ld_clusters.tsv", interchr="interchr_ld.tsv",
                       comparison="comparison.tsv", supplementary="supplementary_hits.tsv")
ROBUSTNESS_FILES = dict(tier="tier_robustness.tsv", leave="leave_one_model_out.tsv")
DELIVERY_FILES = dict(index="index.html",integrated="Integrated_Evidence.xlsx",
                      supplement="Supplementary_Tables_S1_to_S6.xlsx",
                      methods="Methods_CN_EN.md",supplementary="supplementary_hits.tsv")


def check_fusion(step, settings):
    """规则版本与 grading 模式相互独立，旧 07B 不能凭同名文件复用。"""
    if step in FUSION_STEPS and settings.get("Fusion_Rule") != FUSION_RULE:
        raise ValueError(f"{step} 需要 Fusion_Rule={FUSION_RULE} 的独立批次")
    if step == "07B":
        from .association import STEPS
        ext = settings.get("extensions")
        if (set(settings)!=set(DEFAULTS["07B"]) | {"Fusion_Rule","extensions"}
                or type(ext) is not list or not all(isinstance(s,str) and s in STEPS and s>"06C" for s in ext)
                or len(ext)!=len(set(ext))):
            raise ValueError("07B 生效参数缺失、扩展模型不符或重复")
        post_options({"consensus":{k:settings[k] for k in DEFAULTS["07B"]}})
        if settings["grading"]=="legacy" and set(MAIN_EFFECTS)-{"06B"}-set(ext):
            raise ValueError("07B 完整分级缺少主效应设置")
    if step == "07H":
        models = settings.get("models")
        if (set(settings)!={"strict_r2","Fusion_Rule","models"} or not probability(settings["strict_r2"])
                or type(models) is not list or "06B" not in models or any(s not in FORMAL for s in models)
                or len(set(models))!=len(models)):
            raise ValueError("07H 直接 LD 门槛、规则版本或正式设置清单错误")
    if step == "07I":
        from .association import STEPS
        ext = settings.get("extensions")
        if (set(settings)!=set(DEFAULTS["07I"]) | {"Fusion_Rule","extensions","use_ancestry"}
                or type(ext) is not list or any(type(s) is not str or s not in STEPS or s<="06C" for s in ext)
                or len(set(ext))!=len(ext) or set(MAIN_EFFECTS)-{"06B"}-set(ext)
                or type(settings.get("use_ancestry")) is not bool):
            raise ValueError("07I 生效参数或主效应清单不符")
        post_options({"delivery":{k:settings[k] for k in DEFAULTS["07I"]}})


DEFAULTS = {
    "07D": dict(ricepilaf=None, network="OS-CX", algorithm="clusterone", module_size=30),
    "07E": dict(source_model="rmvp_mlm", top_n=3, pip_min=.10, magma_p_max=.001,
                functional_p_max=.01, ricepilaf_top_n=3, ricepilaf_min_score=10),
    "07F": dict(site_max_missing=.10, site_max_het=.10, min_group_samples=5, min_groups=2,
                min_total_samples=15, use_ancestry=False, flank_bp=20000,
                high_call_rate=.95, high_flank_dp=6, untyped_warning=.10, untyped_p=.05),
    "07G": dict(source_runs=[]),
    "07H": dict(strict_r2=.80),
    "07I": dict(simulation=False,figures=dict(dpi=300,formats=["pdf","png"]),
                 population=dict(min_group_samples=20,ancestry_fallback=True),
                 breeding=dict(max_loci=10,min_distance_bp=1000000,min_samples=50,
                               min_call_rate=.70,folds=5,seed=2026,top_n=20)),
    "07A": dict(upstream_bp=2000, downstream_bp=1000),
    "07B": dict(grading="legacy", direct_r2=0.60, seed_bp=100000, merge_gap_bp=200000,
                min_hom=3, interchr_r2=0.25, local_r2=0.30, cluster_r2=0.60,
                max_window_bp=500000, max_snps=8000),
    "07C": dict(effects=5, coverage=0.95, purity=0.50, min_maf=0.01,
                depth_bp=100000, local_bp=500000, review_missing=0.10),
}


def probability(x):
    return type(x) in (float,int) and math.isfinite(x) and 0<x<=1


def post_options(config):
    """未配置的步骤不自动启用。单步可使用冻结默认值。"""
    from .settings import identifier
    def fraction(x):
        return type(x) in (int,float) and 0 <= x <= 1
    specs = {
        "07D": dict(ricepilaf=lambda x:x is None or type(x) is bool, network=identifier,
                    algorithm=identifier,module_size=positive),
        "07E": dict(source_model=lambda x:x in ("rmvp_mlm","gemma"),top_n=positive,pip_min=fraction,
                    magma_p_max=probability,functional_p_max=probability,ricepilaf_top_n=positive,
                    ricepilaf_min_score=integer),
        "07F": dict(site_max_missing=fraction,site_max_het=fraction,min_group_samples=positive,
                    min_groups=lambda x:positive(x) and x>=2,min_total_samples=positive,
                    use_ancestry=lambda x:type(x) is bool,flank_bp=positive,high_call_rate=fraction,
                    high_flank_dp=integer,untyped_warning=fraction,untyped_p=probability),
        "07G": dict(source_runs=lambda x:type(x) is list),
        "07H": dict(strict_r2=probability),
        "07I": dict(simulation=lambda x:type(x) is bool,figures=dict(dpi=lambda n:positive(n) and 72<=n<=600,
                                 formats=lambda x:type(x) is list and bool(x) and
                                     all(f in ("png","pdf") for f in x) and len(x)==len(set(x))),
                     population=dict(min_group_samples=positive,ancestry_fallback=lambda x:type(x) is bool),
                     breeding=dict(max_loci=positive,min_distance_bp=integer,
                                   min_samples=lambda n:positive(n) and n>=3,min_call_rate=probability,
                                   folds=lambda n:positive(n) and n==5,
                                   seed=lambda n:integer(n) and n<2**32, top_n=lambda n:positive(n) and n<=20)),
        "07A": dict(upstream_bp=integer, downstream_bp=integer),
        "07B": dict(grading=lambda x:x in ("legacy","summary"), direct_r2=probability,
                    seed_bp=integer, merge_gap_bp=integer, min_hom=positive,
                    interchr_r2=probability, local_r2=probability, cluster_r2=probability,
                    max_window_bp=lambda x:positive(x) and x<=500000,
                    max_snps=lambda x:positive(x) and x<=8000),
        "07C": dict(effects=positive, coverage=lambda x:probability(x) and x<1,
                    purity=probability, min_maf=lambda x:probability(x) and x<=.50,
                    depth_bp=integer, local_bp=positive,
                    review_missing=lambda x:type(x) in (int,float) and 0<=x<1)
    }
    values = {}
    for step,name in POST.items():
        raw = config.get(name,{})
        if type(raw) is not dict or type(raw.get("enabled",False)) is not bool:
            raise ValueError("post_gwas."+name+" 需要字段表，enabled 只接受 true 或 false")
        options = {**DEFAULTS[step],**raw}
        if step=="07I":
            for section,defaults in DEFAULTS[step].items():
                if type(defaults) is dict and type(options[section]) is dict:
                    options[section]={**defaults,**options[section]}
        options.pop("enabled",None)
        check_fields(options,specs[step],"post_gwas."+name)
        values[step] = options
    return values


def post_parents(step, cfg):
    from .interfaces import ALIASES
    if step=="07A":
        parents = ["02E","03E","06A","06B"]
    elif step=="07B":
        parents = ["03E","06A","06B","06C"]
        if cfg.get("grading","legacy")=="legacy":
            parents.append("05H")
        parents.extend(cfg.get("extensions",[]))
    elif step=="07C":
        parents = ["02B","03E","05B","05C","06A","06B","07B"]
    elif step=="07D":
        parents = ["02E","03E","07B"]
    elif step=="07E":
        model = "06K" if cfg.get("source_model","rmvp_mlm")=="rmvp_mlm" else "06B"
        parents = ["02E",model,"07A","07B","07C","07D"]
    elif step=="07F":
        parents = ["02B","02D","02E","03A","03C","03E","04D","05B","05C","06A","07B","07E"]
        if cfg.get("use_ancestry"):
            parents.append("05D")
    elif step=="07H":
        parents = ["03E","06A","07B",*cfg.get("models",("06B",))]
    elif step=="07I":
        parents = ["02A","02D","02E","03E","04D","05B","06A","06B","06C",
                   *cfg.get("extensions",[]),*(s for s in POST if s<"07I")]
        if cfg.get("use_ancestry"):
            parents.append("05D")
    elif step=="07G":
        # 跨批次的来源已逐批列明，不附加当前批次。
        parents = [] if cfg.get("source_runs") else ["06A","07E","07F"]
    else:
        raise ValueError("07 步骤不支持 "+step)
    extra = {"05H":"meff_table", "07B":"consensus_table","02D":"match_table",
             "03A":"calls_table","03C":"decision_table","05D":"ancestry_table",
             "07A":"magma_table","07C":"finemap_table","07D":"functional_table",
             "07E":"candidate_table","07F":"haplotype_table",
             "02A":"reference_table","07G":"correction_table","07H":"robustness_table"}
    # 02D 的 phenotype_table 指向 02C。04D 另用明确名称。
    if step in ("07F","07I"):
        ALIASES = dict(ALIASES, **{"04D":"trait_export_table"})
    return {p:ALIASES.get(p,extra.get(p,"source_"+p)) for p in parents}


def post_sections(post,gwas,steps,ancestry=False):
    """批次来自 runs，模型选择沿用 gwas。仅返回设置，不排队、不补算。"""
    from .association import association_sections, STEPS
    post = {} if post is None else post
    options = post_options(post)
    # 先严格校验用户字段，再生成唯一一份生效设置。跨批 07G 也走这里。
    for step in FUSION_STEPS:
        options[step]["Fusion_Rule"] = FUSION_RULE
    enabled = [s for s in steps if len(steps)==1 or post.get(POST[s],{}).get("enabled",False)]
    if not enabled:
        raise ValueError("请在 post_gwas 选择步骤，或单独预览 snakemake post_magma -n")
    if "07G" in enabled and options["07G"]["source_runs"]:
        # 明确的跨批任务只能汇总已交付的来源，绝不为某一批补算。
        enabled=[s for s in enabled if s in ("07G","07H","07I")]
        if enabled==["07G"]:
            return enabled,{"07G":options["07G"]}
    if not isinstance(gwas,dict):
        raise ValueError("请指定已完成批次的 gwas 参数")
    wanted = set(enabled)
    for s in reversed(POST):
        if s in wanted:
            wanted.update(p for p in post_parents(s,options[s]) if p in POST)
    if "07C" in wanted:
        if options["07B"]["grading"]!="legacy":
            raise ValueError("07C 需要完整分级的 07B 窗口，summary 只能汇总已有证据")
    if "07B" in wanted:
        if "07D" in wanted and options["07B"]["grading"]!="legacy":
            raise ValueError("07D 需要完整分级的 Tier 1/2 窗口")
        ext = [s for s,name in STEPS.items() if s>"06C" and gwas.get(name,{}).get("enabled",False)]
        missing = [s for s in MAIN_EFFECTS if s!="06B" and s not in ext]
        if options["07B"]["grading"]=="legacy" and missing:
            raise ValueError("完整分级需启用并交付 "+"、".join(missing)+"，只汇总可选 grading: summary")
        options["07B"]["extensions"] = ext
        if "07H" in wanted:
            options["07H"]["models"]=[s for s in FORMAL if s=="06B" or s in ext]
            if options["07H"]["strict_r2"]<options["07B"]["direct_r2"]:
                raise ValueError("07H 的 strict_r2 不能低于 07B 的 direct_r2")
        if "07I" in wanted:
            options["07I"]["extensions"]=ext
            options["07I"]["use_ancestry"]=bool(options["07F"]["use_ancestry"] or
                ancestry and options["07I"]["population"]["ancestry_fallback"])
    qc = {s:options[s] for s in POST if s in wanted}
    upstream = {up for step,params in qc.items() for up in post_parents(step,params) if up.startswith("06")}
    for step in sorted(upstream):
        qc.update(association_sections(gwas,[step]))
    return enabled,qc
