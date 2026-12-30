"""06 的来源声明和直接依赖。此处不读研究数据、不创建任何任务。"""
from .settings import check_fields, identifier


def _options(section, allowed, label):
    if type(section) is not dict:
        raise ValueError(f"{label} 必须是字段表")
    extra = section.keys() - set(allowed)
    if extra:
        raise ValueError(f"{label} 未知配置 {sorted(extra)}")
    return section


def _check_post(config):
    from .post import POST, post_options
    _options(config, tuple(POST.values()), "post_gwas")
    post_options(config)
    correction = config.get("correction", {})
    sources = correction.get("source_runs", [])
    if type(sources) is not list:
        raise ValueError("post_gwas.correction.source_runs 必须逐批列出来源")
    # 结构在此校验，来源和性状覆盖由 07G 逐批核对。
    keys = ("batch_id", "06A", "07E", "07F")
    seen = {key: set() for key in keys}
    for i, batch in enumerate(sources):
        check_fields(batch, dict.fromkeys(keys, identifier), f"source_runs[{i}]")
        for key in keys:
            if batch[key] in seen[key]:
                raise ValueError(f"source_runs[{i}] 重复引用 {key}={batch[key]}")
            seen[key].add(batch[key])


def validate_interfaces(gwas=None, post_gwas=None):
    """建 Plan 之前检查配置，返回每个拟建步骤需要的直接交付。"""
    _check_post({} if post_gwas is None else post_gwas)
    cfg = {} if gwas is None else gwas
    # 先解析来源，计算参数由 association_sections 在选定目标时核对。
    _options(cfg, ("design", "scan", "report", "emmax", "conditional", "loco", "groups",
                   "multilocus", "blink", "mlmm", "pcs", "rmvp_mlm", "emmax_k", "farmcpu",
                   "blupmrmlm", "remmax", "bpea"), "gwas")
    for name, section in cfg.items():
        if type(section) is not dict:
            raise ValueError(f"gwas.{name} 必须是字段表")
        if type(section.get("enabled", False)) is not bool:
            raise ValueError(f"gwas.{name}.enabled 只接受 true 或 false")
    emmax = _options(cfg.get("emmax", {}), ("enabled", "sxx_check"), "gwas.emmax")
    if type(emmax.get("sxx_check", False)) is not bool:
        raise ValueError("gwas.emmax.sxx_check 只接受 true 或 false")
    multi = _options(cfg.get("multilocus", {}), ("markers", "window", "step", "r2", "seed"),
                     "gwas.multilocus")
    markers = multi.get("markers", "dense")
    if markers not in ("dense", "full"):
        raise ValueError("gwas.multilocus.markers 只接受 dense 或 full")
    farm = _options(cfg.get("farmcpu", {}), ("enabled", "genotype_source"), "gwas.farmcpu")
    source = farm.get("genotype_source", "panel")
    if source not in ("panel", "rmvp_shared"):
        raise ValueError("gwas.farmcpu.genotype_source 只接受 panel 或 rmvp_shared")
    bpea = _options(cfg.get("bpea", {}), ("enabled", "source_model", "p1"), "gwas.bpea")
    model = bpea.get("source_model", "rmvp_mlm")
    if model not in ("rmvp_mlm", "gemma"):
        raise ValueError("gwas.bpea.source_model 只接受 rmvp_mlm 或 gemma")
    p1 = bpea.get("p1", 0.00001)
    if type(p1) not in (int, float) or not 0 < p1 <= 1:
        raise ValueError("gwas.bpea.p1 必须大于 0 且不超过 1")

    # 06A 已登记 03E 和 05C。06D 同 K 对照只追溯 06A，不增加发现模型或 06B 依赖。
    hd = ("05F",) if markers == "dense" else ()
    return {
        "06A": ("02B", "03E", "04D", "05B", "05C"),
        "06B": ("06A",), "06C": ("06A", "06B"),
        "06D": ("06A", "05J"), "06E": ("06A", "06B", "06C"),
        "06F": ("06A",), "06G": ("06A", "02B", "05A"),
        "06H": ("06A",) + hd, "06I": ("06A", "05C") + hd,
        "06J": ("06A",), "06K": ("06A", "05I"), "06L": ("06A", "05J"),
        "06M": ("06A", "05I") if source == "rmvp_shared" else ("06A",),
        "06N": ("06A", "05G"), "06O": ("06A", "05G"),
        "06P": ("02E", "03E", "06A", "06K" if model == "rmvp_mlm" else "06B"),
    }


def preview_interface(step, available, gwas=None):
    """available 是模拟已验收的步骤编号。单步缺件即停，不探测磁盘或自动补齐。"""
    from .plan import TARGETS
    parents = validate_interfaces(gwas)
    if step not in parents:
        raise ValueError(f"无此步骤 {step}")
    missing = []
    for upstream in parents[step]:
        if upstream not in available:
            hint = f"snakemake {TARGETS[upstream]}" if upstream in TARGETS else "待 M2 交付"
            missing.append(f"{upstream}（{hint}）")
    if missing:
        raise ValueError(f"{step} 缺少 " + "、".join(missing))
    return parents[step]


# 预览、执行和来源表复用同一组依赖规则。
ALIASES = {
    "02B":"panel_table","02E":"annotation_table","03E":"export_table","04D":"phenotype_table",
    "05A":"prune_table","05B":"pca_table","05C":"kinship_table","05F":"hd_table",
    "05G":"sparse_table","05I":"rmvp_table","05J":"emmax_table","06A":"design_table",
    "06B":"scan_table","06C":"result_table","06K":"mlm_table",
}


def model_parents(step, settings):
    cfg = {}
    if step in ("06H","06I"):
        cfg["multilocus"] = {"markers": settings.get("markers","dense")}
    if step=="06M":
        cfg["farmcpu"] = settings
    if step=="06P":
        cfg["bpea"] = settings
    return {p:ALIASES[p] for p in validate_interfaces(cfg)[step]}
