"""02E 独立声明。仅在选择注释时访问资源，所有资源路径相对当前参考目录。"""
from .files import valid
from .pilaf import resources
from .settings import identifier,positive
from .paths import inside, required_file, relative_name, distinct_files
from .settings import check_fields, load_yaml, text


def annotation_settings(config):
    if config is None:
        config = {}
    if type(config) is not dict:
        raise ValueError("annotations 必须是字段表")
    cfg = {"enabled": False, "manifest": "annotations.yaml", **config}
    check_fields(cfg, {"enabled": lambda flag: type(flag) is bool, "manifest": relative_name},
                 "annotations")
    return cfg


def aliases(value):
    return type(value) is dict and all(text(k) and text(v) for k, v in value.items())


def declaration(root, reference_id, manifest_name):
    base = inside(root, "references/" + valid(reference_id))
    manifest = required_file(base, manifest_name)
    cfg = load_yaml(manifest)
    cfg.setdefault("aliases", {})
    spec = dict(assembly=text, gff3=relative_name, aliases=aliases)
    files = {"annotation_manifest": manifest}
    if "gene_map" in cfg:
        spec["gene_map"]=relative_name
        files["gene_map"]=required_file(base,cfg["gene_map"])
    for key in ("snpeff", "known_genes", "ricepilaf"):
        if key not in cfg:
            continue
        resource = cfg[key]
        if type(resource) is str:
            resource = cfg[key] = {"path": resource}
        fields = {"path": relative_name}
        optional = {"assembly": text, "version": text}
        if key == "ricepilaf":
            optional.update(aliases=aliases,app_data=relative_name,network=identifier,
                            algorithm=identifier,module_size=positive)
        elif key == "known_genes":
            optional["id_column"] = text
        else:
            optional.update(gff3_sha256=text, fasta_sha256=text,sequence=relative_name,aliases=aliases)
        if type(resource) is dict:
            fields.update({k: rule for k, rule in optional.items() if k in resource})
        spec[key] = fields
    check_fields(cfg, spec, str(manifest))
    files["gff3"] = required_file(base, cfg["gff3"])
    for key in ("snpeff", "known_genes", "ricepilaf"):
        if key in cfg:
            files[key] = required_file(base, cfg[key]["path"])
    if "sequence" in cfg.get("snpeff",{}):
        files["snpeff_sequence"]=required_file(base,cfg["snpeff"]["sequence"])
    if "app_data" in cfg.get("ricepilaf",{}):
        files.update(resources(base,cfg["ricepilaf"]))
    distinct_files(files)
    return cfg, files


def annotation_files(root, reference_id, manifest_name):
    """预览只解析声明并确认所列文件存在，不读取大库内容。"""
    return declaration(root, reference_id, manifest_name)[1]


def functional_mode(status,use):
    if status.get("snpeff")!="SOURCE_MATCH":
        raise ValueError("07D 需要 02E 核实 SnpEff 及 FASTA/GFF3 来源，请先登记配套注释")
    if use is False or (use is None and status.get("ricepilaf")=="DISABLED_3D"):
        return "DISABLED_3D"
    if status.get("ricepilaf")!="COMPATIBLE_4D" or status.get("ricepilaf_scoring")!="REGISTERED":
        raise ValueError("四维评分需要通过 02E 核对的完整 RicePilaf 索引和 app_data")
    return "COMPATIBLE_4D"
