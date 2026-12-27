"""从各自目录读取声明。只用本地相对路径，样本与测量列一律按原文识别。"""
import csv

from .files import valid
from .paths import inside, required_file, relative_name
from .settings import load_yaml, check_fields, text, positive

SAMPLES = ("Sample_ID", "Name", "Subspecies", "Source", "Batch")
TRAITS = ("Source_Column", "Name_CN", "Name_EN", "Unit", "Year", "Environment")


def sample_id(value):
    if (not text(value) or any(c.isspace() for c in value)
            or value.startswith(('"', '“')) or value.endswith(('"', '”'))
            or (value.startswith("'") and value.endswith("'"))):
        raise ValueError(f"样本编号需要无空白和边界引号的原始文本 {value!r}")
    return value


def metadata(path, columns):
    """只要求主键列。缺少的描述信息由本步明确登记，未知字段不静默跳过。"""
    if path is None:
        return {}
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if columns[0] not in header or len(set(header)) != len(header) or set(header) - set(columns):
            raise ValueError(f"{path} 表头需含 {columns[0]}，只接受 {columns}")
        for i, row in enumerate(reader, 2):
            if len(row) != len(header) or any(x and not text(x) for x in row):
                raise ValueError(f"{path} 第 {i} 行列数错误或字段含多余空白")
            item = dict(zip(header, row))
            key = item[columns[0]]
            if not key or key in result:
                raise ValueError(f"{path} 第 {i} 行主键为空或重复 {key!r}")
            if columns == SAMPLES:
                sample_id(key)
            result[key] = item
    return result


def reference(root, name):
    base = inside(root, "references/" + valid(name))
    path = required_file(base, "reference.yaml")
    cfg = load_yaml(path)
    check_fields(cfg, dict(assembly=text, fasta=relative_name, chromosome_map=relative_name,
                           nuclear_chromosomes=positive), str(path))
    return cfg, dict(reference=path, fasta=required_file(base, cfg["fasta"]),
                     fai=required_file(base, cfg["fasta"] + ".fai"),
                     chromosome_map=required_file(base, cfg["chromosome_map"]))


def optional(base, cfg, key):
    # 显式指名时缺文件即停，未配置时才尝试默认名称。
    default = key + ".tsv"
    if key not in cfg and inside(base, default).exists():
        cfg[key] = default
    if key in cfg:
        return {key + "_source": required_file(base, cfg[key])}
    cfg[key] = None
    return {}


def panel(root, name):
    base = inside(root, "panels/" + valid(name))
    path = required_file(base, "panel.yaml")
    cfg = load_yaml(path)
    cfg.setdefault("aliases", {})
    cfg.setdefault("index", None)
    samples = optional(base, cfg, "samples")
    check_fields(cfg, dict(genotype=relative_name, index=lambda x: x is None or relative_name(x),
                           samples=lambda x: x is None or relative_name(x),
                           aliases=lambda a: type(a) is dict and all(text(k) and text(v) for k, v in a.items())),
                 str(path))
    source = cfg["genotype"]
    if not source.endswith((".vcf.gz", ".bcf")):
        raise ValueError("仅接受 .vcf.gz 或 .bcf")
    suffixes = [".csi"] if source.endswith(".bcf") else [".tbi", ".csi"]
    allowed = [source + ext for ext in suffixes]
    index = cfg["index"]
    if index is None:
        found = [item for item in allowed if inside(base, item).is_file()]
        if len(found) != 1:
            raise ValueError("没有索引或同时存在多个索引，请提供唯一同名索引或显式指定 index")
        index = found[0]
    if index not in allowed:
        raise ValueError("VCF 需配同名 TBI/CSI，BCF 需配同名 CSI")
    return cfg, dict(panel=path, variants=required_file(base, source),
                     index=required_file(base, index), **samples)


def strings(items):
    return type(items) is list and all(text(x) for x in items) and len(set(items)) == len(items)


def study(root, name):
    base = inside(root, "studies/" + valid(name))
    path = required_file(base, "study.yaml")
    cfg = load_yaml(path)
    cfg.setdefault("worksheet", None)
    cfg.setdefault("header_row", 1)
    cfg.setdefault("metadata_columns", [])
    cfg.setdefault("unnamed_metadata_positions", [])
    cfg.setdefault("unassigned_ids", [])
    traits = optional(base, cfg, "traits")
    check_fields(cfg, dict(phenotype=relative_name, worksheet=lambda x: x is None or text(x),
                           header_row=positive, id_column=text, metadata_columns=strings,
                           unnamed_metadata_positions=lambda a: type(a) is list and
                           all(positive(i) for i in a) and len(a) == len(set(a)),
                           unassigned_ids=strings, traits=lambda x: x is None or relative_name(x)), str(path))
    file = cfg["phenotype"].lower()
    if not file.endswith((".xlsx", ".tsv", ".csv")) or file.endswith(".xlsx") != bool(cfg["worksheet"]):
        raise ValueError("XLSX 需要指定 worksheet，TSV/CSV 不使用工作表名")
    if cfg["id_column"] in cfg["metadata_columns"]:
        raise ValueError("ID 列不能同时作为元数据列")
    return cfg, dict(study=path, observations=required_file(base, cfg["phenotype"]), **traits)
