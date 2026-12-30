"""Snakemake 的项目路径和已有批次交接。02–07 可独立运行。"""
from pathlib import Path
from . import inputs
from .post import POST, post_parents
from .interfaces import validate_interfaces, model_parents
from .annotations import annotation_files, functional_mode
from .settings import embedded
from .files import content, location, manifest, valid, records, registered_file
from .paths import required_file, relative_name, inside

# 上游交接表的登记名。02C 不依赖基因型，03 不读取表型。
PARENTS = {
    "02A": {}, "02B": {"02A": "reference_table"}, "02C": {},
    "02D": {"02B": "genotype_table", "02C": "phenotype_table"},
    "03A": {"02B": "panel_table"}, "03B": {"03A": "calls_table"},
    "03C": {"03B": "sample_table"}, "03D": {"03C": "decision_table"},
    "03E": {"03D": "site_table"},
    "04A": {"02C":"phenotype_table"}, "04B": {"04A":"clean_table"},
    "04C": {"04A":"clean_table","04B":"quality_table"}, "04D":{"04C":"estimate_table"},
    "05A": {"03E":"export_table"},
    "05B": {"03E":"export_table","05A":"prune_table"},
    "05C": {"03E":"export_table"},
    "05D": {"03E":"export_table","05A":"prune_table"},
    "05E": {"03E":"export_table"},
    "05F": {"03E":"export_table"}, "05G": {"03E":"export_table"},
    "05H": {"03E":"export_table"}, "05I": {"03E":"export_table"},
    "05J": {"03E":"export_table"},
    "02E": {"02A":"reference_table"},
}
PARENTS.update({step:model_parents(step,{}) for step in validate_interfaces()})
PARENTS.update({step:post_parents(step,{}) for step in POST})
TARGETS = {
    "07D": "post_functional", "07E": "post_prioritize", "07F": "post_haplotype",
    "07G": "post_correction", "07H":"post_robustness", "07I":"post_delivery",
    "07A": "post_magma", "07B": "post_consensus", "07C": "post_finemap",
    "06A": "gwas_design",
    "06B": "gwas_scan",
    "06C": "gwas_report",
    "06D": "gwas_emmax",
    "06E": "gwas_conditional",
    "06F": "gwas_loco",
    "06G": "gwas_groups",
    "06H": "gwas_blink",
    "06I": "gwas_mlmm",
    "06J": "gwas_pcs",
    "06K": "gwas_rmvp_mlm",
    "06L": "gwas_emmax_k",
    "06M": "gwas_farmcpu",
    "06N": "gwas_blupmrmlm",
    "06O": "gwas_remmax",
    "06P": "gwas_bpea",

    "02A": "input_reference",
    "02B": "input_panel",
    "02C": "input_traits",
    "02D": "input_match",
    "02E": "input_annotations",
    "03A": "qc_calls",
    "03B": "qc_samples",
    "03C": "qc_select",
    "03D": "qc_sites",
    "03E": "qc_export",
    "04A": "pheno_clean",
    "04B": "pheno_assess",
    "04C": "pheno_estimate",
    "04D": "pheno_export",
    "05A": "pop_prune",
    "05B": "pop_pca",
    "05C": "pop_kinship",
    "05D": "pop_ancestry",
    "05E": "pop_ld",
    "05F": "pop_hd_panel",
    "05G": "pop_sparse_panel",
    "05H": "pop_meff",
    "05I": "pop_rmvp_shared",
    "05J": "pop_emmax_shared",
}
RAW = {"02A": inputs.reference, "02B": inputs.panel, "02C": inputs.study}


def module_for(step):
    return {"02":"inputs","03":"genotype_qc","04":"phenotype_qc","05":"population_structure","06":"gwas","07":"post_gwas"}[step[:2]]


def role_for(step):
    if step in ("02A","02E"):
        return "reference"
    return "study" if step.startswith(("04","06","07")) or step in ("02C","02D") else "panel"


class Plan:
    def __init__(self, cfg):
        self.qc = {}
        self.checked = set()
        extra = set(cfg) - {"data_root", "reference", "panel", "study", "run", "runs", "evidence"}
        if extra or "data_root" not in cfg:
            raise ValueError(f"请填写 data_root，未知参数 {sorted(extra)}")
        if type(cfg["data_root"]) is not str:
            raise ValueError("data_root 需要填写绝对路径")
        self.root = Path(cfg["data_root"])
        if not self.root.is_absolute() or self.root.is_symlink() or not self.root.is_dir():
            raise ValueError(f"请指定实际存在的数据根目录绝对路径 {self.root}")
        default = valid(cfg.get("run", "r1"))
        overrides = cfg.get("runs", {})
        if type(overrides) is not dict or set(overrides) - PARENTS.keys():
            raise ValueError("runs 只能为指定的步骤设置批次，例如 {03D: r2}")
        self.run = {s: valid(overrides.get(s, default)) for s in PARENTS}
        self.selected = set()
        self.owner, self.path, self.products = {}, {}, {}
        for step in PARENTS:
            role = role_for(step)
            if role not in cfg:
                continue
            name = self.owner[step] = valid(cfg[role])
            area = {"reference":"references", "panel":"panels", "study":"studies"}[role]
            self.path[step] = location(self.root, area, name, step, self.run[step])
        self.evidence = cfg.get("evidence")
        if self.evidence is not None and not relative_name(self.evidence):
            raise ValueError("evidence 必须是面板内的相对文件名")
        self.logs = self.root / "logs"
        if self.logs.is_symlink():
            raise ValueError("logs 不能是软链接")

    def folder(self, step):
        if step not in self.path:
            key = role_for(step)
            raise ValueError(f"{step} 需要在项目配置中指定 {key}")
        return self.path[step]

    def outputs(self, step, names):
        """已存在的批次永远只作为输入，禁止 Snakemake 清理或覆盖它。"""
        self.products[step] = names.split() + ["report.md", "inputs.tsv"]
        if step not in self.path or self.path[step].exists():
            return []
        return [str(self.path[step] / f) for f in self.products[step]]

    def parents(self, step):
        # 04 的亚群和面板统计分别可选。只在明确开启时需要相应批次。
        if step in POST:
            return post_parents(step, self.qc.get(step,{}))
        if step.startswith("06"):
            return model_parents(step, self.qc.get(step,{}))
        parents = dict(PARENTS[step])
        if step == "04B" and self.qc[step]["use_groups"]:
            parents["02D"] = "match_table"
        if step == "04D" and self.qc[step]["use_panel"]:
            parents["03E"] = "export_table"
        return parents

    def design(self):
        folder = self.folder("04A").parent
        name = self.qc["04A"]["plan"]
        if name is None:
            name = "trait_plan.tsv"
            if not inside(folder, name).exists():
                return None
        return required_file(folder, name)

    def correction_inputs(self):
        from .batches import read_batches,batch_sources
        specs=self.qc.get("07G",{}).get("source_runs")
        if not specs:
            return {}
        batches=read_batches(self.root,self.owner["07G"],specs)
        for b in batches:
            for s in ("03E","02E","04D"):
                if b.paths[s].parent.parent.name!=self.owner[s]:
                    raise ValueError("校正来源与项目面板、参考或研究不符 "+s)
        return batch_sources(batches)

    def accepted(self, step):
        if step in self.checked:
            return
        folder = self.folder(step)
        # 06 直接接收已交付的 04，亚群和面板依赖应按源批次判断。
        if step.startswith("04") and step not in self.qc:
            if not (folder/"report.md").is_file():
                raise ValueError(f"缺少 {folder}，请先完成 {step}")
            self.qc[step] = embedded(folder/"report.md")
        # 单步也要核对上游实际参数。错误只指出最先不匹配的一步。
        for parent in self.parents(step):
            if step.startswith(("06","07")) and not self.folder(parent).exists():
                self.table(parent)
            if parent.startswith("03") or step.startswith(("04","05","06","07")) or step=="02E":
                self.accepted(parent)
        try:
            items = manifest(folder, self.owner[step])
            if step=="07G":
                actual={k:self.root/r["Path"] for k,r in items.items() if k.startswith("batch_")}
                if actual!=self.correction_inputs():
                    raise ValueError("07G 引用的合并批次不同")
            if step == "02E":
                resources = annotation_files(self.root, self.owner[step], self.qc[step]["manifest"])
                for name,path in resources.items():
                    if self.root / items[name]["Path"] != path:
                        raise ValueError(f"注释来源发生变化 {name}，请指定新批次")
            for file in self.products[step]:
                registered_file(folder, file)
            registered = set()
            for row in items.values():
                p = registered_file(self.root, row["Path"])
                if p.stat().st_size != int(row["Bytes"]):
                    raise ValueError(f"文件大小与交接表不符 {p}")
                # 仅比对已有交接记录中的小文件，预览不扫描 VCF 和 BCF。
                check = step.startswith("04") or step=="02E" or row["Name"] in ("evidence","report")
                if step.startswith("05"):
                    # 预览检查交接表、编号和统计产物。大型原始数据在实际使用时核对。
                    check = (p.name=="inputs.tsv" or p.parent==folder and p.suffix not in (".bed",".bim"))
                if step.startswith(("06","07")):
                    check = p.name=="inputs.tsv" or (folder in p.parents and p.stat().st_size<=8_000_000)
                if check and content(p) != row["Content_ID"]:
                    if step.startswith(("04","05","06","07")):
                        raise ValueError(f"{step[:2]} 输入或产物与交接记录不符 {p}")
                    raise ValueError(f"报告或人工证据与交接记录不符 {p}")
                registered.add(p)
            # 旧批次可能没有登记 report.md。其余主产物必须已登记。
            for f in self.products[step][:-2]:
                if folder / f not in registered:
                    raise ValueError(f"交接表缺少 {f}")
            # 同时核对直接依赖和上游表中记录的参考、面板、分型批次。
            parents = self.parents(step)
            for parent, key in (("02A", "reference_table"), ("02B", "panel_table"), ("03A", "calls_table")):
                if key in items:
                    parents[parent] = key
            if step in POST:
                if (folder/"report.md") not in registered:
                    raise ValueError("缺少本次交付的报告")
                if set(item for item in items if item.startswith("source_")) != {
                        name for name in parents.values() if name.startswith("source_")}:
                    raise ValueError("07 交接中的来源与模型选择不符")
            if step=="07I":
                from .delivery import check_figures
                check_figures(folder,registered,self.qc[step]["figures"]["formats"])
            if step=="06D":
                for name in ("summary.tsv","hits.tsv"):
                    if folder/"discovery"/name not in registered:
                        raise ValueError("缺少 EMMAX 发现表 "+name)
            if step=="06D" and self.qc[step]["sxx_check"]:
                for name in ("summary.tsv","hits.tsv"):
                    if folder/"sxx_check"/name not in registered:
                        raise ValueError("缺少已声明的同 K 对照 "+name)
            for parent, key in parents.items():
                ref = self.root / items[key]["Path"]
                if parent in self.path and ref != self.path[parent] / "inputs.tsv":
                    raise ValueError(f"实际引用的 {parent} 与指定版本不一致")
            if step in self.qc and embedded(folder/"report.md") != self.qc[step]:
                raise ValueError(f"{step} 参数已变化，请给本步及其下游指定新批次")
            if step == "04A":
                design = self.design()
                expected = design.relative_to(self.root).as_posix() if design else None
                if items.get("design",{}).get("Path") != expected:
                    raise ValueError("性状设计表已变化，请从 04A 起使用新编号")
            if step == "03C":
                evidence = str((folder.parent/self.evidence).relative_to(self.root)) if self.evidence else None
                if items.get("evidence", {}).get("Path") != evidence:
                    raise ValueError("03C 人工证据已变化，请从 03C 起使用新编号")
            if step == "03A":
                for row in records(folder/"calls.tsv"):
                    if row["File"]:
                        f = required_file(folder,row["File"])
                        if not {f,Path(str(f)+".csi")} <= registered:
                            raise ValueError(f"未登记的 BCF 或 CSI {f}")
            self.checked.add(step)
        except (KeyError, OSError, ValueError) as exc:
            raise ValueError(f"{folder} 不能复用，请检查原批次或使用新编号。{exc}") from exc

    def table(self, step, build=False):
        folder = self.folder(step)
        if folder.exists():
            self.accepted(step)
        elif not build:
            target = TARGETS.get(step, module_for(step))
            raise ValueError(f"缺少 {folder}。请先完成 {step} 或运行 snakemake {target}")
        return str(folder/"inputs.tsv")

    def needs(self, step, targets):
        folder = self.folder(step)
        if folder.exists():
            raise FileExistsError(f"输出已经存在，已停止。请使用新编号 {folder}")
        files = []
        if step=="07I":
            # 即使 07G 尚未生成，也要在提交前核对显式来源，不允许靠性状数猜批次。
            from .delivery import source_label
            source_label(self.qc["07G"]["source_runs"],self.run)
        if step=="07G":
            files.extend(map(str,self.correction_inputs().values()))
        for parent in self.parents(step):
            module = module_for(parent)
            # 保留 02–05 已有的多目标用法。06 只能构建本次选中的模块内分支。
            build = module in targets
            if step.startswith(("06","07")):
                build = build and module==module_for(step) and parent in self.selected
            files.append(self.table(parent, build=build))
        if step=="07D":
            status={r["Resource"]:r["Status"] for r in records(self.folder("02E")/"compatibility.tsv")}
            functional_mode(status,self.qc["07D"]["ricepilaf"])
        if step == "04A":
            design = self.design()
            if design is not None:
                files.append(str(design))
        if step == "02E":
            files.extend(map(str,annotation_files(self.root,self.owner[step],self.qc[step]["manifest"]).values()))
        if step in RAW:
            _, raw = RAW[step](self.root,self.owner[step])
            files.extend(map(str,raw.values()))
        if step == "03C" and self.evidence:
            files.append(str(required_file(folder.parent,self.evidence)))
        return files
