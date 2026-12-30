# 入口。示例  snakemake inputs -n    或    snakemake qc_sites
import json
import sys
from pathlib import Path
from snakemake.logging import logger

base = Path(workflow.basedir).resolve()
sys.path[:0] = [str(base), str(base / "03_genotype_qc/scripts")]
from common.plan import Plan, PARENTS
from common.post import POST, post_sections
from common.settings import load_yaml
from common.phenotype import sections
from common.population import population_sections
from common.annotations import annotation_settings
from common.interfaces import validate_interfaces
from common.association import association_sections, STEPS
import policy

# 一个项目只使用一份数据配置。--configfile 可切换研究，互不继承。
if len(workflow.overwrite_configfiles) > 1:
    raise WorkflowError("一次只能选择一份项目配置")
if workflow.overwrite_configfiles:
    project = Path(workflow.overwrite_configfiles[0])
else:
    project = base / "project.yaml"
    configfile: str(project)

load_yaml(project)  # 在执行前拦截 YAML 重名键。
# Slurm 会在计算节点重新读取配置。排队中改了配置就停止，避免写进错误批次。
stamp = f"v{project.stat().st_mtime_ns}"
if config.pop("queued_revision", stamp) != stamp:
    raise WorkflowError("提交后配置已变化，请重新预览")
workflow.config_settings.config_args = list(workflow.config_settings.config_args or []) + ["queued_revision=" + stamp]
# 02 独立读取数据。03 在建立任务时只检查本步和需要的上游参数。
settings = dict(config)
qc = settings.pop("genotype_qc", None)
phenotype = settings.pop("phenotype_qc", None)
population = settings.pop("population_structure", None)
annotations = annotation_settings(settings.pop("annotations", None))
gwas = settings.pop("gwas", None)
post = settings.pop("post_gwas", None)
validate_interfaces(gwas, post)
plan = Plan(settings)
plan.qc["02E"] = {"manifest": annotations["manifest"]}

# 01 只提供已经安装的环境。所有执行都禁止自动安装和联网。
software = (base / "01_software/.pixi").resolve(strict=True).parent
for filename in ("pixi.toml", "pixi.lock.in"):
    if (base/"01_software"/filename).read_bytes() != (software/filename).read_bytes():
        raise WorkflowError(f"项目与共享 01 的 {filename} 不一致，请先核对已安装的软件版本")
if (base/"01_software/pixi.lock").resolve(strict=True) != (software/"pixi.lock").resolve(strict=True):
    raise WorkflowError("项目的 pixi.lock 与实际运行的共享安装不一致")
pixi_analysis = ["bash", str(software/"run_env.sh"), "analysis"]
analysis_python = [str(software/".pixi/envs/analysis/bin/python"), "-I", "-B"]
analysis = pixi_analysis + analysis_python



def required(*steps):
    """单步只读已完成的上游。整模块才允许生成本模块内的依赖。"""
    def resolve(wildcards):
        # Snakemake 启动时会重设日志，在构建任务后只显示步骤名、进度和错误。
        logger.printreason = False
        try:
            if steps[0].startswith("03"):
                if qc is None:
                    raise ValueError("请在所选项目的 project.yaml 中填写 genotype_qc")
                plan.qc.update(policy.project_sections(qc, steps[-1]))
            if steps[0].startswith("04"):
                plan.qc.update(sections(phenotype, steps[-1]))
            if steps[0] in POST:
                ancestry = (population or {}).get("ancestry",{}).get("enabled",False) or "05D" in settings.get("runs",{})
                enabled, parameters = post_sections(post,gwas,steps,ancestry=ancestry)
                plan.qc.update(parameters)
                if parameters.get("07B",{}).get("grading")=="legacy" and population is not None:
                    plan.qc.update(population_sections(population,["05H"]))
                if len(steps)>1:
                    plan.selected.update(enabled)
                    return [plan.table(step,build=True) for step in enabled]
            if steps[0].startswith("06"):
                selected = association_sections(gwas,steps)
                plan.qc.update(selected)
                if len(steps)>1:
                    enabled = [s for s in steps if s in ("06A","06B","06C") or
                               gwas.get(STEPS[s],{}).get("enabled",False)]
                    plan.selected.update(enabled)
                    return [plan.table(s,build=True) for s in enabled]
            if steps[0].startswith("05"):
                selected = population_sections(population, steps)
                plan.qc.update(selected)
                if len(steps) > 1:
                    return [plan.table(step, build=True) for step in selected]
            if len(steps) > 1:
                return [plan.table(step, build=True) for step in steps]
            targets = set(workflow.dag_settings.targets or [])
            return plan.needs(steps[0],targets)
        except (OSError, ValueError, KeyError) as exc:
            raise SystemExit(f"停止。{exc}") from None
    return resolve


def arguments(step):
    """输入目录、对象、编号、依赖版本和本步参数。"""
    owner, run = plan.owner, plan.run
    args = [str(plan.root), owner[step], run[step], "--reserved", str(plan.folder(step))]
    if step == "02B":
        args += ["--ref", owner["02A"]+"@"+run["02A"]]
    if step == "02D":
        args += ["--panel", owner["02B"]+"@"+run["02B"], "--phenotype", run["02C"]]
    if step == "02E":
        args += ["--ref-run", run["02A"], "--manifest", annotations["manifest"]]
    if step.startswith("03"):
        args += ["--from", run[next(iter(PARENTS[step]))]]
        if step != "03E":
            args += ["--settings", json.dumps(plan.qc[step])]
        if step == "03C" and plan.evidence:
            args += ["--evidence", plan.evidence]
    if step.startswith(("04","05","06","07")):
        links = {key:str(plan.folder(parent)/"inputs.tsv") for parent,key in plan.parents(step).items()}
        if step == "04A" and plan.design():
            links["design"] = str(plan.design())
        args += ["--sources", json.dumps(links), "--settings", json.dumps(plan.qc[step])]
    return args


def joblog(step):
    return str(plan.logs / f"{step}.{plan.owner[step]}.{plan.run[step]}-%j.log")


onstart:
    if workflow.dag_settings.targets:
        plan.logs.mkdir(exist_ok=True)


onerror:
    print(f"任务未完成。按作业号查看 {plan.logs} 下的日志。", file=sys.stderr)

# 不写目标时只显示用法，避免误提交。
rule usage:
    default_target: True
    localrule: True
    run:
        print("模块  snakemake inputs  /  snakemake genotype_qc  /  snakemake phenotype_qc  /  snakemake population_structure  /  snakemake gwas  /  snakemake post_gwas")
        print("单步  snakemake --list-target-rules 查看名称。加 -n 只预览。")


include: "02_inputs/rules.smk"
include: "03_genotype_qc/rules.smk"
include: "04_phenotype_qc/rules.smk"
include: "05_population_structure/rules.smk"

include: "06_gwas/rules.smk"

include: "07_post_gwas/rules.smk"
