# 水稻 GWAS v5.0.0 · M6.1 模拟研究交付

本执行版基于已验收的 `rice_gwas_v5_0_0_m61_f131_07h` 另建，软件发布号 `5.0.0-f131.7`，冻结融合规则 `v1.3.1`。仅服务既有 TrialSwap 模拟。原始项目、07B、07H 及历史版本保留。

## 使用这个分支

本分支对应 M6.1 已有 40 个模拟性状的 07I 回归验收。保留 01–07 全部流程源码、公共接口、构建配方和测试。模拟回归已覆盖本批研究计划，尚未在本版完成独立新模拟或真实数据全流程验证。

仓库只提供源码。请先阅读 [软件环境说明](01_software/README.md)，准备兼容的 Linux 环境、Pixi 依赖及有权使用的第三方程序。内部离线安装包、上游数据、批次结果和验收附件不随代码分发。

首次使用时，在项目根目录执行以下命令生成本机配置。若配置已存在，请保留原文件。

```bash
test ! -e project.yaml && cp project.example.yaml project.yaml
```

将本机配置中的 `data_root` 改成实际模拟数据根目录，并核对研究、参考、面板和各步骤的批次编号。若单独使用 `tests/07*.yaml`，也需在本地副本中替换路径，准备相应的已归档模拟输入。测试和默认流程均可读取根目录的 `project.yaml`。本机配置由 Git 忽略。

公开副本不指定站点、分区或调度程序安装路径。请确认激活工作流环境后，`sbatch`、`scancel`、`sacct` 和 `squeue` 可由 `PATH` 找到。默认使用本地 Slurm 的默认分区，需要指定分区时请在本地调整 [提交命令](profiles/default/config.yaml)。资源数值沿用模拟验收配置，运行前请核对本地配额。

## 从哪里看

- [本批示例配置](project.example.yaml) 指向 M6.1 原模拟根。复用参考 Plant 的 02E_nb、面板 Scale、研究 TrialSwap 的 06 原结果、07B_m61f131b1 和 07H_m61f131h1。07A、07C–07G、07I 采用独立编号 m61f131i1。默认汇总只启用 07I。未启用 06P，启用原批次的 06O 记录和 4D 模拟注释。
- [步骤文档](07_post_gwas/README.md) 说明最终报告的来源和读法。先看 `studies/TrialSwap/07I_m61f131i1/index.html`，同名验收包另提供模拟真值、核验程序和逐区间去向。07I 使用已有 q 值，不修改原始证据。
- [交接校验](common/files.py) 保留祖先输入只读兼容，按步骤识别 07B 的 f131.5 和 07H 的 f131.6。共享分级规则、批次、参数及文件身份必须匹配。文件存在但缺少正确的 inputs.tsv 不视为已交付。

## 每次只运行一个目标

集群部署目录示例为 `/path/to/rice-gwas`。在该目录使用已安装的 M1r2 Pixi 环境、Snakemake 单步目标和 [Slurm 配置](profiles/default/config.yaml)。每步只消费已交付的前置结果。

| 步骤 | 目标 | 工作分配 | 先检查 |
|---|---|---|---|
| 07A | post_magma | 先按性状准备，再按性状与染色体分配 MAGMA | summary.tsv，全基因统计和 BH 分母 |
| 07C | post_finemap | 有窗口的性状并行，同一性状按既定顺序处理 | susie_summary.tsv，可信集及诊断 |
| 07D | post_functional | 按原流程注释、评分 | window_qc.tsv、并列及告警 |
| 07E | post_prioritize | 按有窗口的性状并行 | top_candidates.tsv、评分与边界并列 |
| 07F | post_haplotype | 按候选及区域分阶段并行 | haplotype_contrasts.tsv，保留不可估计行 |
| 07G | post_correction | 单批统一排序校正 | trait_coverage.tsv 与 candidates_corrected.tsv |
| 07I | post_delivery | 按性状扫表和出图，统一汇总 | index.html、两份工作簿、方法和附表 |

举例说明预览方式。已交付的同名目标会拒绝重复执行。下一批必须另存配置并指定未占用的编号。根据输入规模和可用配额调整线程与内存，每步确认单目标预览后，正式执行时去掉 `-n -p`，完成即停。

```bash
source ./activate.sh
snakemake post_delivery -n -p --configfile project.yaml
```

## 工程边界

[进程调度](common/study_workers.py) 用 Linux fork 共享只读面板，每次并发数不超过实际任务数和分配的 CPU。子进程按各自任务使用独立输出，父进程按原序接收并复核输入身份。若有子任务异常或输入变更，阻止交付。其他平台可单进程执行。统计公式、分级、打分、检验、校正及图件口径沿用冻结实现。

[并行一致性检查](tests/check_m61_workers.py) 只读已归档的小型模拟，在临时副本内逐步比较串行和并行的业务表、PNG 和输入跟踪，核实子进程错误能传递。本次 M6.1 大批次只按上述调度执行一次。源码包不含已安装的 Pixi 环境和上游大文件。
