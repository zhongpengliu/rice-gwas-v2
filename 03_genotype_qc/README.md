# 03 基因型质量控制

从 02B 交接的基因型面板出发，决定保留哪些材料和 SNP，输出一套核对过的 VCF 和 PLINK 数据。适用于二倍体自交群体。

在[项目根目录激活 01](../README.md) 后，用 `snakemake genotype_qc -n` 预览，确认后用 `snakemake genotype_qc` 运行整个模块。也可只选下表一行，执行到这一步就停止。

| 步骤与命令 | 处理内容 | 先看哪个文件 |
|---|---|---|
| 03A `snakemake qc_calls` | 按样本检查 DP 和 GQ，默认低于 3 或 10 的分型记为缺失 | `calls.tsv` |
| 03B `snakemake qc_samples` | 统计样本缺失率、杂合率及两两相似性 | `samples.tsv`、`review.tsv` |
| 03C `snakemake qc_select` | 按质量和相似性证据选择材料 | `decisions.tsv`、`keep.txt` |
| 03D `snakemake qc_sites` | 在保留材料中重新计算缺失率、频率、纯合数和杂合率 | `chromosomes.tsv`、`keep_sites.tsv.gz` |
| 03E `snakemake qc_export` | 导出 VCF、CSI、BED、BIM 和 FAM，逐格核对 | `format_check.tsv` |

结果放在 `数据根目录/panels/面板编号/03A_r1/` 至 `03E_r1/`。每步查看 `report.md`，成功才会交付 `inputs.tsv`。最终使用 `03E_r1/panel.vcf.gz` 或同目录的 `panel.bed`、`panel.bim`、`panel.fam`。

选择批次看根目录 `project.yaml`。正式面板已有 `r1`。只需新做 03D 时，保留 `run: r1`，另加 `runs: {03D: r2}`，预览 `snakemake qc_sites -n`。如需导出这批位点，给 03E 也分配新编号。人工复核表为可选项，使用时在项目配置填写 `evidence`，路径相对于面板目录。

## 改参数

根目录 `project.yaml` 的 `genotype_qc` 集中保存全部质控参数。单独执行某步时只核对本步和所用的上游规则。改阈值要给受影响的步骤换新编号，已有目录不会覆盖。

| 步骤 | 项目内的字段 | 改动后需要新批次 |
|---|---|---|
| 03A | `calls.min_dp`、`calls.min_gq` 等 | 03A–E |
| 03B | `core`、`samples`、`identity` | 03B–E |
| 03C | `selection`，可选人工证据路径在顶层 `evidence` | 03C–E |
| 03D | `sites` | 03D、03E |
| 03E | 继承已验收的位点及名单，无新增阈值 | 只重导出时仅 03E |

[规则](rules.smk) 连接输入与输出。[资源配置](../profiles/default/config.yaml) 统一管理核数、内存和时限。03A 和 03B 每条染色体用 1 核，03D 用 2 核。可同时处理的条数还受实际染色体数量限制。

03A 用共享 01 的 gapit 编译器和 genotype 的 HTSlib 编译分型程序。缺少工具、链接失败或索引回读失败时停止，未完成批次不能复用。无须在 03 安装软件。
