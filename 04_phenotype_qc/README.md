# 04 表型质量控制 · v5.0.0

从 02C 的全部有编号观测出发，逐格清理、逐列检查、按设计估计表型并导出。不会删除材料或填补缺失。03E 只用于统计能配对的材料数。主分析看 `04D_批次/traits.tsv`，用途与原因看 `trait_status.tsv`。

[返回项目说明](../README.md)

## 手动运行

在 Bash 中进入新版，激活已有的 01，预览第一步。

```bash
cd /path/to/rice-gwas
source ./activate.sh
snakemake pheno_clean -n
```

预览不提交。确认后，从下表选一行运行。每行均可加 `-n`。Slurm 负责分配资源，运行时保持连接。

| 选择 | 提交命令 | 主要产物 |
|---|---|---|
| 04A 清理数值 | `snakemake pheno_clean` | `clean.tsv`、`changes.tsv`、`trait_plan.tsv` |
| 04B 评估测量列 | `snakemake pheno_assess` | `columns.tsv`、`review.tsv`、`distribution.pdf` |
| 04C 生成性状 | `snakemake pheno_estimate` | `estimates.tsv`、`models.tsv`、`sources.tsv` |
| 04D 分开导出 | `snakemake pheno_export` | `traits.tsv`、`sensitivity.tsv`、`trait_status.tsv` |
| 整个 04 | `snakemake phenotype_qc` | 复用匹配的批次，只补本模块缺少的步骤 |

单步不会自动补跑上游。旧目录或未完成目录不覆盖。每步均有 `report.md` 和成功后才交付的 `inputs.tsv`。输出位置为 `数据根目录/studies/研究名/04A_批次/` 至 `04D_批次/`。

## 第一次准备性状设计

1. 研究目录下尚无 `trait_plan.tsv` 时，先单独运行 04A。可以接着运行 04B 了解测量质量。此时性状为 `pending`，直接做完整模块会得到只含编号的主矩阵。
2. 在研究目录新建 `trait_plan.tsv`，可以参考 04A 输出的同名模板。不要改写 02C、04A 的结果。只填写已确认的列，其他列自动保留待定状态。
3. 若 04A 已运行，回到项目根目录，在 `project.yaml` 顶层给 04A–D 一起换新编号。预览 `snakemake phenotype_qc -n`，确认后再提交。

```yaml
runs: {04A: r2, 04B: r2, 04C: r2, 04D: r2}
```

只改变导出选项时，只换 04D 编号。已有的上游编号仍要保留。更改规则时从第一个受影响的步骤开始换新编号。后续设计文件另存新名，通过 `phenotype_qc.values.plan` 指定研究内相对路径。

## 性状设计表

UTF-8 制表符分隔。下面是模拟示例。第一行填字段名，测量列名必须与 02C 完全相同。

```text
Source_Column	Trait_ID	Method	Planned_Role	Type	Unit	Environment	Zero_Policy	Missing_Codes
height_a	Height	BLUE	PRIMARY	continuous	cm	E1	keep	NA
height_b	Height	BLUE	PRIMARY	continuous	cm	E2	keep	NA
height_c	Height	BLUE	PRIMARY	continuous	cm	E3	keep	NA
ratio_a	Ratio	raw	PRIMARY	continuous	1	E1	review	NA|-9
```

| 字段 | 作用 |
|---|---|
| Source_Column、Trait_ID | 一个原列对应一行。相同目标编号定义同一分析性状。编号用字母、数字、点、短横线或下划线，以字母数字开头 |
| Method、Planned_Role | 选择 raw 原值、precomputed 已算好、BLUE、BLUP 或 pending。用途为 PRIMARY、SENSITIVITY 或 REVIEW_ONLY，缺省只复核 |
| Type、Scale、Direction | 连续性状填 continuous。raw 为原尺度，zscore 仅用于显式声明的多环境逐列标准化。方向可选 high、low、unknown |
| Unit、Year、Environment | 从 02C 继承，可补充未知值。已知信息冲突会停止。地点和年份用于区分环境，同地点同年份不可作为独立环境重复登记 |
| Zero_Policy、Missing_Codes | 零值可 keep、missing 或 review。其他缺失码按原文精确匹配，多种用竖线分开。ID 永远按文本处理 |
| 可选核查字段 | 确认单位后可给 Min、Max 闭区间。Numerator、Denominator 记录比值来源列。Reciprocal_With 检查异值乘积接近 1。Tolerance 为绝对容差，默认 0。Serial_Column 引用 study.yaml 登记的序号元数据列 |

使用精简表时，已指定方法且省略 `Type` 的列按 `continuous` 处理。模板里已有的 `unknown` 必须手动确认。没有公式或环境声明的列不推断关系。重用同一个原列时，其清理规则必须一致，目标编号分开。现阶段只自动交付明确的连续定量性状。计数、二分类、等级、分类、未知类型保留诊断，等待适当模型。

## 如何判断结果

- **04A** 保留原件和原行顺序。空白格、Excel 错误、不可用文本在数值副本中为 NA，原值和原因见 changes.tsv。未决零值保留并要求核实。未知单位不能套用物理限值。
- **04B** 单列要求缺失率不超过 25%，有效数至少 50，连续性状不同值至少 20。修正 Z 分数绝对值大于 3.5、亚群解释比例大于 0.15、缺失率组间极差大于 0.20 只提示。MAD 为零时不按该分数筛除。无分组时组间统计为 NA。无变异、确认的序号重合、比值矛盾、疑似倒数需复核。连续递增只提示。
- **04C** 多环境以全部材料为覆盖率分母，最低 70%。有观测者中至少 50% 有两个及以上环境。至少 2 个环境、每对共同观测至少 30 份。单位未知或混用、重复环境、共同观测差值至少 95% 为常数时暂缓合并。平均环境相关低于 0.15 或可估计的 H² 低于 0.50 时，主分析候选降为敏感性分析。
- **04D** 以 `Role` 和 `Output` 为准。主矩阵与敏感性矩阵分开，每个矩阵均保留全部样本行。复核项不送入任何矩阵。无合格主性状会明确报告 NO_PRIMARY。面板内有效交集见 Paired_N，未核对时为 NA。无交集时禁止联合分析。

以上均为起始参数。调整 `project.yaml` 的 `phenotype_qc`。只需表型时把 `columns.use_groups` 和 `export.use_panel` 设为 false，即可独立使用 02C。启用时分别要求 02D 的 sample_map.tsv 和 03E 的 panel.fam，避免重读大型分型文件。

## 模型与实现

BLUE 使用材料和环境固定效应的加性模型，按环境等权计算调整均值和模型标准误。求解时先消去材料均值。BLUP 用 lme4 的 REML 估计环境固定效应和材料随机截距。H² 仅在 BLUP 可估计时按每材料观测环境数的调和均值近似。未建模的材料与环境互作保留在残差中。缺少区组或田间重复设计时，不能据此还原完整试验模型。

[规则](rules.smk) 连接 [04A](scripts/04A_clean.py)、[04B](scripts/04B_assess.py)、[04C](scripts/04C_estimate.R)、[04D](scripts/04D_export.py)。[交接与参数](../common/phenotype.py) 调用 01 的 analysis 环境及 rmvp 环境中的 R、lme4。单一模型失败会单列原因并隔离，输入或程序交接失败则停止，不签发该步交接表。资源配置沿用 [Slurm 配置](../profiles/default/config.yaml)，默认 1、2、4、1 核。
