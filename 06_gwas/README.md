# 06 · 水稻性状关联分析

**要回答的问题**　在校正群体结构与亲缘关系后，哪些 SNP 与性状有统计关联？先看 GEMMA 主检验，再用其他模型和敏感性分析复核。相同材料上不同模型的结果不能算独立验证。

## 先看模拟验收结果

```bash
cd /path/to/rice-gwas
source ./activate.sh
snakemake gwas -n --configfile ../rice_gwas_validation/v5.0.0-m2r1/Bench/validated.yaml
```

依次进入 M2r1、激活 M1 共用的软件环境、只读预览模拟批次。此批次已经交付，预期无新任务。结果在 `../rice_gwas_validation/v5.0.0-m2r1/Bench/studies/Study/`。

## 换成自己的研究

1. 在 `project.yaml` 指定数据根目录、参考、面板、研究和批次。检查已有 02B、03E、04D、05B、05C。新材料要先按顺序准备所需输入。
2. 在 `gwas.design` 设置性状、角色、PC、最低有效数和显著性水平。默认全部 PRIMARY、4 个 PC、至少 30 份、α 为 0.05。`gwas.scan` 默认缺失率 ≤ 25%、MAF ≥ 0.01。06A 固定这两组参数。修改时给 06A 和所有使用新设计的步骤分配新批次。
3. 用 `snakemake gwas -n` 查看计划。确认数据和资源后，`snakemake gwas` 按 `profiles/default/config.yaml` 提交。默认只跑 A、B、C。单步例子是 `snakemake gwas_loco -n`，确认后去掉 `-n`。

单步只读取已交付的上游。整模块复用兼容结果，只生成选中且缺少的步骤。失败目录保留，排查后给相关步骤指定新编号，如 `runs: {06E: r2}`。日志在数据根目录的 `logs/`。单独调用时不用打开该步的 enabled 开关。

## 每一步看什么

结果统一放在 `studies/<研究>/<步骤>_<批次>/`。先看 `report.md` 和 `summary.tsv`，再按需要查看明细。`inputs.tsv` 登记本步使用的文件和交付内容。

| 步骤与目标 | 作用 | 关键结果或附加输入 |
|---|---|---|
| **06A** `gwas_design` | 按样本 ID 对齐，确定分析范围 | `plan.tsv`、`samples.tsv` |
| **06B** `gwas_scan` | 全密度 GEMMA 主检验 | `traits/<性状>/statistics.tsv.gz` |
| **06C** `gwas_report` | 汇总 06B 主峰 | `leads.tsv`、`hits.tsv`、`figures/` |
| 06D `gwas_emmax` | EMMAX 加 PC | 05J，发现结果在 discovery，同 K 对照可选 |
| 06E `gwas_conditional` | 控制主峰再检验周边 | 06B、06C，查看 `conditional.tsv` |
| 06F `gwas_loco` | 每次排除待测染色体重建 K | `chromosomes.tsv` |
| 06G `gwas_groups` | 各亚群独立计算 PC 和 K | 02B、05A，查看 `groups.tsv` |
| 06H `gwas_blink` | GAPIT BLINK | dense 需 05F，full 直接用 03E |
| 06I `gwas_mlmm` | GAPIT MLMM | 同上，另用 05C，选模与 P 过线分列 |
| 06J `gwas_pcs` | 比较 PC 数量 | BASELINE 跳过主设置，缺列标 PC_UNAVAILABLE |
| 06K `gwas_rmvp_mlm` | rMVP MLM | 05I 的完整底表和 VanRaden K |
| 06L `gwas_emmax_k` | EMMAX 仅 K | 05J |
| 06M `gwas_farmcpu` | 全密度 FarmCPU | panel 默认，rmvp_shared 另需 05I |
| 06N `gwas_blupmrmlm` | BLUPmrMLM 两轮筛选 | 05G，核对 `fit_audit.tsv` |
| 06O `gwas_remmax` | REMMAX 加性互作 | 05G，核对收敛状态、`hub_audit.tsv` |
| 06P `gwas_bpea` | BPEA 区间定界 | 02E、03E、06K 或指定 06B，查看 `intervals.tsv` |

## 读结果时的三个判断

- **分母**　M 为 03E 全部标记数，T 为 04D 同角色全部交付性状数。主检验按 α/M 和 α/(M×T) 分别报告。单独运行某性状不会缩小 T。剪枝面板的阈值另列。
- **有效性**　先看状态。未测试、无效、未收敛与有效检验零命中分别记录。主效应按 ALT 报告。06O 保留原生的两个 REF 剂量方向，严格 Bonferroni 与探索性 BH 分列。
- **可解释范围**　06C 的峰为按位置合并的区间，06P 只辅助定界。M2r1 到此停止，不做跨模型定级或候选基因分析。

## M2r1 先看两张表

| 步骤 | 先看 | 需要追溯时再看 |
|---|---|---|
| 06M | `summary.tsv` 的 Valid、Invalid、Model_Collinear | `diagnostics.tsv` 记录原数值、关联的伪 QTN、残差平方和。`iterations.tsv` 给出每轮实际入模位点 |
| 06O | `summary.tsv` 的 Status、Strict_Hits | `fit_audit.tsv` 给出每次拟合与边界证据。`imputation.tsv` 给出填补前后计数 |

### 06M 如何解释共线

`Collinear` 是按截距和 PC 入模前过滤的数量。`Model_Collinear` 属于入模后无效记录，已经计入 `Invalid`。只用最后一轮实际扫描的设计矩阵、同一批有效样本和填补后剂量解释无效位点。设计满秩且残差平方和低于 1e-8 时标明共线。不会把伪 QTN 自身作为自己的代理。高 LD 不能单独证明共线。日志不完整时标 `UNVERIFIED`，不推测原因。无效原值仅供诊断，检验分母不变。

### 06O 如何判读

- `OK` 且 `Strict_Hits=0` 表示本次有效扫描没有严格命中。`NA` 表示无法判定。先看状态再读结果。只有有效位点对进入 `epistasis_pairs.tsv.gz`。
- `NOT_CONVERGED` 表示未达原生双阈值。`UNVERIFIED` 表示无法确认拟合。`NOT_IDENTIFIABLE` 表示三个方差分量无法区分。上述状态均不扫描。`INSUFFICIENT_PAIRS` 表示实测多态位点不足以抽取 10 万个不同位点对。
- `NO_VALID_TEST` 表示初筛有入围对，但精检结果全部无效。存在无效对时，原值单独保存在 `traits/<性状>/invalid_pairs.tsv`。外部程序退出异常或文件损坏会停止交付。

只在 `project.yaml` 的 `gwas.remmax` 中调整以下设置。既有批次改参数须使用新编号。

| 设置 | 默认 | 含义 |
|---|---|---|
| imputation | frequency | 按该性状有效样本中实测的 0、1、2 剂量频率抽样。mode 使用众数，并列时取较小的 ALT 剂量 |
| seed | 2026 | 按变异编号派生每个位点的随机序列，按材料 ID 顺序填补。位点对抽样单独播种 |
| max_iter | 500 | 原生求解总预算，可选 200、500、1000、2000。设为 200 时仅运行一次 |

在有效样本内用实测分型剔除全缺失及单态位点。每个性状只填补一次，K、AA、近似与精确检验共用同一临时 BED。不会写回 05G。加性、加性互作、残差方差分别记作 A、AA、E。先用原生初值 (1,1,1) 和 200 轮上限。未收敛时用相同样本和矩阵做非负限制似然复核。出现零边界证据即停止，复核数值不代替原生拟合。否则在剩余额度内按样本方差的 40%、20%、40% 分配初值，前两项分别除以对应矩阵的对角线均值，重试一次。仅原生报告收敛、梯度范数 < 1e-6、相对更新 < 1e-8、三项方差有限且为正时准入。任何边界证据都不能直接解释为不存在生物学互作。
