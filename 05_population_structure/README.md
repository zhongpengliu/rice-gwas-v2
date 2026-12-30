# 05　群体结构与亲缘关系

**输入**为同一批次已验收的 03E。**默认交付**为剪枝面板、主成分表、亲缘矩阵及其材料顺序。全程保留 03E 的材料，独立于表型。更换性状可以直接复用同一面板的结果。

[项目说明](../README.md) · [Snakemake 规则](rules.smk) · [计算脚本](scripts/) · [模拟配置](../tests/project.example)

## 默认操作

在同一个 Bash 中进入新版、激活 01，先预览。

```bash
cd /path/to/rice-gwas
source ./activate.sh
snakemake population_structure -n
```

第一次应只有 05A、05B、05C，以及一个无需提交的汇总目标。确认面板与批次后再执行下一行，保持终端连接。

```bash
snakemake population_structure
```

05A 与 05C 可并行。05B 等待 05A。各步由 Slurm 独立分配资源，软件来自 01 现有的 Pixi 环境。计算资源沿用 [统一配置](../profiles/default/config.yaml)，无需另写 `--cores` 或 `sbatch`。

## 十个独立目标

只运行一步时用 `snakemake 目标名 -n` 预览，确认后去掉 `-n`。单步要求上游已经完成，缺少输入就停止。05D–05J 的开关只控制整模块，单独指定会执行该步。

| 步骤 | 目标名 | 数据与算法 | 主要结果 |
|---|---|---|---|
| 05A 剪枝 | `pop_prune` | 03E PLINK，窗口 50 个 SNP，步长 10，r² 阈值 0.20 | `pruned.bed/bim/fam`、`pruning.tsv` |
| 05B 主成分 | `pop_pca` | 05A，PLINK PCA，最多保存前 10 个有效方向 | `pcs.tsv`、`eigenvalues.tsv`、`PCA.pdf` |
| 05C 亲缘 | `pop_kinship` | 完整 03E，GEMMA `-gk 2` 标准化 | `kinship.tsv`、`kinship_ids.tsv`、`kinship.pdf` |
| 05D 祖源，可选 | `pop_ancestry` | 05A，ADMIXTURE，K 为 1–10，5 折交叉验证，3 个种子 | `cv.tsv`、`ancestry.tsv`、`ancestry.pdf`、`models/` |
| 05E LD 衰减，可选 | `pop_ld` | 完整 03E VCF 和 CSI，PopLDdecay，同染色体 500 kb 内，按 1 kb 分箱 | `ld_summary.tsv`、`ld_decay.tsv`、`ld_by_chromosome.tsv`、`ld_decay.pdf` |
| 05F 高密度，可选 | `pop_hd_panel` | 03E，窗口 100，步长 50，r² 0.30 | `hd.bed/bim/fam` |
| 05G 稀疏，可选 | `pop_sparse_panel` | 03E，100、50、0.10。超出 30,000 个才按种子 2026 抽取 | `sparse30k.bed/bim/fam` |
| 05H 有效标记近似，可选 | `pop_meff` | 03E，50、10、0.50。只给出剪枝计数 | `meff.tsv` |
| 05I rMVP，可选 | `pop_rmvp_shared` | 03E VCF 与 BED 按样本、位点和剂量比对，完整面板逐位点取剂量众数填补，同票取小值 | `mvp.geno.*`、`vanraden_k.tsv`、`kinship_ids.tsv` |
| 05J EMMAX，可选 | `pop_emmax_shared` | 03E BED 转 TPED，逐格核对，运行 `emmax-kin-intel64 -v -d 10`，不加 `-s` | `emmax.tped/tfam`、`kinship_bn.tsv`、`kinship_ids.tsv` |

## 参数和批次

统一编辑根目录 `project.yaml` 中的 `population_structure`。05D–05J 的 `enabled` 均默认为 `false`。需要随整模块分析时，分别改为 `true`。05D 默认需要拟合 30 次，05E 会读取全量 VCF，两者都可能耗时。

- 新算的 05B 按完整特征谱计算方差解释率。若成对缺失使关系矩阵非半正定，标为 `NON_PSD`，只报告正谱占比，解释率留 NA。兼容的旧批次不回填此列。
- 仅修改主成分数量时，修改 `pca.components`，同时在顶层写 `runs: {05B: r2}`。保留 `run: r1`，继续用原 03E、05A 和 05C。
- 修改剪枝参数时，若修改的是 05A，给 05A、05B 以及需要的 05D 新编号。05C 和 05E 使用完整面板，可继续复用。
- 换面板时，指定相应的 `reference`、`panel` 和已验收的上游批次。换用不同 03E 时，使用新的 05 批次。无需在代码中写样本数、染色体名称或亚群名。

整模块复用已完成且参数和来源匹配的步骤。单步同名目录、已有残缺结果或来源不符都会停止，不覆盖。模型日志在 `05D_批次/models/`，作业日志在数据根目录的 `logs/`。

## 怎么检查

面板输入路径示例为 `/path/to/data/panels/Example/03E_r1/`。05 的输出与其平级，每步附有 `report.md` 和 `inputs.tsv`。完成后在项目根目录查看摘要。

```bash
panel=/path/to/data/panels/Example
head -n 5 "$panel"/05{A,B,C}_r1/report.md
```

- **05A** 保留与移除的位点数相加等于原位点数。保留位点的等位基因、每格分型和材料顺序不变。没有移除时 `prune.out` 允许为空。
- **05B** 编号与 03E 顺序一致，主成分正交，与截距共同满秩。输出 10 列只表示保留的上限。已知亚群仅用于着色。
- **05C** 材料和 SNP 数须与完整 03E 相同。检查矩阵对称性、中心化及半正定性。数值矩阵没有表头，行列均按 `kinship_ids.tsv` 读取。GEMMA 的全 1 占位列仅为纳入所有材料。
- **05D** 在重复全部有效的 K 中选平均 CV 最小者。展示该 K 下最低 CV 的一次，匹配成分后用 RMSE 看稳定性。最低点位于边界时标记 `BOUNDARY`。原亚群单独保留。
- **05E** 按有效位点对数加权。无已知亚群时只算全体。小于 3 份的组只记录状态。参考线默认为 r² = 0.20，仅报告有相邻观测支持的首次下降分箱上界，不跨缺口外推。

## 模拟验收

`tests/simulate_05.py` 在新的测试目录生成指定模拟面板和 03E。`tests/test_05.py` 检查参数、步骤隔离、批次与错误输入。`tests/verify_05.py` 从模拟 VCF 独立核对 BED、主成分、亲缘矩阵、祖源模型和纯合模拟面板的 LD。含杂合或缺失分型的模拟面板另用整份 VCF 的逐对结果核对分箱。测试面板的 03B 共同位点下限为 50，只用于微型模拟数据。

- **05F–H** 均直接从完整 03E 剪枝，窗口与步长的单位为 SNP 个数。只改 05G 抽样种子时，仅需指定 `runs: {05G: r2}`。检查输出样本、顺序、等位基因与逐格剂量。05H 的计数仅作近似。
- **05I** 统计每个剂量的填补格数。原始缺失仍可从 03E 追溯。底表按位点 × 样本储存。小面板独立复算整个 K，大面板核对代表子矩阵，并检查整个 K 的维度、对称性、中心化和半正定性。
- **05J** TPED 中 1 为 ALT、2 为 REF、0 0 为缺失。核验转换和 BN 矩阵。两种亲缘矩阵都按各自目录的 `kinship_ids.tsv` 排列。

对全量面板运行 05I、05J 前应预留临时空间。05I 临时展开 GT，05J 输出文本 TPED，各自的分型文本约占样本数 × SNP 数 × 4 字节，另需索引、位点列和矩阵空间。
