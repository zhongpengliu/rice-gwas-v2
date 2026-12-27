# 03 基因型质控

先查单个分型，再评估全部材料，明确样本去留后按入选材料重算每个位点。此处不读取表型和关联结果。所有阈值均在[配置](../../config/genotype.yaml)中，只适用于与该假设相符的二倍体自交群体。杂交群体需重新制定杂合率和身份规则。

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

输入是 [02B](../02_inputs/README.md) 的面板。以下命令与 02 的模拟示例相接，在每一步查看独立目录的 report.md 后再继续。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/03_genotype_qc/01_calls.py" "$data" lines r1 --panel-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/03_genotype_qc/02_samples.py" "$data" lines r1 --calls-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/03_genotype_qc/03_panel.py" "$data" lines r1 --sample-run r1 --hold-unresolved
```

## 交付位置

数据根下 panels/lines/03_genotype_qc/ 按版本分开。重跑用新编号。变更参数时复制 YAML，03A 明确传入 `--config /绝对路径/新参数.yaml`，后续只用该副本。软件通过 01 的 analysis、genotype 环境调用，Pixi 可执行文件位于 $HOME/.pixi/bin/pixi。

| 步骤 | 规则与验收 | 查看 |
|---|---|---|
| 03A_r1 | 逐记录比对 REF，保留目标序列双等位 ACGT SNP。缺失、半缺失、DP < 3、GQ < 10 依次计数。质量字段未记载单列，其他条件合格时保留。重复 SNP 坐标报错。BCF 关闭后独立建 CSI，核对首末记录。 | calls.tsv、每条有 SNP 的 chr*.bcf 及 CSI |
| 03B_r1 | 所有材料一起取缺失 ≤ 10%、MAF ≥ 5% 的核心集合。核心缺失 > 10% 提醒，> 20% 暂缓，杂合 > 40% 或整条有核心位点的染色体无分型暂缓。低杂合位点上材料杂合 > 30% 复核。PLINK 剪枝后最多均匀取 30000 个位点，共同有效至少 100 且占 70% 才比较。一致率 ≥ 99.5% 复核，≥ 99.9% 优先复核。无合格配对时暂缓。 | samples.tsv、pairs.tsv、review.tsv |
| 03C_r1 | 入选者重算总体及各已知群体的缺失率，分别 ≤ 10% 与 ≤ 20%。主面板 MAF ≥ 5%，较小纯合类 ≥ 3，杂合 ≤ 10%。低频候选需 1% ≤ MAF < 5% 且 MAC ≥ 20。每个 SNP 按首次不合格原因计数。 | decisions.tsv、groups.tsv、site_counts.tsv、low_frequency.tsv、metrics.tsv、main.vcf.gz 与 CSI、main.bed/bim/fam |

03B 的建议不直接剔除样本。03C 示例明确暂缓全部未决材料。要逐份复核，把 review.tsv 另存于数据根，填写 Decision（KEEP、HOLD、EXCLUDE）和 Reason，其他列原样保留。以 `--decisions review_checked.tsv` 替换 `--hold-unresolved`。空复核表保留表头。身份相似仅来自共同分型，不推断材料来源或同名异物。外部身份资料仅可作为有出处的复核理由。

最终 VCF 和 PLINK 仅传递剂量与缺失，A1 固定 ALT。逐格回读检查，保留材料的最终缺失率单列。原始 VCF 和屏蔽后 BCF 保留。没有群体标签时只做总体检查。全量处理需要顺序读写大量分型，模拟耗时不能外推到生产数据。

## 模拟验收

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest -v tests.test_genotype' run "$repo"
```
