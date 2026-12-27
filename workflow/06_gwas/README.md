# 06 关联分析与复核

先固定研究的材料、表型、协变量和检验范围，再计算关联。GEMMA LMM 是预设主检验。补充模型、条件检验、精细定位和区间基因统计分别运行，各自保留适用范围。所有输入从同一个 [04B](../04_phenotype_qc/README.md) 和 [05C](../05_population/README.md) 读取。目录为 studies/measure/06_gwas/。

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

下面从模拟项目选 H，使用各步的新版本号。每条命令都在自己的输出目录停止。真实作业按性状、必要时按染色体分别提交。示例中 a、h 等只是版本号。

## 必要步骤

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/01_design.py" "$data" measure a --trait-run r1 --panel-run r1 --trait H
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/02_primary.py" "$data" measure h --input-run a --trait H
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/04_regions.py" "$data" measure h --association-run h
```

1. 06A 拒绝面板和参考来源冲突，按 FAM 次序交接。看 plan.tsv。默认 PRIMARY，可另建批次用 `--role SENSITIVITY`。可重复指定 `--trait`，不指定时选择本角色全部合格列。原始角色和最终角色分开，06 只用最终角色。默认有效观测 ≥ 30，还需协变量满秩、有残差自由度、表型有剩余变异。未选和样本不足的性状不缩小本角色校正分母。更换[参数](../../config/gwas.yaml)时在 06A 传 `--config`。
2. 06B 保留所有面板材料的原始顺序，以 NA 指示缺测。使用全基因组亲缘和预设 PC，GEMMA -lmm 1，默认位点缺失 ≤ 25%、MAF ≥ 1%，不按 HWE 筛选。核对每行的标记、坐标、等位方向、缺失和频率，按效应、标准误、实际自由度复算双侧 P。过滤原因见 filtered.tsv，行内无效值在 statistics.tsv 保留 INVALID_STAT，缺行或额外行终止。Beta 对应 ALT。
3. 06D 对 P ≤ α/主面板标记数的位点，以默认各 100 kb 两侧扩展，并合并间隙 ≤ 200 kb 的同染色体区间。最小 P 为主位点。STUDY 另通过 α/(标记数 × 本角色合格性状数)。关联区间在 [1,序列长度] 内，另导出零起始半开 BED。主位点在有表型且共同分型材料上以 r² ≥ 0.30 建同染色体连通分量，数量不能直接当作因果信号数。分组沿用 05，频率差是描述统计。无显著位点也是合法结果。

若只运行必要步骤，最后再单独汇总。06H 需要全部 RUN 性状的 06D。每个版本单独传一次 `--region-run`。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/08_collect.py" "$data" measure basic --input-run a --region-run h
```

### 分染色体运行

在 06B 使用 `--chromosome 1`，其他染色体同理，版本名分别指定 c1、c2、c3 等。当某一分片失败，只重做该分片并给新编号，然后显式指定需要合并的版本。示例使用三条染色体。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/02_primary.py" "$data" measure joined --input-run a --trait H --parts c1 c2 c3
```

分片须覆盖全部有标记染色体各一次，同性状、同 06A、同发布版本、同零模型。禁止用部分结果代替全基因组。完整合并后才可供 06C、06D 使用。

## 可选步骤

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/03_secondary.py" "$data" measure em --association-run h --model emmax_cov
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/05_conditional.py" "$data" measure cond --region-run h
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/06_finemap.py" "$data" measure fine --region-run h --ld-plots 1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/08_collect.py" "$data" measure extended --input-run a --region-run h --secondary-run em --conditional-run cond --finemap-run fine
```

| 06C 的 --model | 输入和解释 |
|---|---|
| emmax、emmax_cov | 全主面板转 TPED 逐格核对，EMMAX 自算亲缘，无 PC 或加同一组 PC。输出统一为 ALT 效应并按有效自由度核对 P 值。 |
| rmvp_mlm、rmvp_farmcpu | 全面板用 rMVP 主基因型填补和显式 PC，MLM 用其 VanRaden 亲缘。 |
| blink、mlmm | 05 密集集，GAPIT BLINK Kansas 或 MLMM。先在实测表型子集中查不变标记，再按面板均值填补。使用同一组 PC，MLMM 保留 05 亲缘。 |
| blupmrllm | 稀疏集。保留筛选、方差分量和两轮经验贝叶斯程序。中间 Wald 检验见 secondary.tsv，最终 LOD 命中见 final_results.csv。两层结果不可互换。 |
| remmax | 稀疏集限定有表型的材料并排除不变标记。原始抽样需要至少 100000 个不同位点对。方差未收敛时只交付诊断。校正分母为原始稀疏集全部位点对。只对筛选返回的配对计算，未报告 P 视为 1 的 BH 结果仅供探索。 |

每个模型使用新编号。06H 可重复传 `--secondary-run`。所有补充模型保留与原 ID 的对应，模型间不投票。相同主位点在该模型没有检验时写 NOT_TESTED，不能当作不显著。大规模 TPED、矩阵、MLMM 和局部 LD 都应单独评估内存与暂存空间。

06E 每个主位点单独加入剂量协变量，默认两侧 500 kb，按真实边界截断。缺失主位点按有效表型材料的平均剂量填补。06F 使用 GEMMA 零模型对表型与剂量作匹配变换，SuSiE-inf 采用原 profile 求解器，L=5、覆盖 95%、纯度 0.50。窗口默认最多 500 kb、8000 个标记。重叠时按距人为切口的净距选主窗口，同距取先出现者。主窗口失败不改选。正式 PIP 和未收敛的诊断概率分开。可选 LD 图来自未填补的可观测子集，用于描述。

## 06G 外部基因坐标与证据

独立可选，主流程无需基因注释。本项目不处理原始注释文件，不重做变异后果预测。若已有核实坐标，在数据根放置字面 TSV，使用下面字段。坐标为 1 起始闭区间，链方向为加或减号。

```text
Reference_ID	Assembly	Chrom_ID	Start	End	Strand	Gene_ID	Symbol	RAP_ID
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/06_gwas/07_genes.py" "$data" measure genes --region-run h --gene-table curated.tsv --upstream-bp 2000 --downstream-bp 1000
```

将 `--gene-run genes` 传给新的 06H。先按链方向以 bp 整数扩展并裁剪，MAGMA 不再按 kb 二次扩展。至少 50 份有效表型，用这些材料的基因型和合格主检验 P，输出原始基因 P 值。可用 `--skip-magma` 只做重叠。表格需覆盖所声称的参考范围，不把 IRIC 别名解释作 RAP 编号，不推断物种或编号空间。

`--ricepilaf` 仅接收 MSU7 对应的已有区间全基因导出。前四列为 Chrom_ID、Start、End、Gene，后 15 列采用 [07_genes.py](07_genes.py) 中的 COLUMNS。分项必须是非负整数，必须覆盖区间内全部基因。缺行、真零、没有参考基因和未提供分开表示。这里不查询在线或私有库，不生成缺少依据的综合候选排名。

## 验收

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest -v tests.test_association tests.test_secondary tests.test_interaction' run "$repo"
```

06H 的 summary.tsv、loci.tsv、support.tsv、models.tsv、interaction.tsv 和 sources.tsv 分别登记性状、区间、补充支持、模型范围、互作与来源。不传入的可选结果不会从其他目录补取。
