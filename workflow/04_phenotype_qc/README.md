# 04 表型质控与估计

研究方先在 [02](../02_inputs/README.md) 的字典中声明来源列、环境、性状编号、尺度和用途。04 仅使用 02D 的原始面板编号、原始表型和元数据，不读取 03 的入选名单或关联结果。原表只读，数值副本保留原始面板的所有 ID。没有测量的材料为 NA，表型独有的材料只在 02D 记录。

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/04_phenotype_qc/01_observations.py" "$data" measure r1 --inputs-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/04_phenotype_qc/02_traits.py" "$data" measure r1 --observation-run r1
```

输出位于 studies/measure/04_phenotype_qc/。以下两步分别验收。要换参数，复制[表型规则](../../config/phenotype.yaml)，在 04A 加 `--config /绝对路径/新规则.yaml` 并使用新编号。

## 04A 先核实每一格

- observations.tsv 是数值副本。cells.tsv 记录原行号、列名、原值、处理和疑点。只按列声明处理空值、缺失编码和零，公式不执行。未声明文本、未核实单位等会暂缓对应性状。
- columns.tsv 按列计算全体缺失率、不同值数和有标签材料的组间平方和占比。只有一个组或标签不足时解释率为 NA，不据此淘汰。pairs.tsv 查找近重复、固定偏移和疑似倒数。默认至少 30 份重叠且相同偏移比例达到 95%，至少三种取值。
- 连续至少 5 个递增整数提示核对序号。按中位数绝对偏差标记极端值，单个尾值只提示，连续两列极端或比值异常会暂缓。范围规则须给出单位、依据和处理方式，比例关系须指定三列和容差。没有这些记录，无法仅从表格判断生物学范围、错列边界或正确公式。原始值不自动搬移或取倒数。

## 04B 再判断哪些性状能交付

| 方法 | 入选条件与结果 |
|---|---|
| SINGLE、PRECOMPUTED | 直接测量或明确声明的既有估计。缺失率 ≤ 25%，不同数值 ≥ 20，可估计时组别解释率 ≤ 0.15。原尺度保留，指定 ZSCORE 时用样本标准差标准化。单列不估计 H²。 |
| BLUP | 逐环境原尺度或标准化，缺测不补。每对环境共同观测 ≥ 30，有观测材料中至少一半有重复，材料数满足研究声明的 multi_min_observed，平均相关 ≥ 0.15。lme4 用 REML 拟合材料与环境随机截距。预先指定 fixed 时把环境作为固定效应，采用等权环境均值加材料效应。无自动改模型。 |
| 不可估计或未决 | 缺少诊断、未收敛、奇异、H² < 0.5 或有未决疑点的性状单独列示，其他合格性状照常交付。软件本身异常退出或材料换位会终止任务。 |

H² 为材料方差除以材料方差加残差方差除以有效观测次数调和均值的和。该近似值用于质量评估，模型没有分离材料与环境互作。阈值判断均用未舍入值。

trait_status.tsv 同时保留 Planned_Role 和最终 Report_Role，下游只按后者选取。traits.tsv 仅包含符合要求的 PRIMARY 和 SENSITIVITY，二者需分别分析。没有适用性状时只输出编号，06 必须停止。fit_*/ 下保留多环境输入、原始诊断和成功时的逐材料预测。

## 模拟验收

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest -v tests.test_phenotype' run "$repo"
```
