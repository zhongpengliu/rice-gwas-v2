# 05 群体结构和可复用的面板

同一批材料换表型时可沿用 05。换样本、参考或主标记集合则要重做。全程不读性状，材料顺序以 [03C](../03_genotype_qc/README.md) 的 FAM 为准。目录为 panels/lines/05_population/。

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/05_population/01_structure.py" "$data" lines r1 --panel-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/05_population/02_ancestry.py" "$data" lines r1 --structure-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/05_population/03_release.py" "$data" lines r1 --structure-run r1 --ancestry-run r1 --standalone
```

| 阶段 | 工作及检查 | 用于验收的文件 |
|---|---|---|
| 05A | 按[配置](../../config/genotype.yaml)用 PLINK 剪枝，逐位点核对剂量、等位和顺序。在核心子集上计算 PC，默认计算 10 列，使用前 4 列。检查列正交和满秩条件。GEMMA -gk 2 使用全体主位点，核对实测数量、中心化、对称与半正定。 | pruning.tsv、covariates.tsv、kinship_ids.tsv、K.sXX.txt |
| 05B | ADMIXTURE 核心标记五折交叉验证。默认种子 2026，K 为 2 至 6，在收敛并核对 Q、P 的前提下按 CV 最小值选取。并列取较小 K。最大比例不足 0.60 或并列最高归 MIXED。 | cv.tsv、panel.tsv、各 K 原始日志 |
| 05C | 核对交接来源和 ID 顺序。PopLDdecay 按程序默认位点规则计算 500 kb 内的 LD，按实际 SNP 对数加权合并为 1 kb 区段。缺少有效对时不估计衰减。 | ld.tsv、ld_summary.tsv、inputs.tsv |

核心剪枝 50/10/0.2，稀疏 100/50/0.1，密集 100/50/0.3，参考有效标记数 50/10/0.5。前两项单位是 SNP 个数，第三项为 r²。稀疏集超过上限时按种子无放回抽取。参考有效标记数供对照。05A 可用 `--config` 单独更改 pruning 和 population，已用于 03 的质控规则不可借此更改。

亚种与祖源始终分列。至少两个已知群体时比较已知标签，未标记材料只进全体汇总。否则整批改用非混合的推断分组，无法分组时保留明确的不可用状态。CV 最低点受预设 K 范围与种子影响。不能据此确认自然群体数或材料身份。

05B 可显式 `--skip-ancestry`，05C 可显式 `--skip-ld`。两项都会留下实际范围。示例的 `--standalone` 另存 06 需要的衍生文件，只需移动完整 05C 目录、保持数据根下的相对路径。省略这个选项能节约存储，需保留原交接目录。两种形式都须与 04 的面板、参考来源核对。原始测序数据和完整上游审计记录不在 05C 独立副本内。

## 模拟验收

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest -v tests.test_population' run "$repo"
```
