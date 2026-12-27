# 02 · 输入整理和交接

**判定目标**　参考坐标、分型和测量值都能追溯到原件，每个原始样本在交接表中出现一次。保留所有材料和原始测量列，不筛选、不合并环境、不估算缺失值。

## 独立运行

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

第一次试用可在全新位置准备模拟材料。示例的参考编号为 refA，面板编号为 lines，研究编号为 measure。换批次时改为自己的声明编号。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/tests/make_demo.py" "$data"
```

依次执行四个独立命令。02C 也可先单独做。某步报错时保留原输出，解决输入问题后换新版本号并明确传入下游。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/02_inputs/01_reference.py" "$data" refA r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/02_inputs/02_genotype.py" "$data" lines r1 --reference-run r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/02_inputs/03_phenotype.py" "$data" measure r1
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/02_inputs/04_match.py" "$data" measure r1 --reference-run r1 --panel-run r1 --trait-run r1
```

## 声明和格式

下面的目录位于数据根目录。请先用模拟生成器查看可直接编辑的配置与列名示例。所有文件名均为相对路径。拒绝跨目录、软链接、未声明键和歧义编号。

| 位置 | 必需文件与主要约定 |
|---|---|
| `references/<ref>/` | `reference.yaml` 声明 reference_id、assembly、nuclear_chromosomes、fasta、fai 和 chromosome_map。未压缩的 DNA FASTA、同名 .fai、无表头的两列映射表，参考序列名与内部编号 1 至 N。额外序列不进入面板 |
| `panels/<panel>/` | `panel.yaml` 声明 panel_id、reference_id、genotypes.file、genotypes.index。可选 aliases 为 VCF 名到参考名的一对一字典。原件放 `02_inputs/raw/`。支持压缩 VCF 及 TBI 或 CSI，也支持 BCF 及 CSI |
| `panels/<panel>/02_inputs/` | `samples.tsv` 表头为 Sample_ID、Name、Subspecies、Source、Batch。编号必填，其他值可空 |
| `studies/<study>/` | `study.yaml` 声明 study_id、panel_id、reference_id、multi_min_observed 和 phenotypes。后者包含 file、worksheet、header_row 与 id_column。文件放 `02_inputs/raw/`。表头行号从 1 起，只有 Excel 需要工作表名，其余用 null |
| `studies/<study>/02_inputs/` | `traits.tsv` 每行登记一个测量列。表头与枚举见 [字段定义](../common/tables.py)。Missing_Codes 填字面 JSON 字符串数组，如 `["NA","#N/A"]`，零值由 Zero_Policy 单独管理 |

样本与性状声明为 UTF-8 字面 TSV。宽表用一个文本 ID 列和已声明的测量列。Excel 编号须以文本存储。保留 001 与 1 的区别。无法唯一确定 ID、含首尾空格、同一材料多行或未声明列时停止，需在独立副本明确记录键。TSV 和 CSV 的记录号包括表头。输出表采用标准 TSV 引号转义，应用程序应按文本读取，尤其不要把原始公式或异常文本作为指令执行。

## 验收结果

| 步骤和结果目录 | 必查产物与解释 |
|---|---|
| 02A · 参考目录下 `02A_r1` | sequences.tsv 中每条序列与 FAI 全长、行宽和偏移核对。完整回读不等同于核实外部组装的出处 |
| 02B · 面板 02_inputs 下 `02B_r1` | vcf_samples.tsv、chromosomes.tsv。顺序读取所有位点，按实际序列的首、中、末抽查索引和 REF。不能证明未抽查位置的索引正确。可缺 DP、GQ 和 AD，状态另列 |
| 02C · 研究 02_inputs 下 `02C_r1` | phenotypes.tsv、trait_dictionary.tsv、issues.tsv。公式保留原文，Excel 错误和缺失码分别登记。保留未知单位和方向。原件保留单元格样式，输出表保留值和来源行号 |
| 02D · 研究 02_inputs 下 `02D_r1` | sample_map.tsv、issues.tsv 与 inputs.tsv。优先按 VCF 顺序登记三张表的并集。没有交集时允许交付各自的清单，禁止关联分析 |

每步先看 report.md。命令成功且交接清单完整，才可以向下一步传递。inputs.tsv 使用项目相对路径和内容标识防止同名同大小的文件串批。该保护会在 02B 登记、02D 交接和 03 取用时分别完整读取原始变异文件，需计入大文件 I/O 成本。首次来源仍须由数据提供者确认。检查期间保持输入静态。

在 01 的 analysis 环境从源码根目录运行 `python -B -E -s -m unittest -v tests.test_inputs`。测试只在临时目录创建模拟项目。
