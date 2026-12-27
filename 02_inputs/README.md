# 02　输入管理

[返回项目](../README.md) · [参考](reference.py) · [面板](genotype.py) · [表型](phenotype.py) · [匹配](match.py)

每次只处理一个对象的一个版本。02B 依赖 02A，02C 可以独立运行，02D 明确指定 02B 和 02C 并从 02B 继承参考版本。换同面板的一批新表型，只需另建研究并分别执行 02C 和 02D。

## 数据怎么放

```text
rice_data/
├── references/Ref/
│   ├── reference.yaml
│   ├── genome.fa
│   ├── genome.fa.fai
│   ├── chrom_map.tsv
│   └── 02A_r1/                 sequences.tsv
├── panels/Panel/
│   ├── panel.yaml
│   ├── samples.tsv             可选
│   ├── raw/lines.vcf.gz
│   ├── raw/lines.vcf.gz.tbi
│   └── 02B_r1/                 samples.tsv, chromosomes.tsv
└── studies/Study/
    ├── study.yaml
    ├── traits.tsv              可选
    ├── raw/values.xlsx
    ├── 02C_r1/                 phenotypes.tsv, traits.tsv, issues.tsv
    └── 02D_r1/                 sample_map.tsv, issues.tsv
```

输出目录由程序新建。每个输出目录另含 `report.md` 和 `inputs.tsv`。相同文件名在上层表示原始输入，在输出目录中表示本次登记结果。所有 YAML 文件使用 UTF-8。项目、面板、研究和运行编号使用英文字母、数字、点、下划线、短横线，以字母或数字起始。输入文件路径相对于所在资源目录，禁止绝对路径、软链接或向上跳转。

## 02A　参考

`./gwas 02A Ref r1`

```yaml
assembly: Demo
fasta: genome.fa
chromosome_map: chrom_map.tsv
nuclear_chromosomes: 2
```

提供未压缩的 FASTA、同名五列 FAI 和无表头的两列制表符映射表。下面是两条目标序列的例子。

```text
scaf-A	1
alt2	2
```

逐序列检查名称、DNA 字符、长度和 FAI 中的字节位置及行宽，再按现有 FAI 全长回读。目标编号必须一一覆盖 1 至声明数量。其他序列保留记录，Chrom_ID 为空。序列之间的空行计入 Blank_Separators，序列内部空行会停止。查看 `sequences.tsv`，长度单位为 bp。此步不使用 GFF 或其他注释。

## 02B　面板

`./gwas 02B Panel r1 --ref Ref@r1`

```yaml
genotype: raw/lines.vcf.gz
samples: samples.tsv
aliases:
  lg01: scaf-A
```

- 接受已排序、按染色体连续存放的 BGZF VCF.gz 配 TBI 或 CSI，以及 BCF 配 CSI。程序不创建或替换索引。若两个 VCF 索引并存，增加 `index: raw/lines.vcf.gz.tbi` 或指定相应 CSI。
- 别名从 VCF 序列名指向 FASTA 序列名。名称相同时可省略 aliases。纯数字名请加引号。每个目标序列应在表头中声明一次。无记录的序列标为 NO_RECORDS，所有目标序列均无记录则停止。
- `samples.tsv` 只要求 Sample_ID，另可包含 Name、Subspecies、Source、Batch。列顺序不限，编号必须唯一。不提供时省略 samples 键并不放入默认表。已显式填写路径但文件不存在则停止。
- 顺序检查全部记录的坐标、REF、GT 字段和样本列数，汇总 DP、GQ、AD 的存在情况。索引验证取每条序列首条、物理中点及以后首条、末条，重复记录只算一次。此处不判断每个样本的分型质量，索引抽查也不等于检查全部索引位置。

查看 `chromosomes.tsv` 的 Records、Probes 和 Index_Status。输出 `samples.tsv` 先按 VCF 顺序列出所有样本，再追加元数据独有 ID，其 VCF_Order 为空。Metadata_Status 记录能否找到元数据行。可选字段未提供时留空。

## 02C　表型

`./gwas 02C Study r1`

```yaml
phenotype: raw/values.xlsx
worksheet: Sheet1
header_row: 2
id_column: 样本
metadata_columns: [编号, 材料名]
```

只接收宽表，每个已编号样本一行。Excel 需要指定工作表，CSV 或 TSV 不设 worksheet。header_row 默认为 1，文本文件用逻辑记录号，Excel 用实际行号。最简文本表只需 phenotype 和 id_column。Excel 的编号、列名必须用文本保存，数值型 ID 可能已经丢失前导零，程序会停止。

除 ID 和明示的材料信息列外，其余列都是测量列。若第 4 列确为无表头的材料信息，可加 `unnamed_metadata_positions: [4]`。只接受确实无表头的位置，列号从 1 起。若来源明确规定 ID 列中的 NA 代表无编号，可加 `unassigned_ids: ["NA"]`。该声明不影响测量格，默认 NA 也可以是合法样本名。无编号行在 issues.tsv 中按行号和原始 ID 单列，可回查原件，不会生成虚构编号。

| 产物 | 核对重点 |
|---|---|
| phenotypes.tsv | Sample_ID、Source_Row 后按原顺序保留测量列和原值 |
| traits.tsv | Source_Column、Name_CN、Name_EN、Unit、Year、Environment |
| issues.tsv | 来源行、ID、列名、地址、原始值、存储类型和原因 |

可选字典默认读 `traits.tsv`，也可用 `traits` 指定路径。只要求 Source_Column。缺列、未说明的字段和没有字典时的描述都填 UNKNOWN。主键重复、原表找不到对应列、含未知表头均停止。

XLSX 采用工作表 XML 的存储值，不依赖显示格式，不把数字转成浮点数再导出。日期格式的数字也保留存储的序列值。原始工作簿仍是格式、批注和无编号行内容的依据。分隔文本按标准 CSV 引号规则处理。导出 TSV 是原始数据，含公式等内容的表请按文本读取，避免表格软件自动执行或改写。

- EXCEL_ERROR、TEXT、NUMERIC_TEXT、EMPTY、ZERO、BOOLEAN、DATE 分别记录错误格、文本、存为文本的数字、空白、数值零、布尔和显式日期。普通公式按原文登记 FORMULA_UNEVALUATED，不执行，无法可靠还原的共享或数组公式停止。
- NO_SAMPLE_ID 和 BLANK_ROW 是行级原因。不同于可按编号追溯的测量格。空白、零和文本都不在 02 自动转换成统计缺失。
- Trait_ID、Method、Scale、Direction、Planned_Role、Zero_Policy、Missing_Codes 留给未来 04，02 无需填写或决定这些内容。

## 02D　对应关系

`./gwas 02D Study r1 --panel Panel@r1 --phenotype r1`

使用未经裁剪或模糊转换的完整文本编号。001 和 1 分开，大小写不同也分开。VCF、样本资料或表型各自有重复 ID 时，不按行序猜测。若无编号标记与真实 VCF 样本冲突则停止。

`sample_map.tsv` 保留所有明确编号的并集。先按 VCF_Order 排列，再列表型独有和元数据独有编号。Phenotype_Row 指向原始输入，Match_Status 只取 MATCH、GENOTYPE_ONLY、PHENOTYPE_ONLY、METADATA_ONLY。缺元数据时另在 `issues.tsv` 中标记 NO_METADATA。无交集时输出对照清单并标明 LIMITED，此时不能联合分析。MATCH 仅代表 ID 对应，不能证明生物学身份或数据质量。

## 如何判断完成

先看退出码和报告，再查交接表。只有成功完成的步骤会交付 `inputs.tsv`。交接时复核版本、所属对象、相对路径、大小和内容标识，用于发现同名同大小文件被替换的情况。读取大文件需要相应 I/O。没有另外的校验文件。请保留每批的原始输入和配置。更换原始资料应新建资源或研究目录，禁止改写在用批次。

## 直接调用单个脚本

统一入口不承担分析逻辑。以单独整理新研究的表型为例，直接调用时需明确设置同样的软件和数据路径。

```bash
repo="$PWD"
pixi=/path/to/.pixi/bin/pixi
soft=/path/to/installed/01_software
data=/path/to/rice_data
"$pixi" run --manifest-path "$soft/pixi.toml" --as-is --offline --no-config --clean-env -e analysis \
  "$soft/.pixi/envs/analysis/bin/python" -I -B "$repo/02_inputs/phenotype.py" "$data" Study r1
```

其他脚本的参数顺序也为数据根、对象编号、输出版本，再接对应的选项。以上两种调用任选其一。
