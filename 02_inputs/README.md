# 02　输入管理

[返回项目](../README.md) · [参考](scripts/reference.py) · [面板](scripts/genotype.py) · [表型](scripts/phenotype.py) · [匹配](scripts/match.py) · [注释](scripts/annotations.py)

在项目根目录执行 `source activate.sh`，用 `snakemake inputs -n` 预览，确认后用 `snakemake inputs` 运行已选步骤。默认执行 02A–02D，02E 按需启用。单独指定一步时需要已有上游交付。编号、开关和批次从项目根目录的 `project.yaml` 读取。

02B 依赖 02A，02C 可以独立运行，02D 明确指定 02B 和 02C 并从 02B 继承参考版本。换同面板的一批新表型，只需另建研究并分别执行 02C 和 02D。

## 数据怎么放

```text
rice_data/
├── references/Ref/
│   ├── reference.yaml
│   ├── genome.fa
│   ├── genome.fa.fai
│   ├── chrom_map.tsv
│   ├── 02A_r1/                 sequences.tsv
│   ├── annotations.yaml        可选，独立的注释声明
│   └── 02E_r1/                 annotations.tsv, compatibility.tsv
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

`snakemake input_reference`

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

`snakemake input_panel`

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

`snakemake input_traits`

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
- Trait_ID、Method、Scale、Direction、Planned_Role、Zero_Policy、Missing_Codes 由 04 负责，02 无需填写或决定这些内容。

## 02D　对应关系

`snakemake input_match`

使用未经裁剪或模糊转换的完整文本编号。001 和 1 分开，大小写不同也分开。VCF、样本资料或表型各自有重复 ID 时，不按行序猜测。若无编号标记与真实 VCF 样本冲突则停止。

`sample_map.tsv` 保留所有明确编号的并集。先按 VCF_Order 排列，再列表型独有和元数据独有编号。Phenotype_Row 指向原始输入，Match_Status 只取 MATCH、GENOTYPE_ONLY、PHENOTYPE_ONLY、METADATA_ONLY。缺元数据时另在 `issues.tsv` 中标记 NO_METADATA。无交集时输出对照清单并标明 LIMITED，此时不能联合分析。MATCH 仅代表 ID 对应，不能证明生物学身份或数据质量。

## 02E　外部注释登记（可选）

使用 `snakemake input_annotations -n` 预览，确认后执行 `snakemake input_annotations`。此目标只读已完成的 02A。若整模块也要登记注释，在 `project.yaml` 设置 `annotations: {enabled: true, manifest: annotations.yaml}`。

在 `references/<ref>/annotations.yaml` 声明已准备好的文件，所有路径相对同一参考目录。只需 GFF3 时，前两行足够。序列名与 FASTA 不同时，在对应资源的 `aliases` 中把来源名称映射到 FASTA 原名。

```yaml
assembly: Demo
gff3: annotation/genes.gff3
aliases: {LG1: scaf-A}
known_genes: {path: genes.tsv, assembly: Demo, version: "2026", id_column: Gene_ID}
snpeff: {path: db/snpEffectPredictor.bin, assembly: Demo, version: "5.2a"}
ricepilaf:
  path: db/genes.sqlite
  assembly: Demo
  version: "2026"
  aliases: {Chr01: scaf-A}
```

核对 `annotations.tsv` 的基因 ID、来源序列、参考序列、核染色体编号、起止坐标和链方向。逐行检查 GFF3 或 gzip GFF3 的坐标，仅提取 `gene` 记录，使用 1 基闭区间。表内非核序列的 Chrom_ID 为空。保留原始基因模型。

在 `compatibility.tsv` 查看各项独立状态。

- 已知基因表用 TSV，默认按 `Gene_ID` 字段精确匹配。部分匹配报告分子与分母，并标 `UNVERIFIED`。
- SnpEff 登记现成预测库。需要核对来源时，在 snpeff 下提供建库时的 `fasta_sha256` 与 `gff3_sha256`。二者匹配记 `SOURCE_MATCH`，缺少依据时记 `UNVERIFIED`。实际软件运行能力另验。
- RicePilaf 登记其 SQLite 基因索引，读取 `features` 的 `id, seqid, start, end, featuretype`。核基因 ID 和坐标全部匹配，组装与版本已声明才标 `COMPATIBLE_4D`。覆盖不全或缺少版本等证据时标 `UNVERIFIED`，暂停评分。未配置记 `DISABLED_3D`，功能后果仍需另行核对。
- 组装、编号或坐标冲突报 `CONFLICT_STOP`。显式声明的文件缺失或有错误时停止。核验通过后从 `inputs.tsv` 追溯原始声明、02A 和资源内容。

换库时另存声明，例如 `annotations_r2.yaml`，更新 `annotations.manifest` 和 `runs.02E`。保留旧声明与资源，继续复用同一组装的 02A。

## 如何判断完成

先看退出码和报告，再查交接表。只有成功完成的步骤会交付 `inputs.tsv`。交接时复核版本、所属对象、相对路径、大小和内容标识，用于发现同名同大小文件被替换的情况。读取大文件需要相应 I/O。没有另外的校验文件。请保留每批的原始输入和配置。更换原始资料应新建资源或研究目录，禁止改写在用批次。

## 为 07D 准备注释

只有基因坐标的声明可用于相应的区间分析。07D 还要求已有、与参考匹配的 SnpEff 预测库。M4 不修改 GFF3，不修复相位。模拟验收样例在 `Final/Bench/references/Plant/annotations_rich.yaml`。以下路径相对于该参考目录，版本和来源标识从实际建库记录填写。

~~~yaml
assembly: assembly_id
gff3: annotation/genes.gff3
gene_map: annotation/id_pairs.tsv
snpeff:
  path: snpeff/snpEffectPredictor.bin
  sequence: snpeff/sequence.bin
  assembly: assembly_id
  version: "5.2a"
  fasta_sha256: "<建库用 FASTA 的 SHA-256>"
  gff3_sha256: "<建库用 GFF3 的 SHA-256>"
ricepilaf:
  path: app_data/annotations/Nb/IRGSPMSU.gff.db
  app_data: app_data
  assembly: assembly_id
  version: "<配套资源版本>"
  network: OS-CX
  algorithm: clusterone
  module_size: 30
~~~

- `sequence` 仅在该数据库带独立的序列文件时登记。`aliases` 从资源中的序列名映射到 02A 参考序列名，可对 GFF3、SnpEff、RicePilaf 分别指定。别名只解决命名差别，不转换组装坐标。
- `gene_map` 可省略。提供时为带表头的 TSV，每行一对 `Gene_ID` 和 `Alternate_ID`。歧义不回填。`known_genes` 是可选的已知基因表，只有核验匹配的记录才可用于重叠标记。
- 使用三维时可省略整个 `ricepilaf` 字段。使用四维时需提供来源可信的完整原生 `app_data`，其中含软件读取的 Python 序列化文件。单个 SQLite 索引不能评分。查看 `compatibility.tsv` 中 `snpeff=SOURCE_MATCH`，四维另需 `ricepilaf=COMPATIBLE_4D` 和 `ricepilaf_scoring=REGISTERED`。运行时会核对每个窗口和分项结果。
