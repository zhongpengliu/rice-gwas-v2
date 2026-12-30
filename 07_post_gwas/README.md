# 07I 研究交付

本步解释每条结论来自哪些数据、模型、区间和检验，哪些证据仍有局限。输入为 02A、02D、02E、03E、04D、05B、按需的 05D、声明的 06 交付及 07A–07H。入口为 `snakemake post_delivery`。使用已生成的区间、候选、P 值及 q 值。材料频率、描述性评分和图件保留原有计算方法。不会调用 GWAS、重新建区、精细定位或校正。

## 对账顺序

1. 核对发布号、来源、文件身份和唯一参数块。沿 [批次交接](../common/delivery.py) 核实 07G 对应的 06A、07E、07F 和选择计划。07H 必须直接引用当前 07B。07B–07I 均需匹配 `Fusion_Rule=v1.3.1`。相同文件名或相同区间数不能替代来源校验。
2. [证据对账](scripts/delivery_audit.py) 按 Trait_ID 检查正式设置和探索设置。完整分级要求 06B、06D 发现分支、06K、06L、06M、06H、06I 共七项正式设置，另有 06N 探索汇总。可用、未估计、零命中分别展示。每个区间的 07H 移除集合必须与正式清单完全相同。零区间性状仍核对模型记录，不能虚构移除行。
3. 用 06C 的完整显著表保留 GEMMA 主检验发现。绘制全基因组图时逐行与 06B 复核，另标记 06C 主峰。主检验采用 P ≤ α/M、P ≤ α/(M×T)。合格发现没有进入可定位窗口时，保留分型、区间或未分级原因。
4. 按性状和区间核对代表、候选优先档位、计数、基线及对照等级。窗口另按 Window_ID 核对 07B、07C、07D 的坐标和 SNP 数。按基因核对 07E 选择、07F 主检验、逐材料深度记录和 07G 候选。实际入选数可小于每区上限，也可为 0。不可估计的检验保留 NA。
5. [多位点交接](scripts/delivery_hits.py) 按 Trait_ID、Step、Variant_ID 对照 06M、06H、06I、06N 原始最终命中和 07B 附表。核对等位基因、效应、N、原始 P 或 LOD、门槛、面板与比较状态以及区域归属。06M 的正式门槛为严格小于，06I 还需入选。06N 仅限拟合可核验且最终 LOD ≥ 3 的命中。06N 不计票、不进入移除、不增加校正分母。
6. 生成 [图件](scripts/figures.py)、[两份工作簿](scripts/tables.py)、[双语方法和摘要](scripts/report_text.py) 及 [离线网页](scripts/report_web.py)。工作簿逐列逐值回读，网页逐表回读，原始多位点 TSV 按字节复制并核对。图件格式、下载链接、来源或分母不一致时停止。最后发布 `inputs.tsv`。

## 文件及读法

输出目录为 `studies/<study>/07I_<run>/`。请保留整个目录，离线打开 `index.html`。

| 文件 | 读法 |
|---|---|
| `index.html` | 页首同时显示本批交付比例和 07G 校正覆盖。切换性状只过滤表格和图件，不改报告的统计范围 |
| `figures/` | 六类图件，格式、分辨率按配置。逐模型移除图只显示正式设置。等级旁的点表示本区无该设置的命中，短横线表示无法评价 |
| `Integrated_Evidence.xlsx` | Overview 查看版本、计划、来源和分母。Primary_Hits、Primary_No_Window 追踪主检验。Lead_Audit、Regions、Single_Only、Robustness 和 Leave_One_Out 查看选点、分级与移除。Candidates 包含已入选基因及单倍型、深度、校正和验证状态 |
| `Supplementary_Tables_S1_to_S6.xlsx` | S1 性状与质控，S2 已知基因重叠，S3 候选，S4 跨性状共享和方向，S5 分组频率，S6 优先材料。只含当前展示批次，缺少方向不生成排名 |
| `supplementary_hits.tsv` | 与 07B 原件同内容。综合表中的 Supplementary_Hits 提供完整行，Comparison_Coverage 逐性状和模型核对六类行数。Unique_Confirmed、Panel_Limited_Full、BLUPmrMLM_Hits 为可重叠的查看子集，禁止相加作为新分母 |
| `Methods_CN_EN.md`、`report.md`、`inputs.tsv` | 查双语方法、实际模型与阈值、异常原因、软件版本和来源。交接表包含本步所有产物与直接来源 |

综合工作簿每张数据表最多容纳 1,048,575 条记录，另留一行表头。超出时自动续表，Sheet_Index 标记来源及记录范围。超过 Excel 单元格容量的文字按来源表、原始行、字段和顺序拆到 Long_Values。单元格中保留索引，原始 TSV 始终完整。不得靠截取前若干条消除超限。

## 如何避免误读

- `SHARED` 表示至少一个正式对照在同位点命中。`UNIQUE_CONFIRMED` 要求所有正式对照均有效且未命中。两者的 Unique_Hit 分别为 0、1。仅面板、位点、模型或多类限制时分别记 `PANEL_LIMITED`、`QC_LIMITED`、`MODEL_UNAVAILABLE`、`MIXED_LIMITATION`，Unique_Hit 均为 NA。
- 同区间、直接 LD 和同位点复现是不同指标。没有可比伙伴时不能推断不存在 LD 支持。未收敛的模型不能按阴性处理。07H 的 LOO_Tested 包含可比较但本区无命中的记录，LOO_With_Hit 单列实际移除合格命中的行。
- Delivery_Scope 由本批实际性状集合决定。BATCH_SUBSET 仍可能引用已覆盖全计划的校正。计划未齐时 M_Planned 与 BH_Planned 均为 NA。零候选性状计入覆盖，实际入选但检验不可估计的候选计入批次及完整计划分母。
- Tier 表达验证优先级。主效应支持、同群体复核、已知基因重叠、同材料五折表现都不能当成独立验证。本步到此停止。
