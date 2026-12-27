# 02–07 模拟验收

目的在于验证数据交接、统计输出和坏输入处理。测试在独立临时目录启动真实命令行，生产命令不会自动串联步骤。没有真实材料、参考数据库或固定研究批次作为验收基准。

在已安装的 Linux x86-64 Pixi 工作区，按 [01](../01_software/README.md) 确认运行环境。测试从仓库根目录启动。若软件和代码分开部署，manifest 应指向实际安装的清单。启动器在 $HOME/.pixi/bin/pixi。测试使用 2 个 CPU，完整套件建议申请至少 8 GiB 内存，单项也可按各模块 README 分开运行。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest discover -v -s tests -t .' run "$repo"
```

| 测试 | 验收内容 |
|---|---|
| [输入](test_inputs.py) | VCF/TBI、VCF/CSI、BCF/CSI，多种工作表与分隔符，参考别名、顺序、索引、截断、重复及零交集 |
| [基因型](test_genotype.py) | 半缺失、质量未记录、跨阈值、共同位点不足、相似材料、过期复核、真实 PLINK 与模拟真值逐格回读 |
| [表型](test_phenotype.py) | 原值、单位、零值、序号、偏移、倒数、成组异常、单列、固定与随机环境 REML、边界拟合和失败隔离 |
| [群体](test_population.py) | 独立重算标准化亲缘、剪枝、CV、无群体标签、跳过选项、独立移动及同长替换 |
| [主关联](test_association.py) | 植入效应、反复拟合和分片合并、错序与缺片、坐标裁剪、LD、条件检验、SuSiE-inf、区间频率和无信号 |
| [补充模型](test_secondary.py) | 两种 EMMAX、rMVP MLM 与 FarmCPU、BLINK、MLMM、BLUPmrMLM、MAGMA、外部 RicePilaf 分项、复核证据与计划一致性 |
| [互作](test_interaction.py) | 使用带结构的对照与不收敛对照，核实 REMMAX 配对分母、候选、无效状态和汇总 |
| [离线报告](test_delivery.py) | 报告可迁移、方法与页面相符、拒绝混算历史用量、来源文本安全、空结果、角色和历史集合变化 |
| [替换批次](test_transfer.py) | 同时更换材料 ID、参考、面板、研究、性状、环境和目录名称。两个独立研究复用面板，另测同名同大小的来源替换 |

## 怎么解释通过

一次合格运行应无 FAIL、ERROR 或跳过。某些输入被故意设计为失败，测试会核实软件明确拒绝该输入。没有通过削弱阈值或强制收敛使这些数据进入正式结果。小型模拟可以检查程序和统计接口，不能验证大规模性能、未知单位、材料来源或其他群体上阈值的适用性。

验证新研究先看 [02 输入要求](../workflow/02_inputs/README.md)。不会根据编号猜测同一材料，也不会自动从原始 GFF 提取或修订坐标。基因证据为选配。RicePilaf 只检查外部提供的完整分项表与坐标关系。未调用线上查询或重新计算真实样本。
