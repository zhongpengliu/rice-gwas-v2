# 02A → 02B，与 02C 汇合到 02D。每个脚本最后交付 inputs.tsv。
rule inputs:
    message: "02   汇总参考、基因型、表型和样本对应关系"
    input: required("02A","02B","02C","02D",*(["02E"] if annotations["enabled"] else []))


rule input_reference:
    message: "02A  检查参考序列、索引和染色体映射  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("02A")
    output: plan.outputs("02A", "sequences.tsv")
    params: args=lambda wc: arguments("02A"), logfile=lambda wc: joblog("02A")
    shell: "{analysis:q} {base:q}/02_inputs/scripts/reference.py {params.args:q}"


rule input_panel:
    message: "02B  核对基因型面板及样本顺序  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("02B")
    output: plan.outputs("02B", "samples.tsv chromosomes.tsv")
    params: args=lambda wc: arguments("02B"), logfile=lambda wc: joblog("02B")
    shell: "{analysis:q} {base:q}/02_inputs/scripts/genotype.py {params.args:q}"


rule input_traits:
    message: "02C  整理原始表型和性状字典  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("02C")
    output: plan.outputs("02C", "phenotypes.tsv traits.tsv issues.tsv")
    params: args=lambda wc: arguments("02C"), logfile=lambda wc: joblog("02C")
    shell: "{analysis:q} {base:q}/02_inputs/scripts/phenotype.py {params.args:q}"


rule input_match:
    message: "02D  按样本编号匹配基因型和表型  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("02D")
    output: plan.outputs("02D", "sample_map.tsv issues.tsv")
    params: args=lambda wc: arguments("02D"), logfile=lambda wc: joblog("02D")
    shell: "{analysis:q} {base:q}/02_inputs/scripts/match.py {params.args:q}"


rule input_annotations:
    message: "02E  核对独立声明的注释资源  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("02E")
    output: plan.outputs("02E", "annotations.tsv compatibility.tsv")
    params: args=lambda wc: arguments("02E"), logfile=lambda wc: joblog("02E")
    shell: "{analysis:q} {base:q}/02_inputs/scripts/annotations.py {params.args:q}"
