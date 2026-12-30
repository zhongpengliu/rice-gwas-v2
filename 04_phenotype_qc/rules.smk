# 04 只接收已登记批次。每步在指定研究下生成新目录。
rule phenotype_qc:
    message: "04   核对表型矩阵及性状用途"
    input: required("04A","04B","04C","04D")


rule pheno_clean:
    message: "04A  清理测量值  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("04A")
    output: plan.outputs("04A", "clean.tsv changes.tsv trait_plan.tsv")
    params: args=lambda wc: arguments("04A"), logfile=lambda wc: joblog("04A")
    shell: "{analysis:q} {base:q}/04_phenotype_qc/scripts/04A_clean.py {params.args:q}"


rule pheno_assess:
    message: "04B  评价测量列和环境  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("04B")
    output: plan.outputs("04B", "columns.tsv review.tsv distribution.pdf")
    params: args=lambda wc: arguments("04B"), logfile=lambda wc: joblog("04B")
    shell: "{analysis:q} {base:q}/04_phenotype_qc/scripts/04B_assess.py {params.args:q} --jobs {threads}"


# R 只负责估计。common/phenotype.py 复用相同的输入、交接和错误处理。
rule pheno_estimate:
    message: "04C  构建分析性状  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("04C")
    output: plan.outputs("04C", "estimates.tsv models.tsv sources.tsv")
    params: args=lambda wc: arguments("04C"), logfile=lambda wc: joblog("04C")
    shell: "{analysis:q} {base:q}/common/phenotype.py {params.args:q} --jobs {threads} --model {base:q}/04_phenotype_qc/scripts/04C_estimate.R"


rule pheno_export:
    message: "04D  导出主分析及敏感性表型  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("04D")
    output: plan.outputs("04D", "traits.tsv sensitivity.tsv trait_status.tsv")
    params: args=lambda wc: arguments("04D"), logfile=lambda wc: joblog("04D")
    shell: "{analysis:q} {base:q}/04_phenotype_qc/scripts/04D_export.py {params.args:q}"
