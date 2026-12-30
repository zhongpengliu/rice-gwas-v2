# 03 只接收 02B 的基因型面板。每步的输入由上一步 inputs.tsv 确定。
rule genotype_qc:
    message: "03   核对本模块五步交付文件"
    input: required("03A","03B","03C","03D","03E")


rule qc_calls:
    message: "03A  屏蔽低质量分型  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核，最多并行 {threads} 条染色体"
    input: required("03A")
    output: plan.outputs("03A", "calls.tsv")
    params: args=lambda wc: arguments("03A"), logfile=lambda wc: joblog("03A")
    shell: "{analysis:q} {base:q}/03_genotype_qc/scripts/03A_calls.py {params.args:q} --jobs {threads}"


rule qc_samples:
    message: "03B  评估样本缺失率、杂合率和相似性  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核，最多并行 {threads} 条染色体"
    input: required("03B")
    output: plan.outputs("03B", "samples.tsv review.tsv pairs.tsv.gz")
    params: args=lambda wc: arguments("03B"), logfile=lambda wc: joblog("03B")
    shell: "{analysis:q} {base:q}/03_genotype_qc/scripts/03B_samples.py {params.args:q} --jobs {threads}"


rule qc_select:
    message: "03C  生成样本去留名单  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("03C")
    output: plan.outputs("03C", "decisions.tsv keep.txt")
    params: args=lambda wc: arguments("03C"), logfile=lambda wc: joblog("03C")
    shell: "{analysis:q} {base:q}/03_genotype_qc/scripts/03C_select.py {params.args:q}"


# 每条并行任务需要两个核，分别读取和统计。
def site_jobs(wildcards, threads):
    if threads < 2:
        raise WorkflowError("03D 至少需要两个核")
    return threads // 2


rule qc_sites:
    message: "03D  在保留的材料中筛选 SNP  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核，最多并行 {params.jobs} 条染色体"
    input: required("03D")
    output: plan.outputs("03D", "sites.tsv.gz keep_sites.tsv.gz chromosomes.tsv sensitivity.tsv")
    params: args=lambda wc: arguments("03D"), logfile=lambda wc: joblog("03D"), jobs=site_jobs
    shell: "{analysis:q} {base:q}/03_genotype_qc/scripts/03D_sites.py {params.args:q} --jobs {params.jobs}"


rule qc_export:
    message: "03E  导出并核对 VCF 和 PLINK  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("03E")
    output: plan.outputs("03E", "panel.vcf.gz panel.vcf.gz.csi panel.bed panel.bim panel.fam format_check.tsv")
    params: args=lambda wc: arguments("03E"), logfile=lambda wc: joblog("03E")
    shell: "{analysis:q} {base:q}/03_genotype_qc/scripts/03E_export.py {params.args:q}"
