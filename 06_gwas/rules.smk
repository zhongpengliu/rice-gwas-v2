# 只在默认主线与已选扩展之间调度。单步只读取完成的上游。
rule gwas:
    message: "06   核对本批关联分析交付"
    input: required(*STEPS)


rule gwas_design:
    message: "06A  分析设计 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06A")
    output: plan.outputs("06A", "plan.tsv samples.tsv phenotypes.tsv covariates.tsv chromosomes.tsv")
    params: args=lambda wc: arguments("06A"), logfile=lambda wc: joblog("06A")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06A_design.py {params.args:q} --jobs {threads}"


rule gwas_scan:
    message: "06B  GEMMA 主检验 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06B")
    output: plan.outputs("06B", "summary.tsv")
    params: args=lambda wc: arguments("06B"), logfile=lambda wc: joblog("06B")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06B_scan.py {params.args:q} --jobs {threads}"


rule gwas_report:
    message: "06C  主峰与图表 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06C")
    output: plan.outputs("06C", "summary.tsv hits.tsv leads.tsv")
    params: args=lambda wc: arguments("06C"), logfile=lambda wc: joblog("06C")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06C_report.py {params.args:q} --jobs {threads}"


rule gwas_emmax:
    message: "06D  EMMAX 加 PC · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06D")
    output: plan.outputs("06D", "branches.tsv")
    params: args=lambda wc: arguments("06D"), logfile=lambda wc: joblog("06D")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06D_emmax.py {params.args:q} --jobs {threads}"


rule gwas_conditional:
    message: "06E  局部条件分析 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06E")
    output: plan.outputs("06E", "conditional.tsv signals.tsv")
    params: args=lambda wc: arguments("06E"), logfile=lambda wc: joblog("06E")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06E_conditional.py {params.args:q} --jobs {threads}"


rule gwas_loco:
    message: "06F  逐染色体 LOCO · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06F")
    output: plan.outputs("06F", "summary.tsv chromosomes.tsv hits.tsv")
    params: args=lambda wc: arguments("06F"), logfile=lambda wc: joblog("06F")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06F_loco.py {params.args:q} --jobs {threads}"


rule gwas_groups:
    message: "06G  亚群内分析 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06G")
    output: plan.outputs("06G", "summary.tsv groups.tsv membership.tsv hits.tsv")
    params: args=lambda wc: arguments("06G"), logfile=lambda wc: joblog("06G")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06G_groups.py {params.args:q} --jobs {threads}"


rule gwas_blink:
    message: "06H  GAPIT BLINK · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06H")
    output: plan.outputs("06H", "summary.tsv markers.tsv hits.tsv")
    params: args=lambda wc: arguments("06H"), logfile=lambda wc: joblog("06H")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06H_blink.py {params.args:q} --jobs {threads}"


rule gwas_mlmm:
    message: "06I  GAPIT MLMM · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06I")
    output: plan.outputs("06I", "summary.tsv markers.tsv hits.tsv")
    params: args=lambda wc: arguments("06I"), logfile=lambda wc: joblog("06I")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06I_mlmm.py {params.args:q} --jobs {threads}"


rule gwas_pcs:
    message: "06J  PC 数量复核 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06J")
    output: plan.outputs("06J", "summary.tsv hits.tsv")
    params: args=lambda wc: arguments("06J"), logfile=lambda wc: joblog("06J")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06J_pcs.py {params.args:q} --jobs {threads}"


rule gwas_rmvp_mlm:
    message: "06K  rMVP MLM · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06K")
    output: plan.outputs("06K", "summary.tsv hits.tsv")
    params: args=lambda wc: arguments("06K"), logfile=lambda wc: joblog("06K")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06K_rmvp_mlm.py {params.args:q} --jobs {threads}"


rule gwas_emmax_k:
    message: "06L  EMMAX 仅 K · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06L")
    output: plan.outputs("06L", "summary.tsv hits.tsv")
    params: args=lambda wc: arguments("06L"), logfile=lambda wc: joblog("06L")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06L_emmax_k.py {params.args:q} --jobs {threads}"


rule gwas_farmcpu:
    message: "06M  rMVP FarmCPU · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06M")
    output: plan.outputs("06M", "summary.tsv hits.tsv iterations.tsv diagnostics.tsv")
    params: args=lambda wc: arguments("06M"), logfile=lambda wc: joblog("06M")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06M_farmcpu.py {params.args:q} --jobs {threads}"


rule gwas_blupmrmlm:
    message: "06N  BLUPmrMLM · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06N")
    output: plan.outputs("06N", "summary.tsv hits.tsv fit_audit.tsv")
    params: args=lambda wc: arguments("06N"), logfile=lambda wc: joblog("06N")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06N_blupmrmlm.py {params.args:q} --jobs {threads}"


rule gwas_remmax:
    message: "06O  REMMAX 互作 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06O")
    output: plan.outputs("06O", "summary.tsv epistasis_pairs.tsv.gz hub_audit.tsv fit_audit.tsv imputation.tsv")
    params: args=lambda wc: arguments("06O"), logfile=lambda wc: joblog("06O")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06O_remmax.py {params.args:q} --jobs {threads}"


rule gwas_bpea:
    message: "06P  BPEA 区间定界 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("06P")
    output: plan.outputs("06P", "summary.tsv intervals.tsv")
    params: args=lambda wc: arguments("06P"), logfile=lambda wc: joblog("06P")
    shell: "{analysis:q} {base:q}/06_gwas/scripts/06P_bpea.py {params.args:q} --jobs {threads}"

