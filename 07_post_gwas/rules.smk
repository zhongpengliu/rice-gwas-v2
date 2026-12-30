# 按配置安排 07A–07I。各步骤完成后以 inputs.tsv 交付。不会补算 02–06。
from common.post import CONSENSUS_FILES, ROBUSTNESS_FILES, DELIVERY_FILES

rule post_gwas:
    message: "07   核对本次选择的分析结果"
    input: required(*POST)


rule post_magma:
    message: "07A  MAGMA 基因检验 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07A")
    output: plan.outputs("07A","gene_loc.tsv magma_genes.tsv.gz summary.tsv")
    params: args=lambda wc: arguments("07A"), logfile=lambda wc: joblog("07A")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07A_magma.py {params.args:q} --jobs {threads}"


rule post_consensus:
    message: "07B  多模型区间整合 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07B")
    output: plan.outputs("07B"," ".join(CONSENSUS_FILES.values()))
    params: args=lambda wc: arguments("07B"), logfile=lambda wc: joblog("07B")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07B_consensus.py {params.args:q} --jobs {threads}"


rule post_finemap:
    message: "07C  配套精细定位与复核 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07C")
    output: plan.outputs("07C","susie_summary.tsv susie_pips.tsv.gz credible_sets.tsv depth_audit.tsv complete_case.tsv split_conditional.tsv")
    params: args=lambda wc: arguments("07C"), logfile=lambda wc: joblog("07C")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07C_finemap.py {params.args:q} --jobs {threads}"


rule post_functional:
    message: "07D  功能后果和生物学证据 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07D")
    output: plan.outputs("07D","functional_variants.tsv.gz ricepilaf_scores.tsv ricepilaf_ties.tsv window_qc.tsv")
    params: args=lambda wc: arguments("07D"), logfile=lambda wc: joblog("07D")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07D_functional.py {params.args:q} --jobs {threads}"


rule post_prioritize:
    message: "07E  候选基因排序 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07E")
    output: plan.outputs("07E","all_genes.tsv.gz top_candidates.tsv cutoff_ties.tsv gene_id_mapping.tsv")
    params: args=lambda wc: arguments("07E"), logfile=lambda wc: joblog("07E")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07E_prioritize.py {params.args:q} --jobs {threads}"


rule post_haplotype:
    message: "07F  单倍型与深度复核 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07F")
    output: plan.outputs("07F","haplotypes_stratified.tsv haplotype_contrasts.tsv missingness_audit.tsv depth_diagnostics.tsv candidate_pairs.tsv")
    params: args=lambda wc: arguments("07F"), logfile=lambda wc: joblog("07F")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07F_haplotype.py {params.args:q} --jobs {threads}"


rule post_correction:
    message: "07G  性状、批次与计划校正 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07G")
    output: plan.outputs("07G","candidates_corrected.tsv trait_coverage.tsv")
    params: args=lambda wc: arguments("07G"), logfile=lambda wc: joblog("07G")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07G_correction.py {params.args:q} --jobs {threads}"


rule post_robustness:
    message: "07H  固定区间稳健性 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07H")
    output: plan.outputs("07H"," ".join(ROBUSTNESS_FILES.values()))
    params: args=lambda wc: arguments("07H"), logfile=lambda wc: joblog("07H")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07H_robustness.py {params.args:q} --jobs {threads}"


rule post_delivery:
    message: "07I  研究报告与图表 · {params.args[1]} / {params.args[2]} · {threads} 核"
    input: required("07I")
    output: plan.outputs("07I"," ".join(DELIVERY_FILES.values()))
    params: args=lambda wc: arguments("07I"), logfile=lambda wc: joblog("07I")
    shell: "{analysis:q} {base:q}/07_post_gwas/scripts/07I_delivery.py {params.args:q} --jobs {threads}"
