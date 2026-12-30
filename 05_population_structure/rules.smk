# 05 只依赖已交付的基因型，不调度 03 或 04。选择单步时忽略可选开关。
rule population_structure:
    message: "05   核对群体结构和亲缘关系交接"
    input: required("05A","05B","05C","05D","05E","05F","05G","05H","05I","05J")


rule pop_prune:
    message: "05A  LD 剪枝  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05A")
    output: plan.outputs("05A", "pruned.bed pruned.bim pruned.fam prune.in prune.out pruning.tsv")
    params: args=lambda wc: arguments("05A"), logfile=lambda wc: joblog("05A")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05A_prune.py {params.args:q} --jobs {threads}"


rule pop_pca:
    message: "05B  主成分分析  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05B")
    output: plan.outputs("05B", "pcs.tsv eigenvalues.tsv PCA.pdf")
    params: args=lambda wc: arguments("05B"), logfile=lambda wc: joblog("05B")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05B_pca.py {params.args:q} --jobs {threads}"


rule pop_kinship:
    message: "05C  全标记标准化亲缘矩阵  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05C")
    output: plan.outputs("05C", "kinship.tsv kinship_ids.tsv kinship.pdf gemma.log")
    params: args=lambda wc: arguments("05C"), logfile=lambda wc: joblog("05C")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05C_kinship.py {params.args:q} --jobs {threads}"


rule pop_ancestry:
    message: "05D  群体祖源和重复稳定性  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05D")
    output: plan.outputs("05D", "cv.tsv ancestry.tsv ancestry.pdf")
    params: args=lambda wc: arguments("05D"), logfile=lambda wc: joblog("05D")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05D_ancestry.py {params.args:q} --jobs {threads}"


rule pop_ld:
    message: "05E  连锁不平衡衰减  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05E")
    output: plan.outputs("05E", "ld_decay.tsv ld_summary.tsv ld_by_chromosome.tsv ld_decay.pdf")
    params: args=lambda wc: arguments("05E"), logfile=lambda wc: joblog("05E")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05E_ld_decay.py {params.args:q} --jobs {threads}"


rule pop_hd_panel:
    message: "05F  高密度剪枝  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05F")
    output: plan.outputs("05F", "hd.bed hd.bim hd.fam")
    params: args=lambda wc: arguments("05F"), logfile=lambda wc: joblog("05F")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/derived.py 05F {params.args:q} --jobs {threads}"


rule pop_sparse_panel:
    message: "05G  稀疏面板  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05G")
    output: plan.outputs("05G", "sparse30k.bed sparse30k.bim sparse30k.fam")
    params: args=lambda wc: arguments("05G"), logfile=lambda wc: joblog("05G")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/derived.py 05G {params.args:q} --jobs {threads}"


rule pop_meff:
    message: "05H  有效标记近似数  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05H")
    output: plan.outputs("05H", "meff.tsv")
    params: args=lambda wc: arguments("05H"), logfile=lambda wc: joblog("05H")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/derived.py 05H {params.args:q} --jobs {threads}"


rule pop_rmvp_shared:
    message: "05I  rMVP 底表和 VanRaden K  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05I")
    output: plan.outputs("05I", "mvp.geno.bin mvp.geno.desc mvp.geno.ind mvp.geno.map vanraden_k.tsv kinship_ids.tsv rmvp.log")
    params: args=lambda wc: arguments("05I"), logfile=lambda wc: joblog("05I")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05I_rmvp.py {params.args:q} --jobs {threads}"


rule pop_emmax_shared:
    message: "05J  EMMAX TPED 和 BN K  ·  {params.args[1]} / {params.args[2]}  ·  本步申请 {threads} 核"
    input: required("05J")
    output: plan.outputs("05J", "emmax.tped emmax.tfam kinship_bn.tsv kinship_ids.tsv emmax-kin.log")
    params: args=lambda wc: arguments("05J"), logfile=lambda wc: joblog("05J")
    shell: "{analysis:q} {base:q}/05_population_structure/scripts/05J_emmax.py {params.args:q} --jobs {threads}"
