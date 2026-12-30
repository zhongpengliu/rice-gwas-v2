"""列出当前 RicePilaf 版本在指定网络下实际需读取的数据。相对 app_data，文件逐一登记。"""
from .paths import inside,required_file

DB="annotations/Nb/IRGSPMSU.gff.db"
REFS=("N22","MH63","Azu","ARC","IR64","CMeo")
NETWORK={"network":"OS-CX","algorithm":"clusterone","module_size":30}


def resources(base,info):
    root=inside(base,info["app_data"])
    if required_file(root,DB)!=required_file(base,info["path"]):
        raise ValueError("RicePilaf 评分和 02E 登记的基因库不一致")
    cfg={k:info.get(k,v) for k,v in NETWORK.items()}
    net,algo,size=(cfg[k] for k in NETWORK)
    names=["gene_descriptions/Nb/Nb_gene_descriptions.csv",
           "gene_id_mapping/ogi_mapping/Nb_to_ogi.pickle","gene_id_mapping/msu_mapping/msu_to_rap.pickle",
           "gene_id_mapping/iric_mapping/msu_to_iric.pickle","iric_data/interpro.pickle",
           "iric_data/pfam.pickle","qtaro/qtaro.pickle","text_mining/pubmed_per_gene.pickle"]
    for ref in REFS:
        names.extend([f"alignments/Nb_{ref}/Nb_{ref}.gff.db",f"annotations/{ref}/{ref}.gff.db",
                      f"gene_id_mapping/ogi_mapping/{ref}_to_ogi.pickle"])
    modules=f"network_modules/{net}"
    names.extend([f"{modules}/MSU/{algo}/{size}/{algo}-module-list.tsv",
                  f"{modules}/MSU_to_modules/{algo}/{size}/genes_to_modules.pickle"])
    enrich="enrichment_analysis"
    for label in ("go","to","po","pathway"):
        names.append(f"{enrich}/genes_to_ontology_pathway/genes_to_{label}.pickle")
    # 原生函数只打开富集模块的表，缺失的目标表仍需在查询时明确报错。
    for kind,labels in (("ontology",("go","to","po")),("pathway",("ora","pe","spia"))):
        for label in labels:
            rel=f"{enrich}/{net}/output/{algo}/{size}/{kind}_enrichment/{label}/results"
            folder=inside(root,rel)
            matches=sorted(folder.glob(label+"-df-*.tsv"))
            if not matches:
                raise ValueError(f"缺少 RicePilaf {label} 富集结果目录或文件 {folder}")
            names.extend(f"{rel}/{f.name}" for f in matches)
    return {f"pilaf_{i}": required_file(root,name) for i,name in enumerate(names,1)}
