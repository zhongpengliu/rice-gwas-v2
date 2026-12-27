"""02D 在 VCF 原顺序后追加其他 ID，列出并集和所有未匹配原因。只做交接。"""
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,finish,records,unique,save,receive
from common.inputs import study,panel
from common.tables import SAMPLES,read_table


def run(root,study_id,run,reference_run,panel_run,trait_run):
    out=fresh(location(root,"studies",study_id,"02D",run))
    design,inputs=study(root,study_id)
    pid,rid=design["panel_id"],design["reference_id"]
    meta,source=panel(root,pid)
    if meta["reference_id"]!=rid:
        raise ValueError("面板和研究参考不一致")
    a=location(root,"references",rid,"02A",reference_run)
    b=location(root,"panels",pid,"02B",panel_run)
    c=location(root,"studies",study_id,"02C",trait_run)
    # 原始大文件在交接阶段做一次真实内容核对。03、04 之后只读自己依赖的项目。
    verified={}
    ref=receive(root,a,rid,verified=verified)
    genotype=receive(root,b,pid,verified=verified)
    phenotype=receive(root,c,study_id,verified=verified)
    if genotype["reference_table"]!=a/"inputs.tsv" or any(
            genotype[k]!=v for k,v in source.items()) or any(phenotype[k]!=v for k,v in inputs.items()):
        raise ValueError("声明与已验收批次不一致")
    ids=unique(records(genotype["ids"]),"Sample_ID")
    info=unique(read_table(source["samples"],SAMPLES),"Sample_ID")
    values=unique(records(phenotype["matrix"]),"Sample_ID")
    rows,issues=[],[]
    for sample in dict.fromkeys([*ids,*values,*info]):
        g,t,m=ids.get(sample),values.get(sample),info.get(sample,{})
        state=("MATCH" if g and t else "GENOTYPE_ONLY" if g else "PHENOTYPE_ONLY" if t else "METADATA_ONLY")
        rows.append([sample,g["VCF_Order"] if g else "",t["Source_Row"] if t else "",
                     *(m.get(k,"") for k in SAMPLES[1:]),state])
        if state!="MATCH":
            issues.append([sample,state])
        if not m:
            issues.append([sample,"NO_METADATA"])
    counts=Counter(r[-1] for r in rows)
    table,log=out/"sample_map.tsv",out/"issues.tsv"
    save(table,"Sample_ID VCF_Order Phenotype_Row Name Subspecies Source Batch Match_Status",rows)
    save(log,"Sample_ID Reason",issues)
    note=f"基因型 {len(ids)}，表型 {len(values)}，元数据 {len(info)}，并集 {len(rows)}。\n\n"
    note+="\n".join(f"- {k} {counts[k]}" for k in ("MATCH","GENOTYPE_ONLY","PHENOTYPE_ONLY","METADATA_ONLY"))
    if not counts["MATCH"]:
        note+="\n\nLIMITED 无共同材料，禁止关联分析。"
    finish(root,out,study_id,note,{**ref,**genotype,**phenotype,"sample_map":table,"match_notes":log,
           "genotype_table":b/"inputs.tsv","phenotype_table":c/"inputs.tsv"},verified=verified)


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    for name in ("reference","panel","trait"):
        p.add_argument("--"+name+"-run",required=True)
    run(**vars(p.parse_args()))
