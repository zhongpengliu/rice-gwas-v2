"""06B 每个性状独立拟合 GEMMA。可按染色体分开运行，合并只能来自同一完整设计。"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save
from common.association import Design
from common.bed import markers
from common.gemma import fit,STAT,FILTER,SUMMARY


def combine(root,owner,d,out,parts):
    data={}
    values=[]
    source={}
    expected={r["Chrom_ID"] for r in records(receive(root,d.folder,owner,"sizes")["sizes"]) if int(r["Markers"])}
    null=None
    for v in parts:
        b=location(root,"studies",owner,"06B",v)
        files=receive(root,b,owner)
        row,=records(files["summary"])
        chrom=row["Chrom_ID"]
        if (files["batch_table"]!=d.folder/"inputs.tsv" or row["Trait_ID"]!=d.trait or
                int(row["N"])!=d.n or chrom in data or chrom not in expected):
            raise ValueError("重复染色体、错误性状或跨批次合并")
        current=(float(row["VG"]),float(row["VE"]))
        if null is not None and null!=current:
            raise ValueError("各染色体零模型不同")
        null=current
        data[chrom]=files
        values.append(row)
        source["part"+chrom]=b/"inputs.tsv"
    if set(data)!=expected or sum(int(r["Scoped"]) for r in values)!=d.m:
        raise ValueError("缺少染色体结果")
    for key,cols in (("statistics",STAT),("filtered",FILTER)):
        def merged():
            for chrom in sorted(data,key=int):
                for row in records(data[chrom][key]):
                    if list(row)!=cols or row["Chrom_ID"]!=chrom:
                        raise ValueError("结果来源或字段错误")
                    yield list(row.values())
        save(out/(key+".tsv"),cols,merged())
    sums=[sum(int(r[c]) for r in values) for c in SUMMARY[3:-2]]
    return [d.trait,"ALL",d.n,*sums,*null],source


def run(root,study_id,run,input_run,trait,chromosome,parts):
    out=fresh(location(root,"studies",study_id,"06B",run))
    batch=location(root,"studies",study_id,"06A",input_run)
    d=Design(root,batch,study_id,trait)
    if parts:
        summary,source=combine(root,study_id,d,out,parts)
    else:
        scope=None
        if chromosome is not None:
            scope={key for c,key,*_ in markers(d.prefix) if c==chromosome}
        summary=fit(d,out,scope,chrom=chromosome or "ALL")
        source={"model_log":out/"fit.log.txt"}
    save(out/"summary.tsv",SUMMARY,[summary])
    note=(f"{trait}，{summary[1]}。范围内 {summary[3]} 个标记，模型过滤 {summary[5]}，"
          f"返回 {summary[4]} 行，其中无效统计量 {summary[6]}，有效 {summary[7]}。"
          f"达到同角色研究阈值 {summary[8]} 个。Beta 对应 ALT。")
    finish(root,out,study_id,note,dict(source,statistics=out/"statistics.tsv",summary=out/"summary.tsv",
           filtered=out/"filtered.tsv",batch_table=batch/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--input-run",required=True)
    p.add_argument("--trait",required=True)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--chromosome",help="映射后的单条染色体编号")
    group.add_argument("--parts",nargs="+",help="该性状所有非空染色体的 06B 版本，按映射排序合并")
    run(**vars(p.parse_args()))
