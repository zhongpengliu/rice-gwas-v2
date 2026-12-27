"""03C 明确决定材料后重算位点指标。生成主 VCF、PLINK 和去留表，逐格回读核对。"""
from collections import Counter
from itertools import zip_longest
import numpy as np
import pysam
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,unique,save
from common.paths import required_file
from common.genotype import parameters,evidence,variant_header,index_closed
from common.bed import read,markers,decode,samples,panel_files
from common.tools import tool


def decide(quality,review,path):
    expected=unique(records(review),"Sample_ID")
    choices={}
    if path:
        choices=unique(records(path),"Sample_ID")
        if choices.keys()!=expected.keys():
            raise ValueError("复核名单不符")
        for name,row in choices.items():
            if (list(row)!=list(expected[name]) or any(row[k]!=v for k,v in expected[name].items()
                    if k not in ("Decision","Reason"))):
                raise ValueError("复核表证据版本或建议已改变 "+name)
            if row["Decision"] not in ("KEEP","HOLD","EXCLUDE") or not row["Reason"].strip():
                raise ValueError("缺少明确的决定和理由 "+name)
    rows=[]
    for name,row in quality.items():
        proposal=row["Proposed"]
        if proposal=="KEEP":
            choice,why="KEEP","PASS"
        elif path:
            choice,why=choices[name]["Decision"],choices[name]["Reason"]
        else:
            choice,why="HOLD","UNRESOLVED"
        rows.append([name,row["Group"],proposal,row["Reasons"],choice,why])
    return rows


def classify(x,groups,rules):
    n=len(x)
    n0,het,n2,missing=np.bincount(x+1,minlength=4)[[1,2,3,0]].tolist()
    called=n-missing
    if not called or missing/n>rules["max_missing"]:
        return "MISSING"
    if any(np.count_nonzero(x[idx]<0)/len(idx)>rules["max_group_missing"] for idx in groups):
        return "GROUP_MISSING"
    minor=min(2*n0+het,2*n2+het)
    maf=minor/(2*called)
    if not minor or maf<rules["low_frequency_min_maf"]:
        return "RARE"
    if het/called>rules["max_het"]:
        return "HET"
    if maf<rules["min_maf"]:
        return "LOW" if minor>=rules["low_frequency_min_mac"] else "LOW_MAC"
    if min(n0,n2)<rules["min_smaller_homozygote_count"]:
        return "HOMOZYGOTES"
    return "MAIN"


def validate(folder,vcf,ids,nchrom):
    prefix=folder/"main"
    tool("genotype",["plink","--vcf",vcf,"--chr-set",nchrom,"no-x","no-y","no-xy","no-mt","--double-id",
                     "--keep-allele-order","--make-bed","--threads",2,"--memory",1024,"--out",prefix],
         folder,"plink.stdout")
    packed,n=read(prefix)
    if samples(prefix)!=ids:
        raise ValueError("FAM 样本身份或顺序变化")
    with pysam.VariantFile(str(vcf),index_filename=str(vcf)+".csi") as stream:
        for row,mark,block in zip_longest(stream,markers(prefix),packed):
            if row is None or mark is None or block is None or (row.contig,row.id,row.pos,row.ref,row.alts[0])!=mark:
                raise ValueError("VCF 与 BIM 标记或 BED 长度不符")
            x=[-1 if gt[0] is None else sum(gt) for gt in (s["GT"] for s in row.samples.values())]
            if not np.array_equal(decode(block,n),x):
                raise ValueError(f"PLINK 剂量或缺失状态变化 {row.id}")
    return len(packed)


def run(root,panel_id,run,sample_run,decisions,hold_unresolved):
    out=fresh(location(root,"panels",panel_id,"03C",run))
    b=location(root,"panels",panel_id,"03B",sample_run)
    summary=receive(root,b,panel_id)
    a=summary["calls_table"].parent
    if a.parent!=out.parent or not a.name.startswith("03A_"):
        raise ValueError("分型步骤来源不符")
    files=receive(root,a,panel_id)
    cfg=parameters(files["config"])
    ids=[r["Sample_ID"] for r in records(files["ids"])]
    quality=unique(records(summary["samples"]),"Sample_ID")
    if list(quality)!=ids:
        raise ValueError("复核顺序改变")
    decision_path=required_file(root,decisions) if decisions else None
    rows=decide(quality,summary["review"],decision_path)
    save(out/"decisions.tsv","Sample_ID Group Proposed Flags Decision Reason",rows)
    take=np.array([i for i,row in enumerate(rows) if row[4]=="KEEP"],dtype=int)
    names=[ids[i] for i in take]
    if len(take)<2:
        raise ValueError("不足两份保留材料，请核实复核清单")
    labels=[rows[i][1] for i in take]
    groups=[np.where(np.asarray(labels)==label)[0] for label in sorted(set(labels)) if label]
    save(out/"groups.tsv","Group Total Kept Held Excluded",
         ([g,sum(r[1]==g for r in rows),*[sum(r[1]==g and r[4]==k for r in rows)
           for k in ("KEEP","HOLD","EXCLUDE")]] for g in sorted({r[1] for r in rows})))
    chroms=sorted((r for r in records(files["chromosomes"]) if r["Chrom_ID"]),key=lambda r:int(r["Chrom_ID"]))
    counts={r["Chrom_ID"]:Counter() for r in chroms}
    missing=np.zeros(len(names),dtype=np.int64)
    het=np.zeros_like(missing)
    vcf=out/"main.vcf.gz"
    probes,lasts={},{}
    with pysam.VariantFile(str(vcf),"wz",header=variant_header(chroms,names,False)) as dst, \
         (out/"low_frequency.tsv").open("x") as low:
        print("Marker\tChrom_ID\tPosition\tREF\tALT",file=low)
        for row,dosage in evidence(files,ids):
            x=dosage[take]
            label=classify(x,groups,cfg["sites"])
            counts[row.contig][label]+=1
            if label=="LOW":
                print(row.id,row.contig,row.pos,row.ref,row.alts[0],sep="\t",file=low)
            if label!="MAIN":
                continue
            missing+=x<0
            het+=x==1
            record=dst.new_record(contig=row.contig,start=row.start,id=row.id,alleles=row.alleles)
            for dest,val in zip(record.samples.values(),x,strict=True):
                dest["GT"]=((0,0),(0,1),(1,1),(None,None))[val]
            dst.write(record)
            # 每条染色体只保留首末记录用于关闭后索引核查。
            if counts[row.contig]["MAIN"]==1:
                probes[row.contig,row.pos]=str(record)
            lasts[row.contig]=(row.contig,row.pos),str(record)
    keys="MISSING GROUP_MISSING RARE HET LOW_MAC HOMOZYGOTES LOW MAIN".split()
    save(out/"site_counts.tsv",["Chrom_ID",*keys],([k,*[values[x] for x in keys]] for k,values in counts.items()))
    if any(sum(counts[r["Chrom_ID"]][k] for k in keys)!=int(r["snps"]) for r in records(files["calls"])):
        raise ValueError("位点去向合计不符")
    size=sum(c["MAIN"] for c in counts.values())
    if not size:
        raise ValueError("无合格主面板位点，请查看 site_counts.tsv")
    probes.update(lasts.values())
    index_closed(vcf,probes,names)
    if validate(out,vcf,names,len(chroms))!=size:
        raise ValueError("主面板标记数错误")
    save(out/"metrics.tsv","Sample_ID Group Main_Missing Main_Het",
         ([name,labels[i],missing[i]/size,het[i]/(size-missing[i]) if size>missing[i] else ""]
          for i,name in enumerate(names)))
    note=(f"入选 {len(names)}/{len(ids)} 份。主面板 {size} 个 SNP。VCF 与 PLINK 核对 {size*len(names)} 格一致。"
          f"按 {len(groups)} 个非空群体分别检查缺失率。保留材料有 {labels.count('')} 份缺群体标签，"
          "只参与总体检查。低频表只列候选位点，不并入主面板。最终缺失率单列，不据此循环筛选。")
    finish(root,out,panel_id,note,dict(panel_files(out),vcf=vcf,csi=Path(str(vcf)+".csi"),
           metrics=out/"metrics.tsv",decisions=out/"decisions.tsv",groups=out/"groups.tsv",
           site_counts=out/"site_counts.tsv",low=out/"low_frequency.tsv",config=files["config"],
           chromosomes=files["chromosomes"],sample_table=b/"inputs.tsv",panel_table=files["panel_table"],
           calls_table=a/"inputs.tsv",reference_table=files["reference_table"]))


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--sample-run",required=True)
    policy=p.add_mutually_exclusive_group(required=True)
    policy.add_argument("--decisions",help="相对数据根的人工复核表")
    policy.add_argument("--hold-unresolved",action="store_true",help="所有非 KEEP 建议均暂缓")
    run(**vars(p.parse_args()))
