"""03A 每条目标染色体独立保存屏蔽后的双等位 SNP。保留全部样本和未改动的来源文件。"""
from collections import Counter
import shutil
import pysam
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save
from common.genotype import parameters,variant_header,index_closed
from common.inputs import panel


def mask(gt,dp,gq,rules):
    if gt in ((None,),(None,None)):
        return (None,None),"missing"
    if not gt or len(gt)!=2:
        raise ValueError("只支持二倍体基因型")
    if None in gt:
        return (None,None),"half"
    if min(gt)<0 or max(gt)>1:
        raise ValueError("双等位 SNP 的 GT 超出范围")
    if dp is not None and dp<rules["min_dp"]:
        return (None,None),"low_dp"
    if gq is not None and gq<rules["min_gq"]:
        return (None,None),"low_gq"
    return gt,"called"


def chromosome(vcf,fa,x,ids,rules,path):
    key=x["Chrom_ID"]
    count=Counter()
    probes={}
    last=0
    with pysam.VariantFile(str(path),"wb",header=variant_header([x],ids,True)) as dst:
        if int(x["Records"])==0:
            return count
        # 每条序列只加载一次。REF 逐记录检查，包括不进入主面板的非 SNP。
        seq=fa.fetch(x["Reference_Chrom"]).upper()
        for r in vcf.fetch(x["VCF_Chrom"]):
            count["source"]+=1
            if seq[r.start:r.start+len(r.ref)]!=r.ref.upper():
                raise ValueError(f"REF 不匹配 {r.contig}:{r.pos}")
            if len(r.alleles)!=2 or any(len(b)!=1 or b.upper() not in "ACGT" for b in r.alleles):
                count["non_snp"]+=1
                continue
            ref,alt=map(str.upper,r.alleles)
            if ref==alt or r.pos<=last or "GT" not in r.format:
                raise ValueError(f"等位基因无效、同坐标重复或无 GT {key}:{r.pos}")
            last=r.pos
            row=dst.new_record(contig=key,start=r.start,id=f"{key}:{r.pos}:{ref}:{alt}",alleles=(ref,alt))
            count["snps"]+=1
            has_dp,has_gq="DP" in r.format,"GQ" in r.format
            for src,dest in zip(r.samples.values(),row.samples.values(),strict=True):
                dp=src["DP"] if has_dp else None
                gq=src["GQ"] if has_gq else None
                for field,value in (("DP",dp),("GQ",gq)):
                    if value is not None and (type(value) is not int or value<0):
                        raise ValueError(f"{r.pos} 非法 {field}")
                    if value is None:
                        count["no_"+field]+=1
                gt,reason=mask(src["GT"],dp,gq,rules)
                count[reason]+=1
                dest["GT"]=gt
                if src.phased and reason=="called":
                    dest.phased=True
                dest["DP"]=dp
                dest["GQ"]=gq
            dst.write(row)
            if count["snps"]==1:
                probes[key,r.pos]=str(row)
        if last:
            probes[key,last]=str(row)
    if count["source"]!=int(x["Records"]) or count["snps"]*len(ids)!=sum(
            count[k] for k in ("missing","half","low_dp","low_gq","called")):
        raise ValueError(f"{key} 顺序读取、索引读取或分型合计不一致")
    if probes:
        index_closed(path,probes,ids)
    return count


def run(root,panel_id,run,panel_run,config):
    out=fresh(location(root,"panels",panel_id,"03A",run))
    cfg,source=panel(root,panel_id)
    b=location(root,"panels",panel_id,"02B",panel_run)
    files=receive(root,b,panel_id)
    if any(files[k]!=v for k,v in source.items()):
        raise ValueError("面板输入与 02B 不符")
    rid=cfg["reference_id"]
    a=files["reference_table"].parent
    if a.parent!=root/"references"/rid or not a.name.startswith("02A_"):
        raise ValueError("参考目录不一致")
    ref=receive(root,a,rid)
    settings=out/"genotype.yaml"
    shutil.copyfile(config,settings)
    rules=parameters(settings)["calls"]
    ids=[r["Sample_ID"] for r in records(files["ids"])]
    chroms=sorted((r for r in records(files["chromosomes"]) if r["Chrom_ID"]),key=lambda r:int(r["Chrom_ID"]))
    deliver=dict(config=settings,ids=files["ids"],samples=files["samples"],chromosomes=files["chromosomes"],
                 panel_table=b/"inputs.tsv",reference_table=a/"inputs.tsv")
    rows=[]
    stats="source non_snp snps missing half low_dp low_gq called no_DP no_GQ".split()
    with pysam.VariantFile(str(files["variants"]),index_filename=str(files["index"])) as vcf, \
         pysam.FastaFile(str(ref["fasta"]),filepath_index=str(ref["fai"])) as fa:
        if list(vcf.header.samples)!=ids:
            raise ValueError("原始 VCF 样本变动")
        for x in chroms:
            label="chr"+x["Chrom_ID"]
            path=out/(label+".bcf")
            counts=chromosome(vcf,fa,x,ids,rules,path)
            rows.append([x["Chrom_ID"],*[counts[k] for k in stats]])
            if counts["snps"]:
                deliver[label]=path
                deliver[label+"_index"]=Path(str(path)+".csi")
    if not any(r[3] for r in rows):
        raise ValueError("没有可用的二等位 SNP")
    save(out/"calls.tsv",["Chrom_ID",*stats],rows)
    finish(root,out,panel_id,f"保留 {len(ids)} 份材料，{sum(r[3] for r in rows)} 个双等位 SNP。"
           "半缺失、低 DP、低 GQ 按顺序互斥计数。质量未记录数单列。输出为屏蔽后 GT/DP/GQ 证据。",
           dict(deliver,calls=out/"calls.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--panel-run",required=True)
    p.add_argument("--config",type=Path,default=Path(__file__).resolve().parents[2]/"config/genotype.yaml")
    run(**vars(p.parse_args()))
