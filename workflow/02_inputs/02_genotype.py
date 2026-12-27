"""02B 顺序通读变异文件。按实际记录抽查索引与参考，不更改任何基因型。"""
from collections import defaultdict, Counter
import pysam
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments, location, fresh, finish, save, records, receive
from common.inputs import panel, sample_id
from common.paths import distinct_files
from common.tables import SAMPLES,read_table


def inspect(files,reference,aliases):
    seqs={r["Reference_Chrom"]:r for r in records(reference["sequences"])}
    source=str(files["variants"])
    index=str(files["index"])
    if files["variants"].stat().st_size<=28:
        raise ValueError("空变异文件")
    # 显式使用原索引。顺序读时只解码位点，GT 全量检查留给 03。
    with pysam.VariantFile(source,index_filename=index,drop_samples=True) as stream:
        header=stream.header
        if (source.endswith(".bcf") and not stream.is_bcf) or (source.endswith(".vcf.gz") and not stream.is_vcf):
            raise ValueError("实际格式与文件名不符")
        if "GT" not in header.formats or header.formats["GT"].type!="String":
            raise ValueError("缺少 GT 定义")
        names=list(header.contigs)
        if not names or set(aliases)-set(names):
            raise ValueError("请明确声明 contig，别名必须出现在输入表头")
        mapping={k:aliases.get(k,k) for k in names}
        if len(set(mapping.values()))!=len(names) or set(mapping.values())-seqs.keys():
            raise ValueError("序列无法唯一对应参考，需明确 aliases")
        if {k for k,v in seqs.items() if v["Chrom_ID"]}-set(mapping.values()):
            raise ValueError("缺少已登记目标染色体的表头")
        for chrom,name in mapping.items():
            size=header.contigs[chrom].length
            if size is not None and size!=int(seqs[name]["Length"]):
                raise ValueError(f"{chrom} 表头长度与参考不符")
        info={x:(header.formats[x].type if x in header.formats else "未声明") for x in ("GT","DP","GQ","AD")}
        starts,counts,observed={},Counter(),Counter()
        previous=None
        offset=stream.tell()
        for r in stream:
            c=r.contig
            if c not in mapping or r.pos<1 or r.stop>int(seqs[mapping[c]]["Length"]):
                raise ValueError(f"未声明序列或位置越界 {c}:{r.pos}")
            if previous!=c:
                if c in counts:
                    raise ValueError("染色体记录不连续 "+c)
                starts[c]={"first":offset}
                previous=c
            elif last>r.pos:
                raise ValueError("坐标未排序 "+c)
            last=r.pos
            if 2*r.pos>=int(seqs[mapping[c]]["Length"]):
                starts[c].setdefault("mid",offset)
            starts[c]["last"]=offset
            counts[c]+=1
            offset=stream.tell()
        if not sum(counts[c] for c in names if seqs[mapping[c]]["Chrom_ID"]):
            raise ValueError("没有目标染色体记录")
    rows=[]
    with pysam.FastaFile(str(reference["fasta"]),filepath_index=str(reference["fai"])) as fa, \
         pysam.VariantFile(source,index_filename=index) as full, pysam.VariantFile(source,index_filename=index) as idx:
        samples=[sample_id(s) for s in full.header.samples]
        if not samples or len(samples)!=len(set(samples)):
            raise ValueError("需要唯一的非空基因型样本名称")
        for c,name in mapping.items():
            offsets=set(starts.get(c,{}).values())
            for offset in offsets:
                full.seek(offset)
                r=next(full)
                if c!=r.contig or "GT" not in r.format or len(r.samples)!=len(samples):
                    raise ValueError(f"{c} GT 或样本错误")
                if r.ref.upper()!=fa.fetch(name,r.start,r.start+len(r.ref)).upper():
                    raise ValueError(f"REF 与参考不符 {c}:{r.pos}")
                if not any(str(s)==str(r) for s in idx.fetch(c,r.start,r.pos)):
                    raise ValueError(f"随机访问与顺序记录不符 {c}:{r.pos}")
                for x in info:
                    if x in r.format:
                        observed[x]+=1
            rows.append([c,name,seqs[name]["Chrom_ID"],seqs[name]["Length"],header.contigs[c].length or "",
                         counts[c],len(offsets),"PASS" if offsets else "NO_RECORDS"])
    return samples,rows,info,observed


def run(root,panel_id,run,reference_run):
    out=fresh(location(root,"panels",panel_id,"02B",run))
    cfg,files=panel(root,panel_id)
    ref=cfg["reference_id"]
    a=location(root,"references",ref,"02A",reference_run)
    source=receive(root,a,ref)
    distinct_files({**files,**source})
    read_table(files["samples"],SAMPLES)
    samples,chroms,fmt,n=inspect(files,source,cfg["aliases"])
    ids,cs=out/"vcf_samples.tsv",out/"chromosomes.tsv"
    save(ids,"VCF_Order Sample_ID",enumerate(samples,1))
    save(cs,"VCF_Chrom Reference_Chrom Chrom_ID Length Header_Length Records Probes Index_Status",chroms)
    desc="，".join(f"{k} {v}（抽查 {n[k]} 条含该字段）" for k,v in fmt.items())
    older=files["index"].stat().st_mtime_ns<files["variants"].stat().st_mtime_ns
    notes=(f"{len(samples)} 份材料，顺序读取 {sum(x[5] for x in chroms)} 条记录。"
           f"索引与 REF 仅抽查首条、物理中点后第一条及末条，共 {sum(x[6] for x in chroms)} 条。"
           f"\n\n{desc}。未做筛选。缺少长度的表头在明细中留空。")
    if older:
        notes+="\n\nREVIEW 索引早于数据，抽查结果不能证明全部索引项正确。"
    finish(root,out,panel_id,notes,dict(files,reference_table=a/"inputs.tsv",ids=ids,chromosomes=cs))


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--reference-run",required=True)
    run(**vars(p.parse_args()))
