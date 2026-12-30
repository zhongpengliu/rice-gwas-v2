"""03E 只导出 03C 和 03D 已确定的材料与位点，不再挑选。
单步运行  snakemake qc_export
先看 03E_新版本/report.md、format_check.tsv 和 inputs.tsv。
"""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import subprocess
import sys

import numpy as np
import pysam
import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE),str(HERE.parent.parent)]
from importlib import import_module
calls = import_module("03A_calls")
samples = import_module("03B_samples")
sites = import_module("03D_sites")
from common.files import arguments, fresh, finish, location, receive, records, save, unique, valid
from common.paths import required_file
select_samples = import_module("03C_select")
embedded = select_samples.embedded
previous = select_samples.previous


def inputs(root,panel_id,source):
    d = location(root,"panels",panel_id,"03D",source)
    table = required_file(d,"inputs.tsv")
    original = calls.source_identity([table])
    data = receive(root,d,panel_id)
    original.update(calls.source_identity(data.values()))
    c_run = previous(root,panel_id,"03C",data["decision_table"])
    panel = sites.panel_inputs(root,panel_id,c_run)
    if data!=dict(panel["source"],sites=d/"sites.tsv.gz",keep_sites=d/"keep_sites.tsv.gz",
                  chromosomes=d/"chromosomes.tsv",sensitivity=d/"sensitivity.tsv",report=d/"report.md"):
        raise ValueError("03D 交接文件与源面板不符")
    panel["original"].update(original)
    cfg = sites.validate(embedded(data["report"]))
    counts = unique(records(data["chromosomes"]),"VCF_Chrom")
    if list(counts)!=[r[1] for r in panel["active"]]:
        raise ValueError("03D 染色体顺序不符")
    for _,name,_,st in panel["active"]:
        r = counts[name]
        if (r["Chrom_ID"]!=panel["chroms"][name]["Chrom_ID"] or int(r["SNPs"])!=st["SNPs"]
                or not 0<=int(r["Kept"])<=st["SNPs"] or int(r["Kept"])+int(r["Dropped"])!=st["SNPs"]):
            raise ValueError(f"03D 位点数或参考编号错误 {name}")
    if not sum(int(r["Kept"]) for r in counts.values()):
        raise ValueError("无合格位点可导出")
    panel["source"].update(site_table=table,keep_sites=data["keep_sites"])
    return panel,counts,cfg


def vcf_header(panel):
    header = pysam.VariantHeader()
    for _,name,length,_ in panel["active"]:
        header.contigs.add(name,length=length)
    for tag,kind,note in (("GT","String","Masked genotype"),("DP","Integer","Read depth"),
                          ("GQ","Integer","Genotype quality")):
        header.formats.add(tag,1,kind,note)
    header.add_samples(panel["keep"])
    return header


def write_vcf(out,panel,counts,tmp):
    """按 Chrom_ID 顺序写 VCF，保留原 contig、GT 相位、DP、GQ。坐标文件供独立 BED 路径用。"""
    vcf = out/"panel.vcf.gz"
    probes = {}
    with gzip.open(panel["source"]["keep_sites"],"rt",encoding="utf8",newline="") as f, \
            pysam.VariantFile(str(vcf),"wz",header=vcf_header(panel)) as dest:
        reader = csv.reader(f,delimiter="\t",strict=True)
        if next(reader,None)!=sites.KEY:
            raise ValueError("位点清单字段不符")
        want = next(reader,None)
        for path,name,length,_ in panel["active"]:
            key,n = counts[name]["Chrom_ID"],int(counts[name]["Kept"])
            seen = 0
            probes[name] = {}
            if not n:
                continue
            with pysam.VariantFile(str(path)) as src, (tmp/(key+".targets")).open("x") as positions:
                calls.check_header(src.header,panel["ids"],[{"VCF_Chrom":name}])
                src.subset_samples(panel["keep"])
                if list(src.header.samples)!=panel["keep"]:
                    raise ValueError("源 BCF 子集顺序与 keep.txt 不一致")
                for rec in src:
                    if seen==n:
                        break
                    if not want or want[:2]!=[key,name] or rec.pos>int(want[2]):
                        raise ValueError(f"位点清单缺失、重复、错序或跨序列 {name}")
                    if rec.pos<int(want[2]):
                        continue
                    tag = sites.site_key(key,rec.contig,rec.pos,rec.ref,rec.alts[0])
                    if want!=tag or len(rec.alleles)!=2 or rec.pos>length:
                        raise ValueError(f"位点等位基因或键不符 {name}:{rec.pos}")
                    rec.id = tag[-1]
                    if seen in (0,n//2,n-1):
                        probes[name][rec.pos] = str(rec).rstrip("\n")
                    rec.translate(dest.header)
                    dest.write(rec)
                    print(name,rec.pos,sep="\t",file=positions)
                    want = next(reader,None)
                    seen+=1
            if seen!=n:
                raise ValueError(f"03D 与 VCF 导出数不同 {name}")
            print(f"{name} 写入 {seen:,} 个 SNP",flush=True)
        if want is not None:
            raise ValueError("位点清单有未消费的记录")
    # VCF 彻底关闭后再单独建 CSI，避免首块偏移错误。
    subprocess.run([calls.BCFTOOLS,"index","-c",vcf],check=True)
    stat = subprocess.check_output([calls.BCFTOOLS,"index","-s",vcf],text=True)
    expected = {name:(int(panel["chroms"][name]["Length"]),int(c["Kept"]))
                for name,c in counts.items() if int(c["Kept"])}
    if {k:(int(length),int(n)) for k,length,n in (s.split("\t") for s in stat.splitlines()) if int(n)}!=expected:
        raise ValueError("CSI 染色体、长度或记录数异常")
    with pysam.VariantFile(str(vcf),index_filename=str(vcf)+".csi") as reader:
        if list(reader.header.samples)!=panel["keep"] or list(reader.header.contigs)!=list(counts):
            raise ValueError("VCF 表头顺序错误")
        for name,checks in probes.items():
            for pos,line in checks.items():
                rows = list(reader.fetch(name,pos-1,pos))
                if len(rows)!=1 or str(rows[0]).rstrip("\n")!=line:
                    raise ValueError(f"CSI 回读或 GT/DP/GQ 与源记录不符 {name}:{pos}")
    return probes


def write_bed(out,panel,counts,tmp):
    """BCFtools 独立从 03A 取剂量，按原样本序号选列。FAM 不拆下划线，BIM A1=ALT、A2=REF。"""
    columns = [int(r["VCF_Order"])-1 for r in panel["rows"]]
    with (out/"panel.fam").open("x",encoding="utf8") as fam:
        for name in panel["keep"]:
            print(name,name,0,0,0,-9,sep="\t",file=fam)
    with (out/"panel.bed").open("xb") as bed, (out/"panel.bim").open("x",encoding="utf8") as bim:
        bed.write(b"\x6c\x1b\x01")
        for path,name,_,_ in panel["active"]:
            n,key = int(counts[name]["Kept"]),counts[name]["Chrom_ID"]
            if not n:
                continue
            seen = 0
            for tags,gt in sites.blocks(path,panel["ids"],tmp/(key+".targets")):
                for chrom,pos,ref,alt,_ in tags:
                    marker = sites.site_key(key,chrom,pos,ref,alt)[-1]
                    print(key,marker,0,pos,alt,ref,sep="\t",file=bim)
                bed.write(samples.bed_bytes(gt[:,columns]))
                seen+=len(tags)
            if seen!=n:
                raise ValueError(f"PLINK 位点数不符 {name}")
    # 用 01 的真实 PLINK 回读三件套，独立输出每个位点的基因型数、每份材料的缺失数。
    nchr = sum(bool(r["Chrom_ID"]) for r in panel["chroms"].values())
    # PLINK 1.9 会为每个 marker 分配空间。按实际位点量设置工作区，避免大型面板沿用微型测试的上限。
    mb = max(512,512+sum(int(r["Kept"]) for r in counts.values())//2000)
    cmd = [samples.PLINK,"--bfile",out/"panel","--allow-no-sex","--keep-allele-order",
           "--chr-set",str(nchr),"no-x","no-y","no-xy","no-mt","--threads","1","--memory",str(mb),
           "--freqx","--missing","--out",tmp/"check"]
    proc = subprocess.run(cmd,text=True,capture_output=True)
    if proc.returncode:
        raise ValueError(f"PLINK 回读失败 {proc.returncode} {proc.stderr or proc.stdout[-600:]}")
    if proc.stderr:
        print(proc.stderr,file=sys.stderr)


def verify(out,panel,counts,cfg,tmp):
    """独立解码 BED，每格比对 VCF 的 ALT 剂量和缺失。核对 PLINK 计数，复算全部位点阈值。"""
    keep = panel["keep"]
    n,width = len(keep),(len(keep)+3)//4
    groups,_ = sites.subgroups(panel["rows"],cfg["min_group_samples"])
    totals = {name:Counter() for name in counts}
    missing,het = np.zeros((2,n),dtype=np.int64)
    with (out/"panel.fam").open() as f:
        for name,line in zip(keep,f,strict=True):
            if line.split()!=[name,name,"0","0","0","-9"]:
                raise ValueError(f"FAM 的样本 ID 或顺序不符 {name}")
    with (out/"panel.bed").open("rb") as bed, (out/"panel.bim").open() as bim, \
         (tmp/"check.frqx").open() as freq, gzip.open(panel["source"]["keep_sites"],"rt") as selected:
        if bed.read(3)!=b"\x6c\x1b\x01":
            raise ValueError("BED 文件头或位点存储方向错误")
        if "C(MISSING)" not in next(freq,""):
            raise ValueError("PLINK frqx 文件头错误")
        wanted = csv.reader(selected,delimiter="\t",strict=True)
        next(wanted)
        for tags,gt in sites.blocks(out/"panel.vcf.gz",keep):
            buf = bed.read(width*len(tags))
            if len(buf)!=width*len(tags):
                raise ValueError("BED 截断")
            packed = np.frombuffer(buf,dtype=np.uint8).reshape(len(tags),width)
            codes = (packed[:,:,None] >> np.array([0,2,4,6],dtype=np.uint8)) & 3
            decoded = np.array([2,-1,1,0],dtype=np.int8)[codes.reshape(len(tags),-1)[:,:n]]
            if not np.array_equal(gt,decoded):
                j,k = np.argwhere(gt!=decoded)[0]
                raise ValueError(f"VCF 和 BED 分型不符 {tags[j][-1]} {keep[k]}")
            st = sites.statistics(gt,groups)
            fail = np.logical_or.reduce(sites.failures(st,cfg))
            if fail.any():
                raise ValueError(f"最终面板含未通过 03D 的位点 {tags[np.flatnonzero(fail)[0]][-1]}")
            missing+=(gt<0).sum(axis=0)
            het+=(gt==1).sum(axis=0)
            for j,(name,pos,ref,alt,marker) in enumerate(tags):
                key = counts[name]["Chrom_ID"]
                tag = sites.site_key(key,name,pos,ref,alt)
                if marker!=tag[-1] or next(wanted,None)!=tag:
                    raise ValueError(f"VCF 位点与 03D 清单不同 {marker}")
                if next(bim,"").split()!=[key,marker,"0",str(pos),alt,ref]:
                    raise ValueError(f"BIM 顺序、位置或等位基因错误 {marker}")
                row = next(freq,"").split()
                expected = [int(st[k][j]) for k in ("alt","het","ref")]+[0,0,int(st["missing"][j])]
                if row[:4]!=[key,marker,alt,ref] or list(map(int,row[4:]))!=expected:
                    raise ValueError(f"PLINK 基因型计数不符 {marker} {row} {expected}")
                totals[name]["SNPs"]+=1
                totals[name]["Missing"]+=expected[-1]
                totals[name]["Het"]+=expected[1]
        if bed.read(1) or bim.readline() or freq.readline() or next(wanted,None) is not None:
            raise ValueError("PLINK、位点名单和 VCF 记录数不符")
    if any(totals[k]["SNPs"]!=int(v["Kept"]) for k,v in counts.items()):
        raise ValueError("各染色体保留数不符")
    nsites = sum(v["SNPs"] for v in totals.values())
    with (tmp/"check.imiss").open() as f:
        next(f,None)
        for name,m,line in zip(keep,missing,f,strict=True):
            fields = line.split()
            if fields[:2]!=[name,name] or [int(k) for k in fields[3:5]]!=[m,nsites]:
                raise ValueError(f"PLINK 缺失数或样本顺序不符 {name}")
    return totals,missing,het


def summarize(out,panel,source,counts,cfg,probes,totals,missing,het):
    nt = sum(v["SNPs"] for v in totals.values())
    n = len(panel["keep"])
    policy = panel["profile"]["samples"]
    flags,checks = [],[]
    for name,t in totals.items():
        cells = t["SNPs"]*n
        checks.append(["CHROM",name,counts[name]["Chrom_ID"],t["SNPs"],cells,t["Missing"],t["Het"],
                       samples.ratio(t["Missing"],cells),samples.ratio(t["Het"],cells-t["Missing"]),
                       len(probes[name]),0,"PASS" if cells else "NO_SITES",""])
    for i,m,h in zip(panel["keep"],missing,het,strict=True):
        reasons = []
        if samples.above(int(m),nt,policy["hold_missing"]):
            reasons.append("FINAL_MISSING")
        if m==nt:
            reasons.append("NO_CALLS")
        elif samples.above(int(h),nt-int(m),policy["hold_heterozygosity"]):
            reasons.append("FINAL_HET")
        if reasons:
            flags.append(i)
        checks.append(["SAMPLE",i,"",nt,nt,m,h,samples.ratio(m,nt),samples.ratio(h,nt-m),
                       "",0,"PASS",",".join(reasons)])
    save(out/"format_check.tsv",
         "Type Name Chrom_ID SNPs Cells Missing_N Het_N Missing Heterozygosity CSI_Probes Dose_Errors Format_Status Review",
         checks)
    notes = (f"面板含 {n:,} 份材料、{nt:,} 个 SNP，共 {n*nt:,} 格。"
             f"其中缺失 {int(missing.sum()):,} 格（{missing.sum()/(n*nt):.4%}）。\n\n"
             f"交接链为 03A_{panel['a_run']} → 03B_{panel['b_run']} → 03C_{panel['c_run']} → 03D_{source}。"
             f"源面板 {len(panel['ids'])} 份，输入位点 {sum(r[3]['SNPs'] for r in panel['active']):,} 个。\n\n"
             "VCF 保留源序列名、REF、ALT、相位、DP、GQ 和缺失。位点 ID 统一为 Chrom_ID:POS:REF:ALT。"
             "PLINK 染色体取 02B 数字映射，A1 为 ALT，A2 为 REF，FID、IID 均保留原始编号。"
             "BED 不存相位或质量值。未执行缺失填补。\n\n"
             f"独立建立 CSI，回查 {sum(map(len,probes.values()))} 个位置的完整记录。"
             "VCF 与 BED 逐格剂量及缺失状态差异为 0。PLINK 位点统计与样本缺失数相符，所有位点通过复核。\n\n"
             f"最终位点集上重新统计样本质量，缺失率 >{policy['hold_missing']:.2%}、"
             f"杂合率 >{policy['hold_heterozygosity']:.2%} 或无可用分型的材料共 {len(flags)} 份。"
             "仅提示复核，不改名单。逐份查看 format_check.tsv 的 SAMPLE 行和 Review 列。\n\n"
             "## 各序列交付数量\n\n| 参考编号 | VCF 序列 | 参考序列 | SNP | 核对格数 |\n|---|---|---|---:|---:|\n")
    for name,t in totals.items():
        meta = panel["chroms"][name]
        notes+=f"| {meta['Chrom_ID']} | {name} | {meta['Reference_Chrom']} | {t['SNPs']:,} | {n*t['SNPs']:,} |\n"
    notes += "\n## 继承的位点规则\n\n~~~yaml\n"+yaml.safe_dump(cfg,sort_keys=False)+"~~~"
    return notes


def run(root,panel_id,run,source, reserved=None):
    target = location(root,"panels",panel_id,"03E",run)
    if reserved is None and target.exists():
        raise FileExistsError(f"输出已经存在，请使用新编号 {target}")
    print(f"核对 03D_{source} 的交接和源分型",flush=True)
    panel,counts,cfg = inputs(root,panel_id,source)
    out = fresh(target, reserved)
    with TemporaryDirectory(dir=out) as tmp:
        tmp = Path(tmp)
        probes = write_vcf(out,panel,counts,tmp)
        write_bed(out,panel,counts,tmp)
        print("核对 VCF、BED、PLINK 统计及每个位点的阈值",flush=True)
        stats = verify(out,panel,counts,cfg,tmp)
    notes = summarize(out,panel,source,counts,cfg,probes,*stats)
    if calls.source_identity(panel["original"])!=panel["original"]:
        raise ValueError("导出期间输入发生变化，停止交接")
    files = dict(panel["source"],vcf=out/"panel.vcf.gz",index=out/"panel.vcf.gz.csi",
                 bed=out/"panel.bed",bim=out/"panel.bim",fam=out/"panel.fam",
                 checks=out/"format_check.tsv",report=out/"report.md")
    finish(root,out,panel_id,notes,files)


if __name__=="__main__":
    parser = arguments(__doc__,"panel_id")
    parser.add_argument("--from",dest="source",type=valid,required=True,help="03D 的运行编号")
    try:
        run(**vars(parser.parse_args()))
    except (OSError,ValueError,KeyError,TypeError,EOFError,subprocess.CalledProcessError,csv.Error,yaml.YAMLError) as exc:
        sys.exit(f"03E 停止，{exc}")
