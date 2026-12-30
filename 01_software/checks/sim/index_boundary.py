"""索引边界验收。人工长表头、任意染色体名、前导零与缺失 FORMAT 均须原样回读。"""
from pathlib import Path
import random
import subprocess
import sys

import pysam

out = Path(sys.argv[1]).resolve()
out.mkdir()
tools = Path(__file__).resolve().parents[2]/".pixi/envs/genotype/bin"
rng = random.Random(301)
contigs = ["Alt_Chr01","custom-scaffold.2"]
ids = ["009","9","S-3","S.4","S_5","06-A"]
random.Random(831).shuffle(ids)
calls = ["0/0:2:9","0/1:3:10","1|1:4:11","./.:.:.","0/.:3:.","1/0:.:10"]
with (out/"stress.vcf").open("x") as stream:
    print("##fileformat=VCFv4.2",file=stream)
    for index in range(1100):
        code = "".join(rng.choices("ACGT0123456789",k=100))
        print(f"##note{index}={code}",file=stream)
    for name in contigs:
        print(f"##contig=<ID={name},length=1000000>",file=stream)
    for tag,kind in [("GT","String"),("DP","Integer"),("GQ","Integer")]:
        print(f'##FORMAT=<ID={tag},Number=1,Type={kind},Description="{tag}">',file=stream)
    print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=stream)
    for name in contigs:
        for pos in (1,40960,1000000):
            print(name,pos,f"{name}_{pos}","A","T",60,"PASS",".","GT:DP:GQ",*calls,sep="\t",file=stream)

def run(program, *args):
    return subprocess.check_output([tools/program,*args],cwd=out,text=True)

def query(path, *args):
    return run("bcftools","query",*args,"-f",r"%CHROM\t%POS\t%ID[\t%GT:%DP:%GQ]\n",path).splitlines()

original = query("stress.vcf")
assert len(original)==6 and all(line.split("\t")[3:]==calls for line in original)
for kind, threads, name in [("z",2,"stress.vcf.gz"),("b",1,"single.bcf"),("b",2,"stress.bcf")]:
    run("bcftools","view","--threads",str(threads),"-O",kind,"-o",name,"stress.vcf")
    # view 进程完全退出才调用索引。逐项核对首记录、中间和末记录。
    if kind == "z":
        run("tabix","-p","vcf",name)
    else:
        run("bcftools","index","-c",name)
    assert run("bcftools","query","-l",name).splitlines() == ids
    assert query(name)==original
    with pysam.VariantFile(str(out/name)) as f:
        offset = f.tell()
        assert (offset >> 16) > 0
        for line in original:
            chrom,pos,snp = line.split("\t")[:3]
            assert query(name,"-r",f"{chrom}:{pos}-{pos}")==[line]
            v, = f.fetch(chrom,int(pos)-1,int(pos))
            assert v.id == snp and v.ref=="A" and tuple(v.alts)==("T",)
            for sample, wanted in zip(ids, calls):
                gt, dp, gq = wanted.split(":")
                cell = v.samples[sample]
                assert cell["GT"] == tuple(None if i=="." else int(i) for i in gt.replace("|","/").split("/"))
                assert cell.phased == ("|" in gt)
                assert (cell["DP"],cell["GQ"])==tuple(None if i=="." else int(i) for i in [dp,gq])
    print("PASS",name,"first virtual offset",offset,"BGZF block",offset>>16,
          "indexed queries",len(original),"calls",len(ids)*len(original))
