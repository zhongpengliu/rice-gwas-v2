"""模拟三亚群、打乱过的材料顺序、完整编码模型和低质量位点。只接收尚不存在的目录。"""
from pathlib import Path
import sys
import pysam
import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common.settings import load_yaml
from m4_assets import coding
from m4_split import launch_sim
from simulate_05 import prepare
from simulate_06 import prepare as phenotype


def synthetic(root):
    prepare(root,"Small")
    panel=root/"panels/Small"
    ref=root/"references/Plant"
    target=panel/"more.vcf"
    with target.open("x") as out:
        for line in (panel/"input.vcf").read_text().splitlines():
            print(line,file=out)
            if line.startswith("LG_01\t3101\t"):
                # 六类额外位点。前四个必须被排除，后两个恰好为上限。
                for i,pos in enumerate([3451,3501,3521,3551,3571,3591]):
                    values=["0/0:15:40" if n%2 else "1/1:15:40" for n in range(90)]
                    if i==0:
                        values=["1/1:2:40"]*90
                    if i==1:
                        values=["0/0:15:40"]*90
                    if i in (2,5):
                        n=10 if i==2 else 9
                        values[:n]=["0/1:15:40"]*n
                    if i in (3,4):
                        n=10 if i==3 else 9
                        values[20:20+n]=["1/1:1:40"]*n
                    print("LG_01",pos,".","A","G",60,"PASS",".","GT:DP:GQ",*values,file=out,sep="\t")
    pysam.tabix_compress(str(target),str(target)+".gz")
    pysam.tabix_index(str(target)+".gz",preset="vcf")
    (panel/"panel.yaml").write_text("genotype: more.vcf.gz\n")
    records=(ref/"demo.fa").read_text().strip().splitlines()
    with (ref/"coding.fa").open("x") as f:
        for i in range(len(records)//2):
            dna=list(records[i*2+1])
            sites=[[3101,20101,12101,14101,16101,22101],[7101],[52101,47101,49001]][i]
            for j,pos in enumerate(sites):
                start=pos-99-j%3
                end=start+(1298 if i==0 and j==0 else 299)
                minus=i==2 or j%2
                dna[start-1:start+2]="TTA" if minus else "ATG"
                dna[end-3:end]="CAT" if minus else "TAA"
            print(records[i*2],"".join(dna),sep="\n",file=f)
    pysam.faidx(str(ref/"coding.fa"))
    r=load_yaml(ref/"reference.yaml")
    r.update(fasta="coding.fa")
    (ref/"reference.yaml").write_text(yaml.safe_dump(r))


def run(root):
    synthetic(root)
    cfg=load_yaml(root/"demo.yaml")
    for target in ("input_reference","input_panel","genotype_qc"):
        launch_sim(cfg,target,target)
    coding(root,"multi")
    cfg["annotations"]=dict(enabled=True,manifest="annotations_multi.yaml")
    pop=cfg["population_structure"]
    for name in ("hd_panel","sparse_panel","meff","rmvp_shared","emmax_shared"):
        pop[name]["enabled"]=True
    pop["ancestry"].update(enabled=True,k_min=2,k_max=3,seeds=[2026,2027])
    for target in ("input_annotations","population_structure"):
        launch_sim(cfg,target,target)
    phenotype(root,"Small","NewStudy")
    c=load_yaml(root/"NewStudy.yaml")
    c.update(annotations=cfg["annotations"],population_structure=pop)
    for name in ("emmax","emmax_k","blink","mlmm","rmvp_mlm","farmcpu","blupmrmlm","bpea"):
        c["gwas"][name]["enabled"]=True
    c["post_gwas"]={k:dict(enabled=True) for k in
        ("magma","consensus","finemap","functional","prioritize","haplotype","correction")}
    c["post_gwas"]["haplotype"].update(use_ancestry=True)
    launch_sim(c,"gwas","assoc")
    launch_sim(c,"post_gwas","full")


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())
