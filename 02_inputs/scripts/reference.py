"""02A 逐条核对 FASTA、FAI 和染色体表。完成后查看 sequences.tsv 与 report.md。"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.fasta import check_fasta
from common.files import arguments, location, fresh, finish, save
from common.inputs import reference
from common.paths import distinct_files


def run(root,reference_id,run, reserved=None):
    out=fresh(location(root,"references",reference_id,"02A",run), reserved)
    cfg,files=reference(root,reference_id)
    distinct_files(files)
    seqs=check_fasta(files)
    mapping={}
    for row in files["chromosome_map"].read_text(encoding="utf-8-sig").splitlines():
        name,key=row.split("\t")
        if name in mapping or name not in seqs or str(int(key))!=key:
            raise ValueError(f"重复、未登记序列或非规范编号 {row}")
        mapping[name]=int(key)
    if sorted(mapping.values())!=list(range(1,cfg["nuclear_chromosomes"]+1)):
        raise ValueError("目标序列的整数编号必须逐一对应 1 至 N")
    table=out/"sequences.tsv"
    save(table,"Reference_Chrom Chrom_ID Length N Ambiguous Blank_Separators",
         ([k,mapping.get(k,""),v["bp"],v["N"],v["other"],v["separators"]] for k,v in seqs.items()))
    finish(root,out,reference_id,f"{cfg['assembly']} 共 {len(seqs)} 条序列，其中 {len(mapping)} 条目标染色体。"
           "序列与索引全长回读一致。其他序列仅登记。",dict(files,sequences=table))


if __name__=="__main__":
    run(**vars(arguments(__doc__,"reference_id").parse_args()))
