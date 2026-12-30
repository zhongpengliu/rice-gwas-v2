"""只在 01 的 ricepilaf 环境运行。读取已核验的 app_data，缓存留在本次作业的临时目录。"""
from pathlib import Path
import json
import sys

import pandas as pd


def score(interval, expected, cfg):
    from callbacks.lift_over import util as lift
    from callbacks.summary import util
    null=util.NULL_PLACEHOLDER
    parsed=lift.get_genomic_intervals_from_input(interval)
    if lift.is_error(parsed) or parsed[0].chrom!=interval.split(":")[0]:
        raise ValueError("RicePilaf 无法无损解析已登记的序列名 "+interval)
    table,ids=lift.get_genes_in_Nb(interval)
    def check(names):
        if set(names)!=set(expected) or len(names)!=len(expected):
            raise ValueError(f"有参考基因却返回空表、额外或重复基因 {interval}")
    check(ids)
    check(table["Name"])
    # 等价于按同源群连接并去重，避免多个参考间的笛卡尔积。
    def pairs(data):
        for group,name in data[["OGI","Name"]].itertuples(index=False,name=None):
            yield None if pd.isna(group) else group, null if pd.isna(name) else name
    anchors=list(pairs(table))
    relatives={group:set() for group,_ in anchors}
    for ref in lift.other_ref_genomes:
        if ref=="Nipponbare":
            continue
        for group,name in pairs(lift.get_genes_in_other_ref(ref,interval)):
            if group in relatives and name!=null:
                relatives[group].add(name)
    rows=[(null if og is None else og,g,*sorted(relatives[og])) for og,g in anchors]
    frames=[util.get_liftover_summary(rows),util.get_qtl_summary(interval),util.get_pubmed_summary(interval),
            util.get_coexpression_summary(interval,ids,[],cfg["network"],cfg["algorithm"],cfg["module_size"])]
    result={g:[] for g in expected}
    for frame in frames:
        check(frame["Name"])
        for gene,counts in frame.set_index("Name").iterrows():
            numbers=pd.to_numeric(counts,errors="raise")
            if numbers.empty or not all(pd.notna(x) and x>=0 and float(x).is_integer() for x in numbers):
                raise ValueError(f"RicePilaf 分项无效 {interval} {gene}")
            result[gene].append(sum(map(int,numbers)))
    return result


if __name__=="__main__":
    library=(Path(sys.prefix)/"share/ricepilaf").resolve(strict=True)
    sys.path.insert(0,str(library))
    from callbacks.lift_over import util as lift
    from callbacks.summary import util as summary
    if not all(Path(m.__file__).resolve().is_relative_to(library) for m in (lift,summary)):
        raise RuntimeError("RicePilaf 必须来自共享 Pixi 环境")
    data=json.loads(Path("query.json").read_text())
    result={key:score(key,names,data["settings"]) for key,names in data["regions"].items()}
    Path("answer.json").write_text(json.dumps(result,allow_nan=False))
    print("RicePilaf",len(result),"intervals",sum(map(len,result.values())),"gene rows")
