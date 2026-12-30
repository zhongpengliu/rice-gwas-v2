"""在 01 的 ricepilaf 环境用 python -I -B 运行。临时小库只验原生查询和计数。"""
import os
from pathlib import Path
import pickle
import sys
from tempfile import TemporaryDirectory


def make_data():
    import gffutils

    # 全部为模拟编号。另两条记录用于发现跨区间、跨染色体误读。
    genes = [("LOC_OsSIM_A", "Chr01", 10, 20), ("LOC_OsSIM_B", "Chr01", 50, 65),
             ("LOC_OsSIM_C", "Chr01", 120, 170), ("LOC_OsSIM_D", "Chr02", 10, 20)]
    data = Path("static/app_data")
    db = data / "annotations/Nb/IRGSPMSU.gff.db"
    db.parent.mkdir(parents=True)
    gff = "##gff-version 3\n" + "".join(
        f"{chrom}\tsim\tgene\t{start}\t{end}\t.\t+\t.\tID={name}\n"
        for name, chrom, start, end in genes
    )
    result = gffutils.create_db(gff, dbfn=str(db), from_string=True,
                                disable_infer_genes=True, disable_infer_transcripts=True)
    result.conn.close()
    descriptions = data / "gene_descriptions/Nb/Nb_gene_descriptions.csv"
    descriptions.parent.mkdir(parents=True)
    descriptions.write_text("Gene_ID,Description,UniProtKB/Swiss-Prot\n" + "".join(
        f"{name},simulated,PROT{i}\n" for i, (name, *_) in enumerate(genes)), encoding="utf8")

    tables = {
        "gene_id_mapping/ogi_mapping/Nb_to_ogi": {g[0]: f"OG{i}" for i, g in enumerate(genes)},
        "gene_id_mapping/msu_mapping/msu_to_rap": {g[0]: [] for g in genes},
        "gene_id_mapping/iric_mapping/msu_to_iric": {},
        "iric_data/interpro": {}, "iric_data/pfam": {},
        "qtaro/qtaro": {"LOC_OsSIM_A": {"size": {"length": ["sim-A", "sim-B"]}}},
        "text_mining/pubmed_per_gene": {"LOC_OsSIM_A": {"sim-1": 2},
                                         "LOC_OsSIM_B": {"sim-2": 1, "sim-3": 1}},
    }
    for name, table in tables.items():
        path = data / (name + ".pickle")
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as out:
            pickle.dump(table, out)


def check_interval(interval, expected):
    from callbacks.lift_over.util import get_genes_in_Nb
    from callbacks.summary import util

    # 原生空表为一行占位符，首次查询和缓存回读的 ID 列表不同。两次都不应计作基因。
    missing = util.NULL_PLACEHOLDER
    for _ in range(2):
        table, ids = get_genes_in_Nb(interval)
        for names in (table["Name"].tolist(), ids):
            if sorted(x for x in names if x != missing) != sorted(expected):
                raise ValueError(f"{interval} 返回基因异常 {names}")
    qtl = util.get_qtl_summary(interval)
    pubs = util.get_pubmed_summary(interval)
    # 重复的同源编号只算一次，缺项不计入。使用原生函数汇总手工构造的同源关系。
    others = {"OG0": ["sim-X", "sim-X", "sim-Y"], "OG1": [missing]}
    rows = [(og, gene, *others.get(og, [])) for og, gene in zip(table["OGI"], table["Name"])]
    lift = util.get_liftover_summary(rows)
    for i, (frame, key) in enumerate(((qtl, "# QTL Analyses"), (pubs, "# PubMed Article IDs"),
                                      (lift, "# Orthologs"))):
        counts = sorted(zip(frame["Name"], frame[key]))
        target = sorted((gene, values[i]) for gene, values in expected.items())
        if not expected and counts == [(missing, 0)]:
            counts = []
        if counts != target:
            raise ValueError(f"{interval} {key} 实际 {counts}，预期 {target}")
    print("PASS RicePilaf", interval, "genes", len(expected), "QTL/PubMed/orthologs", expected)


def main():
    if not sys.flags.isolated or not sys.dont_write_bytecode:
        raise SystemExit("请使用 ricepilaf 环境的 python -I -B")
    source = (Path(sys.prefix) / "share/ricepilaf").resolve(strict=True)
    sys.path.insert(0, str(source))
    original = Path.cwd()
    with TemporaryDirectory(prefix="ricepilaf-mini-") as tmp:
        os.chdir(tmp)
        try:
            from callbacks.lift_over import util as lift
            from callbacks.summary import util as summary
            for module in (lift, summary):
                if not Path(module.__file__).resolve().is_relative_to(source):
                    raise RuntimeError(f"非当前 Pixi 环境的 RicePilaf {module.__file__}")
            make_data()
            check_interval("Chr01:19-55", {"LOC_OsSIM_A": (2, 1, 2), "LOC_OsSIM_B": (0, 2, 0)})
            check_interval("Chr01:21-49", {})
        finally:
            os.chdir(original)


if __name__ == "__main__":
    main()
