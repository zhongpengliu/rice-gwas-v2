"""02E 交接测试只在临时目录构造参考、GFF3、已知基因表和 SQLite 小库。"""
from contextlib import closing, redirect_stdout
import gzip
import io
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest

import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE / "02_inputs/scripts")]
import annotations
from common.annotations import annotation_files, annotation_settings
from common.files import content, finish, records, receive, save
from common.inputs import reference
from common.settings import embedded


def gene(name="G1", chrom="contig-A", start=1, end=10):
    return f"{chrom}\tdemo\tgene\t{start}\t{end}\t.\t+\t.\tID={name}\n"


class AnnotationsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.home = self.root / "references" / "Ref"
        self.a = self.home / "02A_baseline"
        self.out = self.home / "02E_v1"
        self.a.mkdir(parents=True)
        self.reference = self.home / "reference.yaml"
        self.reference.write_text("assembly: Demo\nfasta: ref.fa\nchromosome_map: map\nnuclear_chromosomes: 1\n")
        (self.home / "ref.fa").write_text(">contig-A\nACGTACGTAC\n>org\nAC\n")
        (self.home / "ref.fa.fai").write_text("contig-A\t10\t10\t10\t11\norg\t2\t26\t2\t3\n")
        (self.home / "map").write_text("contig-A\t1\n")
        table = self.a / "sequences.tsv"
        save(table, "Reference_Chrom Chrom_ID Length N Ambiguous Blank_Separators",
             [("contig-A", 1, 10, 0, 0, 0), ("org", "", 2, 0, 0, 0)])
        _, sources = reference(self.root, "Ref")
        with redirect_stdout(io.StringIO()):
            finish(self.root, self.a, "Ref", "模拟 02A", dict(sources, sequences=table))
        self.gff = self.home / "genes.gff3"
        self.gff.write_text(gene())

    def declare(self, filename="annotations.yaml", **options):
        cfg = {"assembly": "Demo", "gff3": "genes.gff3", **options}
        (self.home / filename).write_text(yaml.safe_dump(cfg))

    def register(self, tag="v1", manifest="annotations.yaml"):
        with redirect_stdout(io.StringIO()):
            annotations.run(self.root, "Ref", tag, "baseline", manifest)
        return {row["Resource"]: row["Status"] for row in records(
            self.home / ("02E_" + tag) / "compatibility.tsv")}

    def database(self, rows):
        with closing(sqlite3.connect(self.home / "genes.db")) as db:
            db.execute("CREATE TABLE features (id, seqid, start, end, featuretype)")
            db.executemany("INSERT INTO features VALUES (?,?,?,?,'gene')", rows)
            db.commit()

    def test_disabled_and_explicit_missing(self):
        self.assertEqual(annotation_settings(None), {"enabled": False, "manifest": "annotations.yaml"})
        for cfg in ({"enabled": 1}, {"manifest": "../a"}, {"unknown": True}, False):
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                annotation_settings(cfg)
        with self.assertRaisesRegex(ValueError, "annotations.yaml"):
            annotation_files(self.root, "Ref", "annotations.yaml")

    def test_minimal_and_new_manifest(self):
        self.declare()
        original = content(self.reference)
        self.assertEqual(self.register()["ricepilaf"], "DISABLED_3D")
        with self.assertRaises(FileExistsError):
            self.register()
        with gzip.open(self.home / "second.gff3.gz", "wt") as stream:
            stream.write("##sequence-region LG08 1 10\n" + gene("G2", "LG08") + gene("G3", "org", 1, 2))
        self.declare("next.yaml", aliases={"LG08": "contig-A"}, gff3="second.gff3.gz")
        self.register("v2", "next.yaml")
        for folder in (self.a, self.out, self.home / "02E_v2"):
            receive(self.root, folder, "Ref")
        rows = list(records(self.home / "02E_v2" / "annotations.tsv"))
        self.assertEqual([(r["Gene_ID"], r["Chrom_ID"]) for r in rows], [("G2", "1"), ("G3", "")])
        self.assertEqual(embedded(self.home / "02E_v2" / "report.md"), {"manifest": "next.yaml"})
        self.assertEqual(content(self.reference), original)
        self.gff.write_text(gene("G4"))
        with self.assertRaisesRegex(ValueError, "交接内容已改变"):
            receive(self.root, self.out, "Ref")
        receive(self.root, self.home / "02E_v2", "Ref")

    def test_reference_tamper(self):
        self.declare()
        self.reference.write_text(self.reference.read_text().replace("Demo", "Test"))
        with self.assertRaisesRegex(ValueError, "交接内容已改变"):
            self.register()
        self.assertFalse((self.out / "inputs.tsv").exists())

    def test_malformed_or_conflicting(self):
        for i, (line, cfg) in enumerate([
            (gene(), {"assembly": "Another"}),
            (gene(chrom="absent"), {}),
            (gene() + gene("G2", "LG"), {"aliases": {"LG": "contig-A"}}),
            (gene(), {"aliases": {"contig-A": "org"}}),
            (gene(), {"aliases": {"unused": "contig-A"}}),
            (gene(start=0), {}), (gene(start=2, end=1), {}), (gene(end=11), {}),
            (gene() + gene(), {}), (gene(""), {}), (gene().replace("gene", "CDS"), {}),
            ("##gff-version 3\n", {}), ("##sequence-region contig-A 1 11\n"+gene(), {}),
            ("##gff-version 2\n"+gene(), {}), ("##sequence-region contig-A 1\n"+gene(), {}),
            ("broken\n", {}), (gene()+gene("G2", "org", 1, 3), {}),
        ]):
            self.gff.write_text(line)
            self.declare(**cfg)
            with self.subTest(i=i), self.assertRaisesRegex(ValueError, "CONFLICT_STOP"):
                self.register(str(i))
            self.assertFalse((self.home / f"02E_{i}" / "inputs.tsv").exists())

    def test_bad_resource(self):
        (self.home / "link").symlink_to(self.gff)
        for cfg in ({"ricepilaf": "missing.db"}, {"snpeff": "link"}, {"known_genes": "../known"},
                    {"gff3": "missing"}, {"snpeff": "genes.gff3"}, {"typo": 5}):
            self.declare(**cfg)
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                annotation_files(self.root, "Ref", "annotations.yaml")

    def test_resource_provenance(self):
        (self.home / "index.bin").write_bytes(b"sim")
        (self.home / "known.tsv").write_text("Gene_ID\tSymbol\nG1\tA\n")
        source = dict(assembly="Demo", version="sim")
        self.declare(snpeff=dict(source, path="index.bin", gff3_sha256=content(self.gff),
                                 fasta_sha256=content(self.home / "ref.fa")),
                     known_genes=dict(source, path="known.tsv"))
        status = self.register()
        self.assertEqual(status["snpeff"], "SOURCE_MATCH")
        self.assertEqual(status["known_genes"], "MATCH")
        self.declare(known_genes=dict(source, path="known.tsv", id_column="Missing_ID"))
        with self.assertRaisesRegex(ValueError, "Missing_ID"):
            self.register("bad_id")
        self.declare(ricepilaf=dict(source, path="index.bin"))
        with self.assertRaisesRegex(ValueError, "RicePilaf 索引"):
            self.register("bad_index")
        self.declare(snpeff=dict(source, path="index.bin", gff3_sha256="different"))
        with self.assertRaisesRegex(ValueError, "CONFLICT_STOP"):
            self.register("bad")

    def test_ricepilaf_status(self):
        self.database([("G1", "chr01", 1, 10)])
        info = dict(path="genes.db", assembly="Demo", aliases={"chr01": "contig-A"})
        self.declare(ricepilaf=info)
        self.assertEqual(self.register()["ricepilaf"], "UNVERIFIED")
        self.declare(ricepilaf=dict(info, version="sim"))
        self.assertEqual(self.register("ready")["ricepilaf"], "COMPATIBLE_4D")
        self.gff.write_text(gene() + gene("G2"))
        self.assertEqual(self.register("partial")["ricepilaf"], "UNVERIFIED")
        self.gff.write_text(gene(start=2))
        with self.assertRaisesRegex(ValueError, "CONFLICT_STOP"):
            self.register("mismatch")


if __name__ == "__main__":
    unittest.main(verbosity=2)
