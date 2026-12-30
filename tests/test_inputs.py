"""仅生成临时模拟输入。运行结束销毁测试副本，不访问研究数据。"""
from contextlib import redirect_stdout
import io
from pathlib import Path
import sys
import tempfile
import unittest

from openpyxl import Workbook
import pysam
import pysam.bcftools
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE / "02_inputs/scripts")]
import reference, genotype, phenotype, match
from common.files import records, receive

IDS = ["001", "1", "S01", "S01_A", "NA"]


def config(path, **values):
    path.write_text(yaml.safe_dump(values, allow_unicode=True), encoding="utf8")


def make_reference(home):
    home.mkdir(parents=True)
    config(home / "reference.yaml", assembly="Demo", fasta="ref.fa",
           chromosome_map="map", nuclear_chromosomes=2)
    (home / "ref.fa").write_text(">scaf-A desc\nACGTAC\nTTGACA\n\n>alt2\nAAAAAA\n>extra\nNAMGR\n")
    (home / "map").write_text("scaf-A\t1\nalt2\t2\n")
    pysam.faidx(str(home / "ref.fa"))


def make_panel(home, ids=IDS, binary=False, wrong_ref=False, no_gt=False, extra=False):
    home.mkdir(parents=True)
    name = "lines.bcf" if binary else "lines.vcf.gz"
    config(home / "panel.yaml", genotype=name, aliases={"lg01": "scaf-A"})
    raw = home / "tmp.vcf"
    header = ["##fileformat=VCFv4.2", "##contig=<ID=lg01,length=12>", "##contig=<ID=alt2,length=6>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids)]
    lines = []
    for chrom, pos, ref in (("lg01", 1, "A"), ("lg01", 3, "T" if wrong_ref else "G"),
                            ("lg01", 6, "C"), ("lg01", 11, "CA"), ("alt2", 3, "A")):
        fmt, gt = ("DP", "3") if no_gt and pos == 3 else ("GT", "0/1")
        fields = [chrom, str(pos), ".", ref, "T" if ref != "T" else "C", ".", ".", ".", fmt, *([gt] * len(ids))]
        lines.append("\t".join(fields))
    raw.write_text("\n".join(header + lines) + "\n")
    if binary:
        pysam.bcftools.view("-Ob", "-o", str(home / name), str(raw), catch_stdout=False)
        pysam.bcftools.index(str(home / name), catch_stdout=False)
    else:
        pysam.tabix_compress(str(raw), str(home / name))
        pysam.tabix_index(str(home / name), preset="vcf")
    if extra:
        (home / "samples.tsv").write_text("Sample_ID\tSubspecies\nS01\tX\n001\tY\n1\tZ\nother\tW\n")


def make_study(home, ids=IDS):
    home.mkdir(parents=True)
    config(home / "study.yaml", phenotype="new.tsv", id_column="material")
    (home / "new.tsv").write_text("material\tvine\t花期\n" + "".join(f"{s}\t0\t{i}\n" for i, s in enumerate(ids)))


def make_book(home):
    home.mkdir(parents=True)
    book = Workbook()
    book.active.title = "ignore"
    tab = book.create_sheet("实测")
    tab.append(["摘要"])
    tab.append(["序", "key", None, "粒长", "日数", "t3"])
    tab.append([1, "001", "A", 0, "#N/A", "NA"])
    tab.append([2, "NA", "B", 9, 10, 11])
    tab.append([3, "1", "B", "=8+2", "3NA4", None])
    tab.append([4, "S01", "C", "0", "#N/A", False])
    tab["E6"].data_type = "s"
    tab.append([5, None, "B", 1, 2, 3])
    book.save(home / "book.xlsx")
    config(home / "study.yaml", phenotype="book.xlsx", worksheet="实测", header_row=2, id_column="key",
           metadata_columns=["序"], unnamed_metadata_positions=[3], unassigned_ids=["NA"])
    (home / "traits.tsv").write_text("Source_Column\tUnit\n日数\td\n")


class Base(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.ref = self.root / "references" / "Ref"
        self.panel = self.root / "panels" / "Demo"
        self.study = self.root / "studies" / "Trial"
        self.a, self.b = self.ref / "02A_v1", self.panel / "02B_r1"
        self.c, self.d = self.study / "02C_r1", self.study / "02D_r1"

    def reference(self):
        make_reference(self.ref)
        reference.run(self.root, "Ref", "v1")

    def genotype(self, **options):
        self.reference()
        make_panel(self.panel, **options)
        genotype.run(self.root, "Demo", "r1", "Ref@v1")

    def phenotype(self, ids=IDS):
        make_study(self.study, ids)
        phenotype.run(self.root, "Trial", "r1")

    def match(self):
        match.run(self.root, "Trial", "r1", "Demo@r1", "r1")


class ReferenceTest(Base):
    def test_lengths_and_mapping(self):
        self.reference()
        rows = list(records(self.a / "sequences.tsv"))
        self.assertEqual([(x["Length"], x["Chrom_ID"]) for x in rows], [("12", "1"), ("6", "2"), ("5", "")])
        self.assertEqual(rows[0]["Blank_Separators"], "1")

    def test_bad_index(self):
        make_reference(self.ref)
        fai = self.ref / "ref.fa.fai"
        fai.write_text(fai.read_text().replace("scaf-A\t12", "scaf-A\t9"))
        with self.assertRaisesRegex(ValueError, "实读"):
            reference.run(self.root, "Ref", "v1")
        self.assertFalse((self.a / "inputs.tsv").exists())

    def test_incomplete_map(self):
        make_reference(self.ref)
        (self.ref / "map").write_text("scaf-A\t1\n")
        with self.assertRaisesRegex(ValueError, "一对应"):
            reference.run(self.root, "Ref", "v1")

    def test_duplicate_map_id(self):
        make_reference(self.ref)
        (self.ref / "map").write_text("scaf-A\t1\nalt2\t1\n")
        with self.assertRaises(ValueError):
            reference.run(self.root, "Ref", "v1")

    def test_overwrite_refused(self):
        self.reference()
        table = (self.a / "inputs.tsv").read_bytes()
        with self.assertRaises(FileExistsError):
            reference.run(self.root, "Ref", "v1")
        self.assertEqual(table, (self.a / "inputs.tsv").read_bytes())

    def test_duplicate_yaml_key(self):
        make_reference(self.ref)
        with (self.ref / "reference.yaml").open("a") as f:
            f.write("fasta: alt.fa\n")
        with self.assertRaisesRegex(ValueError, "重复"):
            reference.run(self.root, "Ref", "v1")


class GenotypeTest(Base):
    def test_tbi_full_ref_and_no_samples_table(self):
        self.genotype()
        rows = list(records(self.b / "samples.tsv"))
        self.assertEqual([r["Sample_ID"] for r in rows], IDS)
        self.assertEqual({r["Metadata_Status"] for r in rows}, {"NO_METADATA"})
        self.assertEqual([x["Records"] for x in records(self.b / "chromosomes.tsv")], ["4", "1"])

    def test_bcf_csi(self):
        self.genotype(ids=["A", "B", "C"], binary=True)
        result = list(records(self.b / "chromosomes.tsv"))
        self.assertEqual([r["Index_Status"] for r in result], ["PASS", "PASS"])
        self.assertEqual(result[0]["Reference_Chrom"], "scaf-A")

    def test_two_indices(self):
        self.reference()
        make_panel(self.panel)
        path = self.panel / "lines.vcf.gz"
        pysam.tabix_index(str(path), preset="vcf", csi=True)
        with self.assertRaisesRegex(ValueError, "多个索引"):
            genotype.run(self.root, "Demo", "r0", "Ref@v1")
        with (self.panel / "panel.yaml").open("a") as f:
            f.write("index: lines.vcf.gz.csi\n")
        genotype.run(self.root, "Demo", "r1", "Ref@v1")
        self.assertTrue(receive(self.root, self.b, "Demo")["index"].name.endswith(".csi"))

    def test_ref_outside_index_probes(self):
        with self.assertRaisesRegex(ValueError, "REF.*lg01:3"):
            self.genotype(wrong_ref=True)

    def test_missing_gt_inside(self):
        with self.assertRaisesRegex(ValueError, "GT.*lg01:3"):
            self.genotype(no_gt=True)

    def test_missing_index(self):
        self.reference()
        make_panel(self.panel)
        (self.panel / "lines.vcf.gz.tbi").rename(self.panel / "hidden")
        with self.assertRaisesRegex(ValueError, "没有索引"):
            genotype.run(self.root, "Demo", "r1", "Ref@v1")

    def test_invalid_alias(self):
        self.reference()
        make_panel(self.panel)
        config(self.panel / "panel.yaml", genotype="lines.vcf.gz", aliases={"lg01": "alt2"})
        with self.assertRaisesRegex(ValueError, "无法唯一"):
            genotype.run(self.root, "Demo", "r1", "Ref@v1")

    def test_duplicate_metadata_id(self):
        self.reference()
        make_panel(self.panel)
        (self.panel / "samples.tsv").write_text("Sample_ID\n001\n001\n")
        with self.assertRaisesRegex(ValueError, "重复"):
            genotype.run(self.root, "Demo", "r1", "Ref@v1")

    def test_broken_index_and_truncated_vcf(self):
        self.reference()
        make_panel(self.panel)
        index = self.panel / "lines.vcf.gz.tbi"
        index.rename(self.panel / "valid")
        index.write_bytes(b"not an index")
        with self.assertRaises((ValueError, OSError)):
            genotype.run(self.root, "Demo", "broken", "Ref@v1")
        index.rename(self.panel / "bad")
        (self.panel / "valid").rename(index)
        file = self.panel / "lines.vcf.gz"
        file.write_bytes(file.read_bytes()[:-28])
        with self.assertRaises((ValueError, OSError)):
            genotype.run(self.root, "Demo", "truncated", "Ref@v1")


class PhenotypeTest(Base):
    def test_no_dictionary(self):
        self.phenotype()
        table = list(records(self.c / "traits.tsv"))
        self.assertEqual(list(table[0]), ["Source_Column", "Name_CN", "Name_EN", "Unit", "Year", "Environment"])
        self.assertEqual([r["Source_Column"] for r in table], ["vine", "花期"])
        self.assertEqual(set(list(table[0].values())[1:]), {"UNKNOWN"})
        self.assertEqual([r["Sample_ID"] for r in records(self.c / "phenotypes.tsv")], IDS)
        self.assertFalse(self.d.exists())

    def test_excel_and_kinds(self):
        make_book(self.study)
        phenotype.run(self.root, "Trial", "r1")
        rows = list(records(self.c / "phenotypes.tsv"))
        self.assertEqual([r["Source_Row"] for r in rows], ["3", "5", "6"])
        self.assertEqual([r["粒长"] for r in rows], ["0", "=8+2", "0"])
        self.assertEqual([r["Unit"] for r in records(self.c / "traits.tsv")], ["UNKNOWN", "d", "UNKNOWN"])
        flags = {r["Address"]: r["Reason"] for r in records(self.c / "issues.tsv")}
        self.assertEqual(flags, {"D3": "ZERO", "E3": "EXCEL_ERROR", "F3": "TEXT", "B4": "NO_SAMPLE_ID",
                                 "D5": "FORMULA_UNEVALUATED", "E5": "TEXT", "F5": "EMPTY",
                                 "D6": "NUMERIC_TEXT", "E6": "TEXT", "F6": "BOOLEAN", "B7": "NO_SAMPLE_ID"})

    def test_csv_preserves_tokens(self):
        self.study.mkdir(parents=True)
        config(self.study / "study.yaml", phenotype="raw.csv", id_column="key", metadata_columns=["name"])
        (self.study / "raw.csv").write_text('name,key,"a,b",c,d,e\n"X,Y",001,3.12000,0002,#N/A,\n')
        phenotype.run(self.root, "Trial", "r1")
        row = next(records(self.c / "phenotypes.tsv"))
        self.assertEqual(list(row.values()), ["001", "2", "3.12000", "0002", "#N/A", ""])

    def test_duplicate_sample(self):
        with self.assertRaisesRegex(ValueError, "重复样本"):
            self.phenotype(["S1", "S1"])
        self.assertFalse((self.c / "inputs.tsv").exists())

    def test_header_metadata_and_width(self):
        make_study(self.study)
        for i, case in enumerate(["material\tz\tz\nA\t2\t3\n", "material\t\ty\nA\t2\t8\n",
                                  "material\ta\nA\t2\t3\n", "notid\tz\nA\t1\n", "material\tz\n"]):
            with self.subTest(case=case), self.assertRaises(ValueError):
                (self.study / "new.tsv").write_text(case)
                phenotype.run(self.root, "Trial", f"h{i}")

    def test_dictionary_invalid(self):
        make_study(self.study)
        for i, case in enumerate(["Source_Column\tDirection\nvine\tHIGH\n", "Source_Column\nabsent\n",
                                  "Source_Column\nvine\nvine\n", "Source_Column\tUnti\nvine\tcm\n"]):
            with self.subTest(case=case), self.assertRaises(ValueError):
                (self.study / "traits.tsv").write_text(case)
                phenotype.run(self.root, "Trial", f"d{i}")

    def test_numeric_ids_in_excel(self):
        self.study.mkdir(parents=True)
        config(self.study / "study.yaml", phenotype="A.xlsx", id_column="key", worksheet="Sheet")
        book = Workbook()
        book.active.append(["key", "x"])
        book.active.append([123, 1])
        book.save(self.study / "A.xlsx")
        with self.assertRaisesRegex(ValueError, "前导零"):
            phenotype.run(self.root, "Trial", "r1")

    def test_escape_or_symlink(self):
        make_study(self.study)
        (self.study / "link.tsv").symlink_to(self.study / "new.tsv")
        for i, path in enumerate(["link.tsv", "../new.tsv", "/tmp/file.tsv"]):
            config(self.study / "study.yaml", phenotype=path, id_column="material")
            with self.subTest(path=path), self.assertRaises(ValueError):
                phenotype.run(self.root, "Trial", f"p{i}")


class MatchTest(Base):
    def test_union_order_and_missing_metadata(self):
        self.genotype(extra=True)
        self.phenotype(["S01_A", "001", "1", "Z"])
        self.match()
        table = list(records(self.d / "sample_map.tsv"))
        self.assertEqual([r["Sample_ID"] for r in table], [*IDS, "Z", "other"])
        self.assertEqual([r["Match_Status"] for r in table],
                         ["MATCH", "MATCH", "GENOTYPE_ONLY", "MATCH", "GENOTYPE_ONLY", "PHENOTYPE_ONLY", "METADATA_ONLY"])
        self.assertEqual([r["Subspecies"] for r in table], ["Y", "Z", "X", "", "", "", "W"])
        self.assertEqual([r["Phenotype_Row"] for r in table], ["3", "4", "", "2", "", "5", ""])
        self.assertEqual([r["Sample_ID"] for r in records(self.d / "issues.tsv") if r["Reason"] == "NO_METADATA"],
                         ["S01_A", "NA", "Z"])

    def test_reuse_panel_new_study_and_reference_version(self):
        self.genotype()
        self.phenotype(IDS[::-1])
        self.match()
        reference.run(self.root, "Ref", "v2")
        home = self.root / "studies" / "Yield"
        make_study(home, ["001", "1", "NA"])
        phenotype.run(self.root, "Yield", "different")
        match.run(self.root, "Yield", "r1", "Demo@r1", "different")
        f = receive(self.root, home / "02D_r1", "Yield")
        self.assertEqual(f["reference_table"], self.a / "inputs.tsv")
        self.assertEqual(f["genotype_table"], self.b / "inputs.tsv")
        self.assertEqual(f["phenotype_table"], home / "02C_different" / "inputs.tsv")
        self.assertEqual(len(list(records(f["matrix"]))), 3)

    def test_no_shared(self):
        self.genotype(ids=["X"])
        self.phenotype(["x"])
        self.match()
        self.assertIn("LIMITED", (self.d / "report.md").read_text())
        self.assertEqual(len(list(records(self.d / "sample_map.tsv"))), 2)

    def test_same_length_source_replaced(self):
        self.genotype()
        self.phenotype()
        file = self.study / "new.tsv"
        file.write_text(file.read_text().replace("S01", "S02"))
        with self.assertRaisesRegex(ValueError, "交接内容已改变"):
            self.match()
        self.assertFalse((self.d / "inputs.tsv").exists())

    def test_wrong_batch(self):
        self.genotype()
        self.phenotype()
        folder = self.study / "02C_r2"
        folder.mkdir()
        (folder / "inputs.tsv").write_bytes((self.c / "inputs.tsv").read_bytes())
        with self.assertRaisesRegex(ValueError, "批次"):
            match.run(self.root, "Trial", "r1", "Demo@r1", "r2")

    def test_reserved_id_collision(self):
        self.genotype()
        make_book(self.study)
        phenotype.run(self.root, "Trial", "r1")
        with self.assertRaisesRegex(ValueError, "ID 冲突"):
            self.match()

    def test_multiple_sizes(self):
        self.genotype(ids=[f"id{i:03d}" for i in range(17)])
        self.study.mkdir(parents=True)
        config(self.study / "study.yaml", id_column="x", phenotype="wide.tsv")
        table = self.study / "wide.tsv"
        with table.open("x") as f:
            print("x", *(f"trait{k}" for k in range(501)), sep="\t", file=f)
            for i in reversed(range(17)):
                print(f"id{i:03d}", *range(501), sep="\t", file=f)
        phenotype.run(self.root, "Trial", "r1")
        self.match()
        self.assertEqual(len(list(records(self.c / "traits.tsv"))), 501)
        self.assertEqual([x["Phenotype_Row"] for x in records(self.d / "sample_map.tsv")],
                         [str(n) for n in range(18, 1, -1)])


if __name__ == "__main__":
    with redirect_stdout(io.StringIO()):
        unittest.main(verbosity=2)
