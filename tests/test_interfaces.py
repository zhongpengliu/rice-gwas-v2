"""python -I -B tests/test_interfaces.py [--preview]。用步骤编号模拟已交付件，不运行模型。"""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.interfaces import preview_interface, validate_interfaces
from common.plan import PARENTS, TARGETS

# 独立列出蓝图要求。每种选择均测试恰好齐全、额外存在无关产物、逐件缺失。
CASES = [
    ("06A", {}, "02B 03E 04D 05B 05C"),
    ("06B", {}, "06A"),
    ("06C", {}, "06A 06B"),
    ("06D", {"emmax": {"sxx_check": False}}, "06A 05J"),
    ("06D", {"emmax": {"sxx_check": True}}, "06A 05J"),
    ("06E", {}, "06A 06B 06C"),
    ("06F", {}, "06A"),
    ("06G", {}, "06A 02B 05A"),
    ("06H", {"multilocus": {"markers": "dense"}}, "06A 05F"),
    ("06H", {"multilocus": {"markers": "full"}}, "06A"),
    ("06I", {"multilocus": {"markers": "dense"}}, "06A 05C 05F"),
    ("06I", {"multilocus": {"markers": "full"}}, "06A 05C"),
    ("06J", {}, "06A"),
    ("06K", {}, "06A 05I"),
    ("06L", {}, "06A 05J"),
    ("06M", {"farmcpu": {"genotype_source": "panel"}}, "06A"),
    ("06M", {"farmcpu": {"genotype_source": "rmvp_shared"}}, "06A 05I"),
    ("06N", {}, "06A 05G"),
    ("06O", {}, "06A 05G"),
    ("06P", {"bpea": {"source_model": "rmvp_mlm"}}, "02E 03E 06A 06K"),
    ("06P", {"bpea": {"source_model": "gemma"}}, "02E 03E 06A 06B"),
]


class InterfacesTest(unittest.TestCase):
    def test_exact_requirements_and_missing_inputs(self):
        all_steps = set(PARENTS) | set(validate_interfaces())
        for step, cfg, expected in CASES:
            needed = tuple(expected.split())
            with self.subTest(step=step, cfg=cfg):
                self.assertEqual(preview_interface(step, set(needed), cfg), needed)
                self.assertEqual(preview_interface(step, all_steps, cfg), needed)
            for parent in needed:
                with self.subTest(step=step, cfg=cfg, missing=parent):
                    hint = "snakemake " + TARGETS[parent] if parent in TARGETS else "待 M2 交付"
                    with self.assertRaisesRegex(ValueError, f"{step} 缺少 {parent}.*{hint}"):
                        preview_interface(step, all_steps - {parent}, cfg)

    def test_defaults_and_old_configuration(self):
        defaults = validate_interfaces(None, None)
        self.assertEqual(defaults["06H"], ("06A", "05F"))
        self.assertEqual(defaults["06I"], ("06A", "05C", "05F"))
        self.assertEqual(defaults["06M"], ("06A",))
        self.assertEqual(defaults["06P"], ("02E", "03E", "06A", "06K"))
        old = {"design": {"pcs": 4}, "multilocus": {"markers": "dense", "window": 100,
               "step": 50, "r2": 0.30, "seed": 2026}, "emmax": {"enabled": False}}
        self.assertEqual(validate_interfaces(old), defaults)
        self.assertTrue(set(defaults) <= set(PARENTS))

    def test_missing_command_names(self):
        for step, cfg, command in [
            ("06H", {}, "pop_hd_panel"),
            ("06I", {}, "pop_hd_panel"),
            ("06M", {"farmcpu": {"genotype_source": "rmvp_shared"}}, "pop_rmvp_shared"),
            ("06P", {"bpea": {"enabled": True}}, "input_annotations"),
        ]:
            with self.assertRaisesRegex(ValueError, "snakemake " + command):
                preview_interface(step, {"06A", "05C", "06K", "03E"}, cfg)

    def test_reject_unknown_sources_and_ambiguous_types(self):
        for cfg in [[], {"bpea": None}, {"bpea": {"source_model": "both"}},
                    {"bpea": {"source_mode": "gemma"}}, {"bpea": {"enabled": "true"}},
                    {"bpea": {"p1": True}}, {"bpea": {"p1": float("nan")}},
                    {"emmax": {"sxx_check": 1}}, {"multilocus": {"markers": "auto"}},
                    {"farmcpu": {"genotype_source": "if_exists"}}]:
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                validate_interfaces(cfg)

    def test_source_runs_and_site_limits(self):
        a = {"batch_id": "A", "06A": "r1", "07E": "r2", "07F": "r2"}
        b = {"batch_id": "B", "06A": "r3", "07E": "r4", "07F": "r4"}
        for sources in ([], [a], [a, b], [b, a]):
            validate_interfaces(None, {"correction": {"source_runs": sources},
                                      "haplotype": {"site_max_missing": 0, "site_max_het": 1}})
        for sources in (None, ["r1", "r2"], [a, {**b, "06A": "../path"}],
                        [a, {"batch_id": "B"}], [a, {**b, "07G": "extra"}],
                        *([a, {**b, key: a[key]}] for key in a)):
            with self.subTest(sources=sources), self.assertRaises(ValueError):
                validate_interfaces(None, {"correction": {"source_runs": sources}})
        for bad in (-0.1, 1.01, float("inf"), "0.2", True):
            with self.assertRaises(ValueError):
                validate_interfaces(None, {"haplotype": {"site_max_het": bad}})


if __name__ == "__main__":
    if sys.argv[1:] == ["--preview"]:
        print("M1 模拟接口，仅列出直接前置，不执行模型或提交任务")
        for step, cfg, expected in CASES:
            parents = preview_interface(step, set(expected.split()), cfg)
            print(step, cfg or "默认", "←", *parents)
        print("模拟缺件")
        for step, cfg, expected in CASES:
            if step not in {"06H", "06I", "06M", "06P"}:
                continue
            try:
                preview_interface(step, {"06A", "05C", "03E"}, cfg)
            except ValueError as exc:
                print(exc)
    else:
        unittest.main()
