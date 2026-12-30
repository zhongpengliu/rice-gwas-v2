"""python -I -B tests/test_cache.py。使用模拟入口和本版 Pixi，核对 Python 子进程禁写缓存。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import os
import subprocess
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from native import BASE, launch


class BytecodeProtection(unittest.TestCase):
    def test_workflow_and_child(self):
        # 父进程未激活 Pixi。用同一解释器模拟 workflow 和未显式传 -B 的下级任务。
        with TemporaryDirectory() as tmp, patch.dict(os.environ):
            os.environ.pop("PYTHONDONTWRITEBYTECODE", None)
            root = Path(tmp)
            tools = root/"workflow/bin"
            tools.mkdir(parents=True)
            (tools/"python").symlink_to(sys.executable)
            (tools/"probe.py").write_text("value = 1\n")
            (tools/"snakemake").write_text("""import sys, subprocess
assert sys.dont_write_bytecode
import probe
subprocess.run([sys.executable, "-c", "import sys; assert sys.dont_write_bytecode; import probe"],
               cwd=sys.path[0], check=True)
""")
            with patch.object(sys, "prefix", str(root/"analysis")):
                result = launch(root/"project.yaml", "example")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(list(root.rglob("*.pyc")), [])

    def test_clean_environment(self):
        # 从空白 shell、已激活的 workflow、线程值不同的调度环境启动同一条命令。
        keys = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "PYTHONDONTWRITEBYTECODE", "PYTHONNOUSERSITE", "MPL_IGNORE_SYSTEM_FONTS")
        script = BASE / "01_software/run_env.sh"
        check = ("import os, sys; assert sys.dont_write_bytecode; "
                 "assert all(os.environ.get(k) == '1' for k in sys.argv[1:])")
        for value in (None, "1", "8"):
            with self.subTest(value=value):
                env = {k: v for k, v in os.environ.items() if k not in keys}
                if value is not None:
                    env.update(dict.fromkeys(keys, value))
                subprocess.run(["bash", script, "analysis", "python", "-s", "-c", check, *keys],
                               env=env, cwd=BASE, check=True)

    def test_activation(self):
        with TemporaryDirectory() as tmp:
            software = Path(tmp)/"01_software"
            (software/".pixi/envs/workflow").mkdir(parents=True)
            (software/"pixi.toml").touch()
            (software/"bin").mkdir()
            pixi = software/"bin/pixi"
            pixi.write_text("#!/bin/sh\necho unset PYTHONDONTWRITEBYTECODE\n")
            pixi.chmod(0o700)
            subprocess.run(["bash", "-c", 'source "$1" && test "$(printenv PYTHONDONTWRITEBYTECODE)" = 1',
                            "test", BASE/"activate.sh"], cwd=tmp, check=True)


if __name__ == "__main__":
    unittest.main()
