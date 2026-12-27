"""从同版源码、已编译的 GMAT wheel 或官方 wheel 制作单个可锁定包。"""
import sys
import zipfile
from package import ROOT, TOOLS, build, copy, rpath


def susie(prefix):
    src = TOOLS / "fine-mapping-inf"
    lib = prefix / "lib/python3.13/site-packages"
    copy(src / "susieinf/susieinf.py", lib / "susieinf.py")
    copy(src / "LICENSE", prefix / "share/licenses/susieinf/LICENSE")
    meta = lib / "susieinf-1.4.dist-info"
    meta.mkdir()
    (meta / "METADATA").write_text("Metadata-Version: 2.1\nName: susieinf\nVersion: 1.4\n")


def ricepilaf(prefix):
    src = TOOLS / "ricepilaf"
    dst = prefix / "share/ricepilaf"
    for section in ("callbacks", "config", "LICENSE"):
        copy(src / section, dst / section)


def wheel(prefix, pattern, py):
    source, = ROOT.glob(pattern)
    lib = prefix / f"lib/python{py}/site-packages"
    with zipfile.ZipFile(source) as archive:
        for file in archive.namelist():
            if file.endswith("/"):
                continue
            if ".data/data/" in file:
                target = prefix / file.split(".data/data/")[1]
            else:
                target = lib / file
            if not target.resolve().is_relative_to(prefix):
                raise ValueError(file)
            target.parent.mkdir(exist_ok=True, parents=True)
            target.write_bytes(archive.read(file))
    if py == "3.9":
        for ext in ("_cread_plink_bed.abi3.so", "_cremma_epi_eff_cpu.abi3.so"):
            rpath(lib / ext, "$ORIGIN/../..")


packages = {
    "susieinf": ("analysis", "susieinf", "1.4", ["python 3.13.*", "numpy", "scipy"], susie),
    "ricepilaf": ("ricepilaf", "ricepilaf-summary", "0.0.0+77e12db",
                  ["python 3.10.*", "numpy", "pandas", "scipy", "gffutils", "regex", "dash",
                   "networkx", "python-dotenv", "plotly", "pyyaml", "dash-bootstrap-components"], ricepilaf),
    "gmat": ("remmax", "gmat", "2020.4.9", ["python 3.9.*", "libgomp", "cffi", "numpy",
              "pandas", "scipy", "pandas-plink", "tqdm"],
             lambda p: wheel(p, "compiled-gmat/gmat-2020.4.9-cp39-*.whl", "3.9")),
    "plotly": ("ricepilaf", "plotly", "7.2.0", ["python 3.10.*", "narwhals >=1.15.1", "packaging"],
               lambda p: wheel(p, "sources/plotly-7.2.0-py3-none-any.whl", "3.10")),
    "pyyaml": ("ricepilaf", "pyyaml", "6.0.4", ["python 3.10.*"],
               lambda p: wheel(p, "sources/pyyaml-6.0.4-cp310-*.whl", "3.10")),
}
build(*packages[sys.argv[1]])
