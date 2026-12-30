"""模拟 LD 图检查。以独立 PDF 引擎读回并比较原始 PNG，检查空白、色标和图形。"""
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image

src, out = (Path(x).resolve() for x in sys.argv[1:])
out.mkdir()
script = Path(__file__).resolve().parent / "kernels/render_ld.py"
tools = Path(sys.prefix)/"bin"
svg = src/"local.svg"
assert ET.parse(svg).getroot().tag.endswith("svg")


def run(target):
    subprocess.run([sys.executable, "-I", "-B", script, svg, target], check=True)


with ThreadPoolExecutor(2) as pool:
    list(pool.map(run, [out/"first", out/"second"]))
png = out/"first/local.png"
assert png.read_bytes() == (out/"second/local.png").read_bytes()
negative = subprocess.run([sys.executable,"-I","-B",script,svg,out/"first"],capture_output=True)
assert negative.returncode != 0 and b"FileExistsError" in negative.stderr
pdf = out/"first/local.pdf"
info = subprocess.check_output([tools/"pdfinfo",pdf], text=True)
assert any(line.split()==["Pages:","1"] for line in info.splitlines())
text = subprocess.check_output([tools/"pdftotext",pdf,"-"], text=True)
assert "0.0" in text and "1.0" in text
subprocess.run([tools/"pdftoppm","-singlefile","-png","-r","96",pdf,out/"readback"], check=True)
def colors(path):
    with Image.open(path) as im:
        assert im.format=="PNG" and min(im.size)>100
        a = np.asarray(im.convert("RGB"),dtype=float)/255
        bottom = a[int(.88*len(a)):]
        assert bottom.std() > .04 and a.std() > .07
        assert ((a.max(axis=2)-a.min(axis=2)) > .25).mean() > .005
        return a
a = colors(png)
b = colors(out/"readback.png")
assert max(abs(x-y) for x,y in zip(a.shape,b.shape)) <= 1
h,w=min(len(a),len(b)),min(a.shape[1],b.shape[1])
diff=np.mean(np.abs(a[:h,:w]-b[:h,:w]))
assert diff < .04, diff
print("PASS LD export", a.shape, b.shape, "PDF-PNG mean absolute difference", diff, "parallel, no overwrite")
