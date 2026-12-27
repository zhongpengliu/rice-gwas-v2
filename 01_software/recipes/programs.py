"""每次输入一个命令包名。原版二进制、原版本地重编译或原版脚本按下表分开。"""
from pathlib import Path
import sys
from package import ROOT, TOOLS, INPUT, build, copy, executable, rpath


def ldblockshow(root):
    copy(ROOT / "compiled-LDBlockShow/LDBlockShow", root / "bin/LDBlockShow")
    src = INPUT / "LDBlockShow-1.40"
    copy(src / "LICENSE", root / "share/licenses/ldblockshow/LICENSE")
    # 保留原 SVG 生成代码。旧的可选导出路径也只准使用本项目的 Pixi 分析环境。
    code = (src / "bin/ShowLDSVG").read_text()
    if code.count('"/usr/bin/convert"') != 2:
        raise ValueError("请检查 ShowLDSVG 的转换路径")
    code = code.replace("#!/usr/bin/perl -w", "#!/usr/bin/env -S perl -w")
    code = code.replace('use lib "/hwfssz4/BC_PUB/Software/03.Soft_ALL/PerlInfo/lib/perl5/";', '')
    head, sep, _ = code.partition("my $AAFlag=0;")
    if not sep or 'print OUT $svg->xmlify();' not in head:
        raise ValueError("ShowLDSVG 版本不符")
    code = head + (ROOT / "svg_export.pl").read_text()
    executable(root / "bin/ShowLDSVG", code)


def poplddecay(root):
    copy(ROOT / "compiled-PopLDdecay/PopLDdecay", root / "bin/PopLDdecay")
    src = INPUT / "PopLDdecay-3.42"
    copy(src / "LICENSE", root / "share/licenses/poplddecay/LICENSE")
    for script in ("Plot_OnePop.pl", "Plot_MultiPop.pl"):
        code = (src / "bin" / script).read_text()
        executable(root / "bin" / script, code.replace("#!/usr/bin/perl -w", "#!/usr/bin/env -S perl -w"))


def poppler(root):
    # 仅安装旧流程用的两个命令，libpoppler 与其他工具隔离。
    copy(INPUT / "pdf/COPYING", root / "share/licenses/pdf-tools/COPYING")
    copy(INPUT / "pdf/libpoppler.so.104", root / "libexec/pdf-tools/libpoppler.so.104")
    for name in ("pdfinfo", "pdftotext"):
        copy(INPUT / "pdf" / name, root / "bin" / name)
        rpath(root / "bin" / name, "$ORIGIN/../libexec/pdf-tools")


def emmax(root):
    # 与原镜像同一套 libm 等运行库。只限这两个命令使用，不修改全局 LD_LIBRARY_PATH。
    target = root / "libexec/emmax"
    copy(ROOT / "emmax-runtime", target / "lib")
    for name in ("emmax-intel64", "emmax-kin-intel64"):
        copy(INPUT / "emmax-intel-binary-20120210" / name, target / name)
        executable(root / "bin" / name, (ROOT / "emmax.sh").read_text())


def magma(root):
    # 仅供原用户本人私有使用，程序原样保留，禁止共享发布。
    source = INPUT / "magma_v1.10"
    copy(source / "magma", root / "bin/magma")
    for f in ("README", "CHANGELOG", "manual_v1.10.pdf"):
        copy(source / f, root / "share/magma" / f)


def snpeff(root):
    copy(INPUT / "snpEff", root / "share/snpeff")
    executable(root / "bin/snpEff", """#!/bin/sh
set -eu
bin=$(dirname "$0")
exec "$bin/java" -jar "$bin/../share/snpeff/snpEff.jar" "$@"
""")


programs = {
    "gemma": ("gwas", "gemma", "0.98.5", [],
              lambda p: copy(INPUT / "gemma", p / "bin/gemma")),
    "old-plink": ("genotype", "plink", "1.90b4.6", [],
                  lambda p: copy(INPUT / "LDBlockShow-1.40/bin/plink", p / "bin/plink")),
    "host-plink": ("gwas", "plink", "1.90b7.2", [],
                   lambda p: copy(TOOLS / "plink", p / "bin/plink")),
    "ldblockshow": ("genotype", "ldblockshow", "1.40",
                    ["perl", "perl-svg", "libgcc >=14", "libstdcxx >=14", "libzlib",
                     "plink ==1.90b4.6", "which", "coreutils", "gzip"], ldblockshow, 2),
    "poplddecay": ("genotype", "poplddecay", "3.42",
                   ["perl", "libgcc >=14", "libstdcxx >=14", "libzlib"], poplddecay),
    "poppler": ("genotype", "rice-pdf-tools", "20.11.0", ["__glibc >=2.28"], poppler),
    "emmax": ("gwas", "emmax", "20120210", ["coreutils", "bash", "gawk"], emmax, 2),
    "magma": ("gwas", "gwas-magma", "1.10", [], magma),
    "snpeff": ("annotation", "snpeff", "5.2a", ["openjdk ==21.0.2", "coreutils"], snpeff),
}

build(*programs[sys.argv[1]])
