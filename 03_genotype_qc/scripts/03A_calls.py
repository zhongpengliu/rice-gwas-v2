"""03A　只接收指定的 02B。屏蔽不合格 GT，保留全部 VCF 样本，写完 BCF 再建 CSI。
单步运行  snakemake qc_calls
完成后看 panels/面板/03A_新版本/report.md、calls.tsv 和 inputs.tsv。
"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys
import json

import pysam
import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent)]
import policy
from common.files import arguments, fresh, finish, location, receive, records, save, unique, valid
from common.inputs import panel, reference, sample_id
from common.paths import distinct_files, required_file

# 由 01 的 analysis 环境定位同一 Pixi 工作区，不调用系统或其他项目的工具。
ENVS = Path(sys.prefix).parent
GENO = ENVS / "genotype"
BCFTOOLS = GENO / "bin/bcftools"
CATEGORIES = ["Original_Missing","Half_Missing","Missing_Quality","Low_DP_Only",
              "Low_GQ_Only","Both_Low","Called"]
COUNTERS = ["Records","Non_SNP","Failed_FILTER","Dot_FILTER","SNPs","All_Missing_SNPs",
            *CATEGORIES,"Missing_DP","Missing_GQ","First","Middle","Last"]


def parameters(path):
    return policy.call_rules(policy.parameters(path, "03A"))


def source_identity(paths):
    # 大面板分染色体读取期间不允许修改输入。只比对内存中的文件属性，不再全扫一遍。
    result = {}
    for path in paths:
        stat = path.stat()
        result[path] = stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns
    return result


def inputs(root, panel_id, source):
    """只沿 02B 登记的 02A 版本回溯，不猜最新版，不依赖表型或旧代码目录。"""
    b = location(root, "panels", panel_id, "02B", source)
    cfg, raw = panel(root, panel_id)
    table = required_file(b, "inputs.tsv")
    original = source_identity([*raw.values(), table])
    data = receive(root, b, panel_id)
    a = data["reference_table"].parent
    rid = a.parent.name
    if not a.name.startswith("02A_") or a != location(root, "references", rid, "02A", a.name[4:]):
        raise ValueError("02B 未指定有效的参考版本")
    ref = receive(root, a, rid)
    if ref != dict(reference(root, rid)[1], sequences=a / "sequences.tsv"):
        raise ValueError("参考声明与 02A 不符")
    if data != dict(raw, reference_table=a / "inputs.tsv", samples=b / "samples.tsv",
                    chromosomes=b / "chromosomes.tsv"):
        raise ValueError("面板声明与 02B 不符")
    distinct_files({**ref, **data})
    seqs = unique(records(ref["sequences"]), "Reference_Chrom")
    chroms = unique(records(data["chromosomes"]), "VCF_Chrom")
    ordered = unique(records(data["samples"]), "Sample_ID")
    ids = [sample_id(s) for s, row in ordered.items() if row["VCF_Order"]]
    if [ordered[s]["VCF_Order"] for s in ids] != list(map(str, range(1, len(ids)+1))):
        raise ValueError("02B 样本顺序不连续")
    keys = []
    for name, row in chroms.items():
        ref_name = cfg["aliases"].get(name, name)
        seq = seqs[ref_name]
        if (row["Reference_Chrom"],row["Chrom_ID"],row["Length"]) != (ref_name,seq["Chrom_ID"],seq["Length"]):
            raise ValueError(f"{name} 映射或长度与 02A 不符")
        if int(row["Records"]) < 0 or row["Index_Status"] != ("PASS" if int(row["Records"]) else "NO_RECORDS"):
            raise ValueError(f"{name} 的 02B 计数或索引状态异常")
        if row["Chrom_ID"]:
            keys.append(int(row["Chrom_ID"]))
    if sorted(keys) != list(range(1, 1+sum(bool(r["Chrom_ID"]) for r in seqs.values()))):
        raise ValueError("目标染色体编号不完整或重复")
    data["panel_table"] = table
    original.update(source_identity([data[k] for k in ("reference_table","samples","chromosomes")]))
    return data, list(chroms.values()), ids, f"{rid}@{a.name[4:]}", original


def check_header(header, ids, chroms):
    if not ids or list(header.samples) != ids or list(header.contigs) != [r["VCF_Chrom"] for r in chroms]:
        raise ValueError("原始样本或序列顺序与 02B 不同")
    for tag, kind in (("GT", "String"), ("DP", "Integer"), ("GQ", "Integer")):
        fmt = header.formats.get(tag)
        if fmt is None or fmt.type != kind or fmt.number != 1:
            raise ValueError(f"需要 FORMAT/{tag}，Number=1，Type={kind}")


def build_worker(path):
    # 在本次独立的临时目录编译一次。编译器已由 01 打包，不需要联网、安装或修改软件环境。
    cc = ENVS / "gapit/bin/x86_64-conda-linux-gnu-gcc"
    lib = GENO / "lib"
    if not cc.is_file() or not os.access(cc, os.X_OK):
        raise ValueError(f"01 gapit 缺少可执行的 GCC 编译器 {cc}")
    for item in (GENO/"include/htslib/vcf.h", GENO/"include/htslib/tbx.h", lib/"libhts.so"):
        if not item.is_file():
            raise ValueError(f"01 genotype 缺少 HTSlib 文件 {item}")
    try:
        subprocess.run([cc, "-std=gnu11", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", GENO/"include", HERE/"mask.c", "-L", lib, "-Wl,-rpath,"+str(lib),
                        "-lhts", "-o", path], check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise ValueError(f"03A 编译或链接失败。检查 01 gapit 的 {cc} 和 genotype 的 {lib}。{exc}") from exc


def check_record(src, dst, ids, rules):
    """独立按原始值验收抽查位置的每个样本，含 DP/GQ、完整 GT、相位及缺失。"""
    if (src.contig, src.pos, src.id, src.alleles, src.qual, list(src.filter)) != (
            dst.contig, dst.pos, dst.id, dst.alleles, dst.qual, list(dst.filter)):
        raise ValueError(f"位点回读不一致 {src.contig}:{src.pos}")
    if list(dst.format) != ["GT","DP","GQ"] or list(dst.info):
        raise ValueError("输出 FORMAT 或 INFO 不符合 03A 接口")
    for name in ids:
        before, after = src.samples[name], dst.samples[name]
        gt, dp, gq = before["GT"], before.get("DP"), before.get("GQ")
        keep = (len(gt) == 2 and None not in gt and dp is not None and gq is not None
                and dp >= rules["min_dp"] and gq >= rules["min_gq"])
        expected = (gt, before.phased) if keep else ((None, None), False)
        if (after["GT"], after.phased) != expected or (after["DP"], after["GQ"]) != (dp, gq):
            raise ValueError(f"分型回读不一致 {src.contig}:{src.pos} {name}")


def readback(raw, path, chrom, counts, ids, rules):
    # 同一位置只回查一次。复用已打开的原始文件，不为每次检查重新加载原索引。
    probes = sorted({counts[key] for key in ("First","Middle","Last")} - {0})
    with pysam.VariantFile(str(path), index_filename=str(path)+".csi") as out:
        if list(out.header.samples) != ids or list(out.header.contigs) != [chrom]:
            raise ValueError(f"{chrom} BCF 表头改变")
        for pos in probes:
            src, = (r for r in raw.fetch(chrom, pos-1, pos) if r.pos == pos)
            dst, = out.fetch(chrom, pos-1, pos)
            check_record(src, dst, ids, rules)
    return len(probes)


def chromosome(row, files, ids, rules, worker, target):
    name, key = row["VCF_Chrom"], row["Chrom_ID"]
    total = int(row["Records"])
    count = Counter(Records=total)
    if not key or not total:
        return count, "NON_TARGET" if not key else "NO_RECORDS", None
    path = target / f"Chr{key}.bcf"
    args = [worker, files["variants"], files["index"], name, row["Length"], str(rules["min_dp"]),
            str(rules["min_gq"]), str(int(rules["filter_pass_only"])), path]
    result = subprocess.run(args, capture_output=True, text=True)
    # 主进程已加载原索引并显示提示。仅去除各子进程对同一文件的重复时间提示。
    duplicate = f"[W::hts_idx_load3] The index file is older than the data file: {files['index']}"
    for msg in result.stderr.splitlines():
        if msg != duplicate:
            print(msg, file=sys.stderr, flush=True)
    if result.returncode and "libhts" in result.stderr:
        raise ValueError(f"请核对 01 genotype 的 HTSlib 运行库 {GENO / 'lib'}。{result.stderr.strip()}")
    result.check_returncode()
    values = result.stdout.split()
    count = Counter(dict(zip(COUNTERS, map(int, values), strict=True)))
    excluded = count["Non_SNP"] + count["Failed_FILTER"]
    if rules["filter_pass_only"]:
        excluded += count["Dot_FILTER"]
    if total != count["Records"] or total != excluded + count["SNPs"]:
        raise ValueError(f"{name} 记录数与 02B 顺序读取不符或位点去向不完整")
    if sum(count[k] for k in CATEGORIES) != count["SNPs"] * len(ids):
        raise ValueError(f"{name} 分型总数不守恒")
    if not count["SNPs"]:
        return count, "NO_ELIGIBLE_SNP", None
    # 写入进程已退出并关闭 BCF。此时才单独建索引，核对名称、长度和计数。
    subprocess.run([BCFTOOLS, "index", "-c", path], check=True)
    stats = subprocess.check_output([BCFTOOLS, "index", "-s", path], text=True)
    if stats.rstrip("\n").split("\t") != [name, row["Length"], str(count["SNPs"])]:
        raise ValueError(f"{name} CSI 序列、长度或记录数错误")
    print(f"{name} 已写出 {count['SNPs']:,} 个 SNP 并建立 CSI", flush=True)
    return count, "PASS", path


def write_calls(out, files, chroms, ids, rules, jobs):
    """一个子进程只写自己的染色体。主进程按输入顺序回读和汇总。"""
    target = out / "calls"
    target.mkdir()
    with pysam.VariantFile(str(files["variants"]),index_filename=str(files["index"])) as raw, \
         TemporaryDirectory(dir=out, prefix=".build-") as folder:
        check_header(raw.header, ids, chroms)
        worker = Path(folder) / "mask"
        build_worker(worker)

        def process(row):
            return chromosome(row, files, ids, rules, worker, target)

        with ThreadPoolExecutor(max_workers=min(jobs, len(chroms))) as pool:
            results = list(pool.map(process, chroms))
        for row, (count, _, path) in zip(chroms, results, strict=True):
            if path:
                count["Probes"] = readback(raw, path, row["VCF_Chrom"], count, ids, rules)
    return results


def summarize(out, files, results, chroms, ids, cfg, panel_id, source, ref):
    rules = cfg["calls"]
    totals = Counter()
    rows = []
    products = {k:files[k] for k in ("panel_table","reference_table","samples","chromosomes")}
    for r, (count, status, path) in zip(chroms, results, strict=True):
        key = r["Chrom_ID"]
        totals.update(count)
        if not key:
            totals["Non_Target"] += count["Records"]
        if path:
            products[f"bcf_{key}"] = path
            products[f"csi_{key}"] = Path(str(path)+".csi")
        rows.append([r["VCF_Chrom"],r["Reference_Chrom"],key,status,str(path.relative_to(out)) if path else "",
                     *(count[k] for k in COUNTERS), count["Probes"],
                     rules["min_dp"], rules["min_gq"], "PASS" if rules["filter_pass_only"] else "PASS,."])
    if not totals["SNPs"]:
        raise ValueError("没有符合条件的双等位 SNP，请检查变异类型和 FILTER 策略")
    complete = totals["SNPs"]*len(ids) - totals["Original_Missing"] - totals["Half_Missing"]
    for tag in ("DP","GQ"):
        if complete and totals["Missing_"+tag] == complete:
            raise ValueError(f"完整 GT 全部缺少 {tag} 读数")
    if not totals["Called"]:
        raise ValueError("没有有效分型，检查数据和参数")
    products["calls"] = out / "calls.tsv"
    save(products["calls"], ["VCF_Chrom","Reference_Chrom","Chrom_ID","Status","File",*COUNTERS,
                             "Probes","Min_DP","Min_GQ","Accepted_FILTER"], rows)
    cells = totals["SNPs"] * len(ids)
    missing = cells - totals["Called"]
    masked = complete - totals["Called"]
    report = (f"输入 {panel_id}@{source}，参考 {ref}。保留全部 {len(ids):,} 份基因型材料，顺序与原件一致。\n\n"
              f"02B 共 {totals['Records']:,} 条记录，非目标 {totals['Non_Target']:,} 条，"
              f"保留 {totals['SNPs']:,} 个双等位 SNP，写出 {sum(bool(p) for _,_,p in results)} 份 BCF。"
              f"独立建 CSI 后回查 {totals['Probes']} 条记录，每条核对所有样本。\n\n"
              f"共 {cells:,} 格，原完整 GT 新增屏蔽 {masked:,} 格。"
              f"最终有效 {totals['Called']:,}，缺失 {missing:,}（{missing/cells:.4%}）。"
              f"其中整个位点缺失 {totals['All_Missing_SNPs']:,} 个，未按样本或位点缺失率筛选。\n\n"
              "| 互斥分型类别 | 格数 |\n| --- | ---: |\n")
    labels = ["原始全缺失","半缺失","完整 GT 缺质量值","仅 DP 低","仅 GQ 低","两项均低","有效"]
    report += "".join(f"| {label} | {totals[k]:,} |\n" for label,k in zip(labels,CATEGORIES,strict=True))
    report += (f"\n非双等位 SNP 记录 {totals['Non_SNP']:,} 条，FILTER 明确失败 {totals['Failed_FILTER']:,} 条，"
               f"未判定 {totals['Dot_FILTER']:,} 条（按本次参数{'排除' if rules['filter_pass_only'] else '保留'}）。\n")
    if files["index"].stat().st_mtime_ns < files["variants"].stat().st_mtime_ns:
        report += "\nREVIEW 原索引时间早于原数据。已对照 02B 记录数并抽查回读，未改动原索引。\n"
    report += "\n实际参数\n\n" + "~~~yaml\n" + yaml.safe_dump(cfg, sort_keys=False) + "~~~\n"
    return report, products


def run(root, panel_id, run, source, config=policy.DEFAULT, jobs=1, reserved=None):
    if jobs < 1:
        raise ValueError("--jobs 至少为 1")
    cfg = parameters(config)
    out = fresh(location(root, "panels", panel_id, "03A", run), reserved)
    print(f"核对 {panel_id} 02B_{source} 及其参考交接内容", flush=True)
    files, chroms, ids, ref, original = inputs(root, panel_id, source)
    print(f"03A 并行上限 {jobs}，可并行染色体 {min(jobs, len(chroms))}", flush=True)
    results = write_calls(out, files, chroms, ids, cfg["calls"], jobs)
    if source_identity(original) != original:
        raise ValueError("运行过程中面板或交接文件发生变化，禁止交接")
    report, products = summarize(out, files, results, chroms, ids, cfg, panel_id, source, ref)
    finish(root, out, panel_id, report, products)


if __name__ == "__main__":
    p = arguments(__doc__, "panel_id")
    p.add_argument("--from", dest="source", type=valid, required=True, help="指定 02B 的运行编号")
    p.add_argument("--jobs", type=int, default=1, help="同时读写的染色体数，默认 1")
    p.add_argument("--settings", dest="config", type=json.loads, default=policy.DEFAULT, help="Snakemake 传入本步参数")
    try:
        run(**vars(p.parse_args()))
    except subprocess.CalledProcessError as exc:
        sys.exit(f"03A 停止，{Path(exc.cmd[0]).name} 返回 {exc.returncode}。保留现场，勿复用未完成目录。")
    except (OSError, KeyError, ValueError) as exc:
        sys.exit(f"03A 停止，{exc}")
