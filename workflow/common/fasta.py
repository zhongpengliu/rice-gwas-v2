"""只核对参考序列和五列 FAI，逐条回读，不自动生成索引。"""
# 只接受无损的 DNA 序列。大小写均保留，计数时统一为大写。
DNA = b"ACGTRYSWKMBDHVN"


def read_fasta(path):
    """按实际字节位置重建五列 FAI 数据，不写索引。每次只保留一条序列。"""
    with path.open("rb") as stream:
        header = stream.readline()
        while header:
            if not header.startswith(b">") or not header[1:].strip():
                raise ValueError(f"{path} 错误的 FASTA 标题 {header[:80]!r}")
            name = header[1:].split()[0].decode()
            offset = stream.tell()
            seq = bytearray()
            bases = width = separators = 0
            while True:
                line = stream.readline()
                if not line or line.startswith(b">"):
                    header = line
                    break
                # 记录之间的纯换行不占碱基位置。只有下一行是标题或 EOF 时才允许。
                if seq and line in (b"\n",b"\r\n"):
                    separators += 1
                    continue
                if separators:
                    raise ValueError(f"{path} {name} 序列内部有空行，偏移 {len(seq)}")
                part = line.rstrip(b"\r\n")
                if not part or line[len(part):] not in (b"\n", b"\r\n", b""):
                    raise ValueError(f"{path} {name} 第 {len(seq)+1} bp 附近空行或行尾异常")
                if not seq:
                    bases, width = len(part), len(line)
                elif previous != (bases, width):
                    raise ValueError(f"{path} {name} 中间序列行宽变化，偏移 {len(seq)}")
                previous = (len(part), len(line))
                seq.extend(part)
            if not seq or previous[0] > bases:
                raise ValueError(f"{path} {name} 无序列或末行异常")
            yield name, (len(seq), offset, bases, width), seq, separators


def check_fasta(paths):
    """先独立核对索引，再由 pysam 按该索引逐条完整回读。"""
    import pysam
    fasta, fai = paths["fasta"], paths["fai"]
    rows = [line.split("\t") for line in fai.read_text(encoding="utf-8-sig").splitlines()]
    seqs = {}
    # 固定现有索引路径。只在文件存在且非空的前提下调用，禁用隐式新建。
    if not rows or fai.stat().st_size == 0:
        raise ValueError(f"{fai} 缺少序列")
    with pysam.FastaFile(str(fasta), filepath_index=str(fai)) as indexed:
        for i, (name, info, seq, separators) in enumerate(read_fasta(fasta)):
            if (i >= len(rows) or name in seqs or len(rows[i])!=5 or rows[i][0] != name
                    or tuple(map(int, rows[i][1:])) != info):
                raise ValueError(f"{fai} 第 {i+1} 行与 FASTA 实读不一致，实读 {name} {info}")
            recovered = indexed.fetch(reference=name, start=0, end=len(seq)).encode("ascii")
            if seq != recovered:
                raise ValueError(f"{fasta} {name} 按索引回读不一致")
            del recovered
            upper = seq.upper()
            if upper.translate(None, DNA):
                raise ValueError(f"{fasta} {name} 含非法 DNA 字符")
            n = upper.count(b"N")
            other = len(upper) - sum(upper.count(c) for c in b"ACGT") - n
            seqs[name] = dict(bp=len(seq), N=n, other=other, separators=separators)
            del upper
        if not seqs or len(seqs) != len(rows) or list(seqs) != list(indexed.references):
            raise ValueError(f"{fasta} 实际序列与索引的名称或数量不一致")
    return seqs
