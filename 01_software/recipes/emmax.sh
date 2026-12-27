#!/usr/bin/env bash
# 项目接口仅接收标准 PLINK 12 编码 TPED/TFAM 和显式输出。核对后原样传参。
set -euo pipefail
tool=$(basename "$0")
bin=$(cd "$(dirname "$0")" && pwd -P)
d="$bin/../libexec/emmax"
if [[ $tool == emmax-kin-intel64 ]]; then
    usage="emmax-kin-intel64 [-v] [-d 10] -o FILE PREFIX"
    spec='vsrxo:w:d:M:S:m:c:'
else
    usage="emmax-intel64 [-v] [-d 10] -t PREFIX -p Y -k K [-c COV] -o OUT"
    spec='vwt:o:p:k:c:i:d:S:E:'
fi
fail() { printf '%s\n' "$tool $1" "$usage" >&2; exit 2; }
if [[ $# == 1 && ( $1 == -h || $1 == --help ) ]]; then echo "$usage"; exit 0; fi
(( $# )) || fail '缺少参数'
[[ $bin == "${CONDA_PREFIX:-}/bin" ]] || fail '需要本项目的 gwas 环境'
prefix='' out='' y='' cov='' kin=''
while getopts ":$spec" flag; do
    case "$flag" in
        t) prefix=$OPTARG ;;
        o) out=$OPTARG ;;
        p) y=$OPTARG ;;
        k) kin=$OPTARG ;;
        c) [[ $tool != emmax-intel64 ]] || cov=$OPTARG ;;
        d) [[ $OPTARG =~ ^[1-9][0-9]*$ ]] || fail '精度无效' ;;
        :|\?) fail '缺少参数值或不支持的接口参数' ;;
    esac
done
[[ -n $out ]] || fail '请显式指定输出'
if [[ $tool == emmax-kin-intel64 ]]; then
    (( OPTIND == $# )) || fail '需要一个 TPED 前缀'
    prefix=${!OPTIND}
    [[ ! -e $out && ! -L $out ]] || fail '输出已存在'
else
    (( OPTIND == $# + 1 )) || fail '多余参数'
    [[ -s $y && -s $kin ]] || fail '缺少表型或亲缘矩阵'
    for ext in ps reml log eigvec eigval; do
        [[ ! -e "$out.$ext" && ! -L "$out.$ext" ]] || fail '输出已存在'
    done
fi
[[ -n $prefix && -s $prefix.tped && -s $prefix.tfam ]] || fail '缺少 TPED 或 TFAM'
# 使用文本拼接的复合键，保证 009 和 9 是不同材料。只读 TPED 首行，避免重复扫描大文件。
n=$("$bin/gawk" 'NF!=6 || seen[$1 SUBSEP $2]++ {exit 1} END{if(!NR) exit 1; print NR}' "$prefix.tfam") || fail 'TFAM 列数或样本重复'
"$bin/gawk" -v n="$n" 'NR==1 {exit (NF!=4+2*n)}' "$prefix.tped" || fail 'TPED 首行与样本数不符'
for table in "$y" "$cov"; do
    [[ -n $table ]] || continue
    [[ -s $table ]] || fail '协变量文件不存在或为空'
    "$bin/gawk" -v n="$n" -v pheno="$y" '
        NR==FNR {id[NR]=$1 SUBSEP $2; next}
        FNR==1 {width=NF}
        NF!=width || NF<3 || (FILENAME==pheno && NF!=3) ||
        ($1 SUBSEP $2)!=id[FNR] {exit 1}
        {for(i=3;i<=NF;i++) if(!($i ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([Ee][-+]?[0-9]+)?$/ ||
            (FILENAME==pheno && $i=="NA"))) exit 1}
        END{if(FNR!=n) exit 1}' "$prefix.tfam" "$table" || fail '表型或协变量的 ID、顺序、维度或数值错误'
done
if [[ -n $kin ]]; then
    "$bin/gawk" -v n="$n" 'NF!=n {exit 1}
      {for(i=1;i<=NF;i++) if($i !~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([Ee][-+]?[0-9]+)?$/) exit 1}
      END{if(NR!=n) exit 1}' "$kin" || fail '亲缘矩阵维度或数值错误'
fi
exec "$d/lib/ld-linux-x86-64.so.2" --library-path "$d/lib" "$d/$tool" "$@"
