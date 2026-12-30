#!/usr/bin/env bash
# 模拟 VCF 的格式交接。参数 1 是模拟目录，参数 2 是全新的输出目录。检查逐格基因型和首尾索引。
set -euo pipefail
data=$(realpath "$1")
read -r n k m lead seed < "$data/truth.tsv"
mkdir "$2"
cd "$2"
bgzip -c "$data/demo.vcf" > demo.vcf.gz
tabix -p vcf demo.vcf.gz
bcftools query -l demo.vcf.gz > samples
awk '{print $2}' "$data/demo.pheno" | diff samples -
test "$(wc -l < samples)" -eq "$n"
fmt='%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n'
bcftools query -f "$fmt" "$data/demo.vcf" > original.tsv
test "$(wc -l < original.tsv)" -eq "$m"
# 每条 BCF 先关闭再单独建 CSI，按区间和按顺序读出的记录必须与原始 VCF 完全一致。
for chr in $(seq 1 "$k"); do
    bcftools view -r "$chr" --threads 2 -Ob -o "$chr.bcf" demo.vcf.gz
    bcftools index -c "$chr.bcf"
    bcftools query -l "$chr.bcf" | diff samples -
    bcftools query -f "$fmt" "$chr.bcf" > "$chr.rows"
    bcftools query -r "$chr" -f "$fmt" "$chr.bcf" | diff "$chr.rows" -
    for pos in $(awk 'NR==1 {print $2} END {print $2}' "$chr.rows"); do
        bcftools query -r "$chr:$pos-$pos" -f "$fmt" "$chr.bcf" > probe.tsv
        test "$(wc -l < probe.tsv)" -eq 1
        awk -v pos="$pos" '$2==pos' "$chr.rows" | diff probe.tsv -
    done
    cat "$chr.rows" >> readback.tsv
done
diff original.tsv readback.tsv
plink --vcf demo.vcf.gz --keep-allele-order --double-id --make-bed --threads 2 --memory 512 --out demo > plink.stdout
awk '{print $2}' demo.fam | diff samples -
cut -f1-5 original.tsv > markers
awk 'BEGIN{OFS="\t"} {print $1,$4,$2,$6,$5}' demo.bim | diff markers -
plink --bfile demo --keep-allele-order --recode 12 transpose --threads 2 --memory 512 --out demo12 > tped.stdout
# A1 为 ALT。把每份二倍体的 PLINK 编码还原到 VCF 的 ALT 计数。
awk -F'\t' 'BEGIN{OFS="\t"} {printf "%s",$3;for(i=6;i<=NF;i++)printf "\t%d",substr($i,1,1)+substr($i,3,1);print ""}' original.tsv > dosage.tsv
awk -v n="$n" 'NF!=4+2*n{exit 1} {printf "%s",$2;for(i=5;i<=NF;i+=2)printf "\t%d",($i==1)+($(i+1)==1);print ""}' demo12.tped | diff dosage.tsv -
awk '{print $2}' demo12.tfam | diff samples -
plink --bfile demo --keep-allele-order --pca 3 --threads 2 --memory 512 --out pcs > pca.stdout
awk 'NF!=5 || tolower($0)~/nan|inf/{exit 1} {print $2}' pcs.eigenvec | diff samples -
echo "PASS genotype | $n samples | $m variants | $k BCF+CSI | VCF+TBI, BED and TPED dosage, PCA"
