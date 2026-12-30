#!/usr/bin/env bash
# 在新临时目录建一个完整模拟基因。三个变异应分别为错义、同义和提前终止。
set -euo pipefail
mkdir "$1"
cd "$1"
echo "annotation output $PWD"
snpEff -version 2>&1 | grep '5.2a.*2023-10-24'
java -version 2>&1 | grep '21.0.2'
mkdir -p data/toy
printf 'data.dir = ./data/\ntoy.genome : Synthetic rice\n' > snpEff.config
awk 'BEGIN{print ">Chr1";for(i=0;i<100;i++)printf "C";printf "ATG";for(i=0;i<90;i++)printf "GAA";printf "TAA";for(i=0;i<300;i++)printf "T";print ""}' > data/toy/sequences.fa
cat >data/toy/genes.gff <<'GFF'
##gff-version 3
Chr1	sim	gene	101	376	.	+	.	ID=gene1;Name=DemoGene;biotype=protein_coding
Chr1	sim	mRNA	101	376	.	+	.	ID=tx1;Parent=gene1;biotype=protein_coding
Chr1	sim	exon	101	376	.	+	.	ID=exon1;Parent=tx1
Chr1	sim	CDS	101	376	.	+	0	ID=cds1;Parent=tx1
GFF
cat >demo.vcf <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=Chr1,length=676>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
Chr1	104	v1	G	A	60	PASS	.
Chr1	106	v2	A	G	60	PASS	.
Chr1	107	v3	G	T	60	PASS	.
VCF
# 没有外部 CDS/蛋白文件。对已知的三个密码子逐一核实 ANN。
java -Xmx512m -jar "$CONDA_PREFIX/share/snpeff/snpEff.jar" build -noLog -gff3 -noCheckCds -noCheckProtein -c snpEff.config toy
java -Xmx512m -jar "$CONDA_PREFIX/share/snpeff/snpEff.jar" ann -noStats -noLog -c snpEff.config -i vcf -ud 2000 -o vcf toy demo.vcf | bgzip -c > annotated.vcf.gz
tabix -p vcf annotated.vcf.gz
bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' demo.vcf > original
bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' annotated.vcf.gz | diff original -
bcftools query -r Chr1:101-376 -f '%ID\t%ALT\t%INFO/ANN\n' annotated.vcf.gz |
    awk 'BEGIN {e["v1"]="missense_variant";e["v2"]="synonymous_variant";e["v3"]="stop_gained"}
         {split($3,a,"[|]"); print $1,a[1],a[2],a[4]
          if(a[1]!=$2 || a[2]!=e[$1] || a[4]!="DemoGene" || a[7]!="tx1" || seen[$1]++)exit 1}
         END {if(NR!=3)exit 1}'
echo "PASS annotation | SnpEff build, ann, bgzip, tabix | 3/3"
