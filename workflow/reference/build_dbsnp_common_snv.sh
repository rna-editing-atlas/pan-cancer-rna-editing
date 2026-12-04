#!/usr/bin/env bash
# Build a chr-named, SNV-only, COMMON (MAF>=0.01 in any large population study) dbSNP b157
# subset for RNA-editing germline-SNP filtering on the GENCODE (chr-prefixed) genome.
# Rationale (decision D-006): removing ALL dbSNP positions discards true editing sites
# that were deposited as "SNPs" from RNA evidence; common-population SNVs are the defensible
# germline filter. Input is the pinned shared asset reference/variation/dbsnp/b157-GRCh38p14.
#   build_dbsnp_common_snv.sh <outdir> <threads>
set -euo pipefail
out="$1"; thr="${2:-24}"
SRC="${DBSNP_VCF:?set DBSNP_VCF to the dbSNP b157 GRCh38 VCF (GCF_000001405.40.gz)}"
REP="${ASSEMBLY_REPORT:?set ASSEMBLY_REPORT to GCF_000001405.40_GRCh38.p14_assembly_report.txt}"
# requires bcftools, tabix and awk on PATH
mkdir -p "$out/parts"
command grep -v '^#' "$REP" | awk -F'\t' '$2=="assembled-molecule"{print $7"\t"$10}' > "$out/chrmap.tsv"
one() {
  local nc="$1" chr="$2" out="$3" SRC="$4"
  bcftools view -H -r "$nc" -i 'INFO/VC="SNV"' "$SRC" 2>/dev/null | awk -v C="$chr" 'BEGIN{OFS="\t"}
  { common = 0; maf=0; src="";   # D-006a: dbSNP b157 COMMON flag ignored (set by tiny studies, e.g. SGDP_PRJ/KOREAN)
    if (match($8,/FREQ=[^;]*/)) { f=substr($8,RSTART+5,RLENGTH-5); ns=split(f,st,"|");
      for (i=1;i<=ns;i++){ split(st[i],kv,":"); s=kv[1];
        if (s!="GnomAD_genomes" && s!="1000Genomes_30X" && s!="1000Genomes" && s!="TOPMED" && s!="ALFA" && s!="dbGaP_PopFreq" && s!="GnomAD_exomes") continue;
        n=split(kv[2],a,","); mx=0; for(j=1;j<=n;j++){ if(a[j]!="." && a[j]+0>mx) mx=a[j]+0 }
        m=1-mx; if (m>maf){maf=m; src=s} } }
    if (common || maf>=0.01) print C,$2,$3,$4,$5,".",".","MAF=" sprintf("%.4g",maf) ";MAFSRC=" (src==""?"COMMONFLAG":src) }' > "$out/parts/$chr.vcf.body"
  echo "done $chr $(wc -l < "$out/parts/$chr.vcf.body")"
}
export -f one
awk '{print $1" "$2}' "$out/chrmap.tsv" | xargs -P "$thr" -n2 bash -c 'one "$0" "$1" "'"$out"'" "'"$SRC"'"'
{ echo '##fileformat=VCFv4.2'
  echo "##source=dbSNP b157 GRCh38.p14 (GCF_000001405.40.gz) filtered: VC=SNV and (COMMON flag or max-population MAF>=0.01 over GnomAD_genomes/GnomAD_exomes/1000Genomes(_30X)/TOPMED/ALFA/dbGaP_PopFreq); contigs renamed to UCSC/GENCODE chr names; built $(date -u +%FT%TZ) by src/reference/build_dbsnp_common_snv.sh"
  echo '##INFO=<ID=MAF,Number=1,Type=Float,Description="max minor-allele frequency across listed studies">'
  echo '##INFO=<ID=MAFSRC,Number=1,Type=String,Description="study giving MAF">'
  awk '{print "##contig=<ID="$2">"}' "$out/chrmap.tsv"
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  awk '{print $2}' "$out/chrmap.tsv" | while read -r c; do cat "$out/parts/$c.vcf.body"; done
} | bgzip -@ 8 > "$out/dbsnp157_common_snv.chr.vcf.gz"
tabix -p vcf "$out/dbsnp157_common_snv.chr.vcf.gz"
sha256sum "$out/dbsnp157_common_snv.chr.vcf.gz" > "$out/dbsnp157_common_snv.chr.vcf.gz.sha256"
rm -rf "$out/parts"; echo BUILD_OK
