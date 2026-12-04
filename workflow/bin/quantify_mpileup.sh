#!/usr/bin/env bash
# Union-site re-quantification with samtools mpileup (D-026): same read/base filters as discovery
# (BQ>=25, MAPQ 255, no dup/secondary/QC-fail; BAM already NH==1 proper-pair primary), but read-end
# bases are NOT excluded (mpileup has no read-position filter) — effect measured (D-026).
# -x: count overlapping mates separately, as REDItools does (default overlap removal halved coverage
# in 2x150 short-insert libraries and made ~2/3 of BRCA sites unmeasurable; D-026 validation v1).
# Output: REDItools-compatible columns (Region Position Reference Strand Coverage MeanQ BaseCount[A,C,G,T] ...)
#   quantify_mpileup.sh <sample> <bam> <hc_ag_sites.bed> <ref_fasta> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; bed="$3"; ref="$4"; t="$5"; out="$6"; mkdir -p "$out"; cd "$out"
cut -f1-3 "$bed" | sort -k1,1 -k2,2n > _sites.bed
{ printf 'Region\tPosition\tReference\tStrand\tCoverage\tMeanQ\tBaseCount[A,C,G,T]\tAllSubs\tFrequency\n'
  samtools mpileup -B -x -Q 25 -q 255 -d 0 --ff UNMAP,SECONDARY,QCFAIL,DUP -f "$ref" -l _sites.bed "$bam" 2>/dev/null \
  | awk 'BEGIN{OFS="\t"}
    { ref=toupper($3); b=$5; gsub(/\^./,"",b); gsub(/\$/,"",b)
      while (match(b,/[+-][0-9]+/)) { n=substr(b,RSTART+1,RLENGTH-1)+0; b=substr(b,1,RSTART-1) substr(b,RSTART+RLENGTH+n) }
      r=gsub(/[.,]/,"",b); a=gsub(/[Aa]/,"",b); c=gsub(/[Cc]/,"",b); g=gsub(/[Gg]/,"",b); tt=gsub(/[Tt]/,"",b)
      cnt["A"]=a; cnt["C"]=c; cnt["G"]=g; cnt["T"]=tt; if (ref in cnt) cnt[ref]+=r
      cov=cnt["A"]+cnt["C"]+cnt["G"]+cnt["T"]; if (cov==0) next
      print $1,$2,ref,"*",cov,"-","[" cnt["A"] ", " cnt["C"] ", " cnt["G"] ", " cnt["T"] "]","-","-" }'
} | bgzip -@ "$t" > "$s.quant.txt.gz"
rm -f _sites.bed; echo QUANT_OK
