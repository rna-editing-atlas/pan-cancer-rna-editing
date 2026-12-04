#!/usr/bin/env bash
# Strand-aware Alu Editing Index for STRANDED libraries (D-011 correction, 2026-09-29).
# Reads are split by the transcript strand they come from, then each strand's reads are piled up only
# over Alus of that transcribed strand (genic strand-unique Alus, as in aei.sh):
#   RF (dUTP): + transcripts = read1 reverse (flag 80) | read2 forward (128, not 16); − = read1 fwd | read2 rev
#   FR:        swapped.
#   aei_stranded.sh <sample> <bam> <alu_genic_stranded.bed> <ref_fasta> <RF|FR|RF_SE|FR_SE> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; bed="$3"; ref="$4"; lt="$5"; t="$6"; out="$7"; mkdir -p "$out"; cd "$out"
split() {  # $1 plus|minus  -> _<strand>.bam
  local a b
  if [ "$lt" = RF_SE ] || [ "$lt" = FR_SE ]; then   # single-end: read strand only
    if { [ "$lt" = RF_SE ] && [ "$1" = plus ]; } || { [ "$lt" = FR_SE ] && [ "$1" = minus ]; }; then
      samtools view -@ "$t" -b -f 16 "$bam" > _$1.bam; else samtools view -@ "$t" -b -F 16 "$bam" > _$1.bam; fi
    samtools index _$1.bam; return
  fi
  if { [ "$lt" = RF ] && [ "$1" = plus ]; } || { [ "$lt" = FR ] && [ "$1" = minus ]; }; then
    samtools view -@ "$t" -b -f 80 "$bam" > _a_$1.bam; samtools view -@ "$t" -b -f 128 -F 16 "$bam" > _b_$1.bam
  else
    samtools view -@ "$t" -b -f 64 -F 16 "$bam" > _a_$1.bam; samtools view -@ "$t" -b -f 144 "$bam" > _b_$1.bam
  fi
  samtools merge -@ "$t" -f -o _$1.bam _a_$1.bam _b_$1.bam && samtools index _$1.bam && rm -f _a_$1.bam _b_$1.bam
}
count() {  # $1 = + or -, $2 = plus/minus
  awk -v S="$1" '$4==S' "$bed" | cut -f1-3 > "_alu_$2.bed"
  samtools mpileup -B -Q 25 -q 255 -d 0 --ff UNMAP,SECONDARY,QCFAIL,DUP -f "$ref" -l "_alu_$2.bed" "_$2.bam" 2>/dev/null \
  | awk -v S="$1" 'BEGIN{OFS="\t"}
    { ref=toupper($3); if (ref!="A" && ref!="C" && ref!="G" && ref!="T") next
      b=$5; gsub(/\^./,"",b); gsub(/\$/,"",b)
      while (match(b,/[+-][0-9]+/)) { n=substr(b,RSTART+1,RLENGTH-1)+0; b=substr(b,1,RSTART-1) substr(b,RSTART+RLENGTH+n) }
      r=gsub(/[.,]/,"",b); a=gsub(/[Aa]/,"",b); c=gsub(/[Cc]/,"",b); g=gsub(/[Gg]/,"",b); tt=gsub(/[Tt]/,"",b)
      cnt["A"]=a; cnt["C"]=c; cnt["G"]=g; cnt["T"]=tt; cnt[ref]+=r
      if (r+a+c+g+tt==0) next
      npos[ref]++; for (k in cnt) tot[ref,k]+=cnt[k] }
    END { for (x in npos) for (k in cnt) print S, x, k, tot[x,k]+0, npos[x] }' > "_counts_$2.tsv"
}
split plus; split minus
count + plus & count - minus & wait
python3 - "$s" <<'PY' > "$s.aei_stranded.tsv"
import sys
s = sys.argv[1]
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
cnt = {r: {b: 0 for b in "ACGT"} for r in "ACGT"}; npos = {r: 0 for r in "ACGT"}
for f in ("_counts_plus.tsv", "_counts_minus.tsv"):
    seen = set()
    for line in open(f):
        S, ref, b, n, np_ = line.split()
        r, bb = (ref, b) if S == "+" else (comp[ref], comp[b])
        cnt[r][bb] += int(n)
        if (S, ref) not in seen:
            npos[r] += int(np_); seen.add((S, ref))
print("sample\ttype\tref_positions\tref_base_count\tmismatch_count\tindex_pct")
rows = {}
for r in "ACGT":
    for b in "ACGT":
        if r == b: continue
        den = cnt[r][r] + cnt[r][b]
        v = 100.0 * cnt[r][b] / den if den else float("nan")
        rows[r + b] = v
        print(f"{s}\t{r}2{b}\t{npos[r]}\t{cnt[r][r]}\t{cnt[r][b]}\t{v:.5f}")
others = [v for k, v in rows.items() if k != "AG"]
noise = sum(others) / len(others)
print(f"{s}\tAEI_SNR\t.\t.\t.\t{rows['AG'] / noise if noise > 0 else float('nan'):.4f}")
PY
rm -f _alu_*.bed _counts_*.tsv _plus.bam* _minus.bam*
echo AEI_STRANDED_OK
