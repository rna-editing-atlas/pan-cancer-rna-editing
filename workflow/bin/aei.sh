#!/usr/bin/env bash
# Alu Editing Index (+ the 11 other mismatch indices as noise controls) over genic Alus of known
# transcribed strand (GENCODE v50 strand-unique genes). Unstranded counting for every library
# (D-011) via samtools mpileup (BQ>=25, MAPQ>=255, no dups/secondary/QC-fail; D-012: read-end
# bases are not trimmed here — affects all 12 indices equally and is absorbed by the SNR control).
# Plus- and minus-strand Alu sets are piled up separately so each position's transcribed strand is known.
#   aei.sh <sample> <bam> <alu_genic_stranded.bed> <ref_fasta> <threads> <outdir>
set -euo pipefail
s="$1"; bam="$2"; bed="$3"; ref="$4"; t="$5"; out="$6"; mkdir -p "$out"; cd "$out"
count() {  # $1 = + or -
  awk -v S="$1" '$4==S' "$bed" | cut -f1-3 > "_alu_$2.bed"
  samtools mpileup -B -Q 25 -q 255 -d 0 --ff UNMAP,SECONDARY,QCFAIL,DUP -f "$ref" -l "_alu_$2.bed" "$bam" 2>/dev/null \
  | awk -v S="$1" 'BEGIN{OFS="\t"}
    { ref=toupper($3); if (ref!="A" && ref!="C" && ref!="G" && ref!="T") next
      b=$5; gsub(/\^./,"",b); gsub(/\$/,"",b)
      # drop indel sequences: +3ACG / -2TT
      while (match(b,/[+-][0-9]+/)) { n=substr(b,RSTART+1,RLENGTH-1)+0; b=substr(b,1,RSTART-1) substr(b,RSTART+RLENGTH+n) }
      r=gsub(/[.,]/,"",b); a=gsub(/[Aa]/,"",b); c=gsub(/[Cc]/,"",b); g=gsub(/[Gg]/,"",b); tt=gsub(/[Tt]/,"",b)
      cnt["A"]=a; cnt["C"]=c; cnt["G"]=g; cnt["T"]=tt; cnt[ref]+=r
      if (r+a+c+g+tt==0) next
      npos[ref]++; for (k in cnt) tot[ref,k]+=cnt[k] }
    END { for (x in npos) for (k in cnt) print S, x, k, tot[x,k]+0, npos[x] }' > "_counts_$2.tsv"
}
count + plus & count - minus & wait
python3 - "$s" <<'PY' > "$s.aei.tsv"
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
rm -f _alu_*.bed _counts_*.tsv
echo AEI_OK
