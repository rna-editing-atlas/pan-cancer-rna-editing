#!/usr/bin/env bash
# Revision 2026-11-18 (D-050): bounded mapping-ambiguity check. For each of the 7,319 candidate sites (D-049), seven
# 75-nt reference windows containing the site (offsets -70..-10 in steps of 10, i.e. the site at read positions 11..71)
# are written as reads with the reference base and with the edited base (A>G on the transcribed strand) and aligned
# with the project STAR index allowing multimappers. A window is ambiguous if it aligns to >1 locus (NH>1) or not
# uniquely to its origin. Output: per-site fraction of ambiguous windows. Uses the project container and STAR index.
set -euo pipefail
W=scratch/revision_2026-11-18/mapping; mkdir -p $W
P=$PWD; D=data
python - <<'PY'
import pandas as pd
from pyfaidx import Fasta
W="scratch/revision_2026-11-18/mapping"
s=pd.read_csv("results/adjustment_reassessment/r02_all_candidate_sites.tsv",sep="\t").site_id
fa=Fasta("data/reference/genome/GRCh38.gencode_v50.primary.fa")
with open(f"{W}/windows.fa","w") as f:
    for sid in s:
        c,p,st,_=sid.split(":"); p=int(p)
        for off in range(10,71,10):
            start=p-off   # 1-based start of window; site at position off+1
            seq=str(fa[c][start-1:start-1+75]).upper()
            if len(seq)<75: continue
            i=off; ref=seq[i]; alt={"A":"G","T":"C"}.get(ref,ref)
            f.write(f">{sid}|{start}|ref\n{seq}\n>{sid}|{start}|alt\n{seq[:i]+alt+seq[i+1:]}\n")
PY
cd $W && apptainer exec -B ${EDITING_BIND:-$PWD} ${EDITING_CONTAINER:?set EDITING_CONTAINER} \
  STAR --runThreadN 16 --genomeDir ${EDITING_REFERENCE_DIR:-reference}/star_index \
  --readFilesIn windows.fa --outSAMtype SAM --outFilterMultimapNmax 50 --outSAMattributes NH --outFileNamePrefix win_ \
  --outSAMunmapped Within --outFilterMismatchNmax 2 > star.log 2>&1
echo MAPPING_OK
