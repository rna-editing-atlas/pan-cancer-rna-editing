#!/usr/bin/env python3
"""Path corrections to code inherited from the previous release candidate (no statistical change).

1. The previous builder applied the 'revision_2026-11-18' renaming rule before the 'revision_2026-11-18_followup' rule,
   so code refers to 'reproducible_editing_revision_followup', a directory that does not exist in this repository.
   The module and its results are published as 'replication_audit'.
2. Slurm job names were rewritten to a string containing spaces ('pan-cancer RNA editing-...'), which breaks the
   #SBATCH/-J/-n arguments; a user name was left in one squeue call. Job names become 'editing-...'; the user is $USER.
3. The shared libraries of the post-freeze modules addressed the data root as a cwd-relative 'data' directory. They now
   honour EDITING_DATA_ROOT (default: <repository>/data), as the base repository does.

Appends one row per changed file to provenance/mapping_commsbio.tsv. Usage: fix_rc_paths.py <worktree>
"""
import hashlib, re, sys
from pathlib import Path

WS = Path(sys.argv[1]).resolve()
sha = lambda b: hashlib.sha256(b).hexdigest()
ENVD = 'D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))'
SUBS = [
    (r"reproducible_editing_revision_followup", "replication_audit", "followup module name"),
    (r"pan-cancer RNA editing-", "editing-", "Slurm job name"),
    (r"squeue -h -u [a-z_][a-z0-9_-]* ", 'squeue -h -u "$USER" ', "user name"),
]
LIBD = {"revision_analyses/replication_audit/fu_lib.py": r'^D = Path\("data"\)$',
        "revision_analyses/adar1_perturbation_binding/ylib.py": r'^D = Path\("data"\)$',
        "revision_analyses/adar2_perturbation_binding/xlib.py": r'^D = Path\("data"\)$',
        "revision_analyses/adar_regulator_screen/flib.py": r'^D = ROOT / "data"$'}
rows = []
for p in sorted((WS / "revision_analyses").rglob("*")):
    if not p.is_file() or p.suffix not in (".py", ".sh"):
        continue
    rel = str(p.relative_to(WS)); b = p.read_text(); t = b; notes = []
    for a, r, n in SUBS:
        t2 = re.sub(a, r, t)
        if t2 != t: notes.append(n); t = t2
    if rel in LIBD:
        t2 = re.sub(LIBD[rel], ENVD, t, flags=re.M)
        if t2 != t: notes.append("EDITING_DATA_ROOT"); t = t2
    if t != b:
        p.write_text(t)
        rows.append((rel, rel, sha(b.encode()), sha(t.encode()), "release-candidate path correction: " + ", ".join(notes)))
with open(WS / "provenance/mapping_commsbio.tsv", "a") as fh:
    for r in rows: fh.write("\t".join(r) + "\n")
print(f"corrected {len(rows)} files")
for r in rows: print(r[0], "|", r[4])
