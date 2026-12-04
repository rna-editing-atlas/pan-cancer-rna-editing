# Release scan (2026-11-26)

Scope: the whole worktree except the `.git` metadata. All searches use `command grep`; character classes such as `hh[a]` keep this report from matching its own patterns (the interactive `grep` on the
build host is a wrapper that can skip files).

## Commands

```bash
# A. machine paths, host names, user names, unrelated internal project codes
command grep -rnIE "/home/hh[a]|/data/loca[l]|gpu-0[0-9]|cpu-0[1]|\bhh[a]\b|emperorha[y]|\b(P000[1-9]|B000[0-9]|A000[0-9]|I000[0-9]|PF000[0-9])\b|CARME[N]" --exclude-dir=.git --exclude=.git .
# B. e-mail addresses
command grep -rnIoE "[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}" --exclude-dir=.git --exclude=.git .
# C. credentials
command grep -rnIiE "ap[i][_-]?key|\bto[k]en\b|secre[t]|passwor[d]|BEGIN .*PRIVATE KE[Y]|ghp_[A-Za-z0-9]{10,}|\bsk-[A-Za-z0-9]{10,}" --exclude-dir=.git --exclude=.git .
# D. binary files (raw bytes), then gzip contents and workbook XML
command grep -rlaE "/home/hh[a]|/data/loca[l]|gpu-0[0-9]|\bhh[a]\b|emperorha[y]|\bP000[1-9]\b" --exclude-dir=.git --exclude=.git .
for f in $(find . -name "*.gz" -not -path "./.git/*"); do zcat "$f" | command grep -caE "<pattern A>|@[A-Za-z0-9-]+\.(com|org|net|kr|edu)"; done
for f in $(find . -name "*.xlsx" -not -path "./.git/*"); do unzip -p "$f" 'xl/*' 'docProps/*' | command grep -caE "<pattern A>"; done
```

## Final result

| Check | Hits | Notes |
|---|---|---|
| A. paths / hosts / users / project codes (text) | **0** | |
| B. e-mail addresses | **0** | |
| C. credentials | 1, false positive | `docs/REPRODUCE.md:71` ("...-level comparison in `provenance/`", describing a code comparison) |
| D. binary raw-byte search | 3, false positives | random byte sequences matching the user-name pattern inside compressed data: `results/tables/audit/meta_all_models_validation.tsv.gz`, `results/reproducible_editing_revision/figures/RevFig4_representative_sites.png`, `results/adjustment_reassessment/reassessment_candidates.xlsx` |
| D. gzip contents (160 files) | **0** | |
| D. workbook XML (10 workbooks, cells and document properties) | **0** | |

The file `.git` in the worktree root (a git worktree pointer containing the local path) is git metadata, not tracked
content, and is not part of any commit.

## What was found and fixed

| Finding | Action |
|---|---|
| Node-specific data root, scratch, interpreter, container and submit paths in the integrated code (`vlib.py`, chains, HUVEC wrappers, plans) | Replaced by `EDITING_DATA_ROOT` (default `<repo>/data`), `EDITING_SCRATCH`, `PYTHON`, `EDITING_CONTAINER`, `EDITING_BIND`, `SUBMIT_DIR`, `REPO` (`release_audit/tools/build_commsbio_additions.py`) |
| Host name in comments/plans | "the compute node" |
| Internal project code in Slurm job names and comments | `editing-...`; base renaming rules |
| Inherited: user name in `squeue -u`, job names containing spaces | `"$USER"`, `editing-...` (`fix_rc_paths.py`) |
| Inherited: node paths, host name and project code in documentation cells of `luad_singlecell_tables.xlsx` (1 cell) and `adar1_evidence_corrected.xlsx` (5 cells) | Text cells sanitised, values unchanged (`sanitize_workbooks.py`; verified cell by cell) |
| Third-party submitter e-mail in downloaded GEO series records (`b1_records/`) | Not copied (`provenance/excluded_commsbio.tsv`) |
| Run logs / stdout captures with node paths | Not copied |
| Functional analysis: machine-specific ViennaRNA site directory in `c01`/`c01b`; runtime location and a host name in the dated plan; inputs addressed through the repository's `data` link or internal metadata folder | Optional `VIENNARNA_SITE`; plan wording generalised; inputs read from `EDITING_DATA_ROOT` (`build_d063_additions.py`) |

The assembly tools take every machine-specific location as an argument and contain none themselves.

## Internal decision identifiers

558 occurrences of 41 decision IDs (D-003 … D-063) remain in code comments, dated plans and some table cells. They were
kept, as in the previous release candidates, because they link each analysis to its dated plan and amendment record;
`docs/GLOSSARY.md` explains each ID (a post-freeze table was added for D-049 … D-063). File names containing `D062_` or `D063`
(`D062_FigS_technical_robustness*`, `D063Fig1_*`, `D063FigS_functional*`, `d063_*` workbooks) are kept so that the data stay byte-identical to the analysis outputs. If the PI
prefers, a later pass can rename them; this needs a code and data rename, not a text edit.
