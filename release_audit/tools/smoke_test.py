#!/usr/bin/env python3
"""Release smoke test (light; no cluster). Run from the repository root with the project interpreter:

    EDITING_DATA_ROOT=<data root> python -I release_audit/tools/smoke_test.py

1. byte-compiles every Python file;
2. imports every shared library module (figstyle, network_common, fu_lib, qlib, xlib, ylib, flib, vlib, nlib, dlib) in a
   fresh isolated interpreter (python -I) with its own directory on sys.path;
3. for every other Python file (scripts run their analysis at import, so they are not imported), resolves each
   top-level import statically: standard library, installed distribution, or a sibling module;
4. checks every shell script with bash -n.
Prints one line per file and a summary; exit status 1 if anything fails.
"""
import ast, importlib.util, os, subprocess, sys
from pathlib import Path

REPO = Path.cwd()
PY = sys.executable
LIBS = ["figures/figstyle.py", "analysis/networks/network_common.py", "revision_analyses/replication_audit/fu_lib.py",
        "revision_analyses/luad_robustness/qlib.py", "revision_analyses/adar2_perturbation_binding/xlib.py",
        "revision_analyses/adar1_perturbation_binding/ylib.py", "revision_analyses/adar_regulator_screen/flib.py",
        "revision_analyses/second_cohort_validation/vlib.py", "revision_analyses/robustness_characterisation/nlib.py",
        "revision_analyses/functional_characterisation/dlib.py"]
if os.environ.get("VIENNARNA_SITE"):                         # optional ViennaRNA bindings (functional analysis)
    sys.path.insert(0, os.environ["VIENNARNA_SITE"])
files = sorted(p for p in REPO.rglob("*.py") if ".git" not in p.parts and ".venv" not in p.parts)
fail = 0; n_compile = n_import = n_static = 0
for p in files:
    try:
        compile(p.read_bytes(), str(p), "exec"); n_compile += 1          # in memory; writes no .pyc
    except SyntaxError as e:
        print("COMPILE_FAIL", p.relative_to(REPO), e); fail += 1
for rel in LIBS:
    p = REPO / rel
    code = f"import sys; sys.path.insert(0, {str(p.parent)!r}); import {p.stem}; print('ok')"
    r = subprocess.run([PY, "-B", "-I", "-c", code], capture_output=True, text=True, cwd=REPO, env={**os.environ, "MPLBACKEND": "Agg"})
    ok = r.returncode == 0 and r.stdout.strip().endswith("ok")
    print("IMPORT_OK  " if ok else "IMPORT_FAIL", rel, "" if ok else r.stderr.strip().splitlines()[-1:])
    n_import += ok; fail += not ok
stdlib = set(sys.stdlib_module_names)
for p in files:
    if str(p.relative_to(REPO)) in LIBS:
        continue
    tree = ast.parse(p.read_text())
    mods = set()
    for node in tree.body:                                        # top-level imports only
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            mods.add(node.module.split(".")[0])
    # siblings and the directories that scripts add to sys.path (sibling modules or other module directories)
    local = {q.stem for q in p.parent.glob("*.py")} | {Path(l).stem for l in LIBS}
    missing = [m for m in sorted(mods) if m not in stdlib and m not in local and importlib.util.find_spec(m) is None]
    if missing:
        print("STATIC_FAIL", p.relative_to(REPO), missing); fail += 1
    else:
        n_static += 1
sh = sorted(p for p in REPO.rglob("*.sh") if ".git" not in p.parts)
n_sh = 0
for p in sh:
    r = subprocess.run(["bash", "-n", str(p)], capture_output=True, text=True)
    if r.returncode: print("BASH_FAIL", p.relative_to(REPO), r.stderr.strip()); fail += 1
    else: n_sh += 1
print(f"SUMMARY python_files={len(files)} compiled={n_compile} libraries_imported={n_import}/{len(LIBS)} "
      f"scripts_imports_resolved={n_static}/{len(files) - len(LIBS)} shell_ok={n_sh}/{len(sh)} failures={fail}")
sys.exit(1 if fail else 0)
