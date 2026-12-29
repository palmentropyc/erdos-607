#!/bin/sh
set -eu

mkdir -p logs

echo "=== Checking pure-stdlib & zero-assert compliance ===" > logs/compliance.log
python3 -I - <<'PY' >> logs/compliance.log 2>&1
import ast
import sys

STDLIB = getattr(sys, "stdlib_module_names", set())
for fname in ("verify_all.py", "verify_independent.py"):
    with open(fname, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=fname)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise SystemExit(f"Forbidden assert statement found in {fname}:{node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if STDLIB and root not in STDLIB:
                    raise SystemExit(f"Non-stdlib import {root} in {fname}")
        if isinstance(node, ast.ImportFrom) and node.module:
            root = node.module.split(".")[0]
            if STDLIB and root not in STDLIB:
                raise SystemExit(f"Non-stdlib import {root} in {fname}")
print("Compliance OK: both scripts use pure Python 3 stdlib only and zero assert statements.")
PY
cat logs/compliance.log

echo "=== Running primary verification (verify_all.py) ==="
python3 -I verify_all.py > logs/verify_all.log 2>&1
cat logs/verify_all.log

echo "=== Running independent verification (verify_independent.py) ==="
python3 -I verify_independent.py > logs/verify_independent.log 2>&1
cat logs/verify_independent.log

echo "ALL CHECKS SUCCEEDED."
