#!/usr/bin/env bash
# Acceptance test for the oxo-flow-mixscape port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow > "$TMP/dry-run-all.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-all.txt"

echo "==> dry-run for one sample (--samples first:1)"
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMP/dry-run-first.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-first.txt"

echo "==> dry-run with overridden config (parameter expansion)"
"$OXO" dry-run main.oxoflow --samples first:1 assay=RNA lda_npcs=7 project_name=probe \
    > "$TMP/dry-run-override.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-override.txt"

echo "==> dry-run with user-created annotation CSV (own-data recipe)"
printf 'name,data\nS1,test/fixtures/data/S1.rds\n' > "$TMP/user_annotation.csv"
"$OXO" dry-run main.oxoflow --samples first:1 \
    data_dir=test/fixtures/data annotation="$TMP/user_annotation.csv" \
    project_name=recipe_probe > "$TMP/dry-run-own-data.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-own-data.txt"

echo "==> dry-run + executed rendered shell with a spaced annotation path (quoting-safe annot_export)"
SPACED_DIR="$TMP/spaced dir with spaces"
mkdir -p "$SPACED_DIR"
printf 'name,data\nS1,test/fixtures/data/S1.rds\n' > "$SPACED_DIR/my annot.csv"
"$OXO" dry-run main.oxoflow --samples first:1 \
    data_dir=test/fixtures/data annotation="$SPACED_DIR/my annot.csv" \
    project_name=spaced_probe > "$TMP/dry-run-spaced.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-spaced.txt"
"$PYTHON" - "$SPACED_DIR/my annot.csv" <<'PY'
import os
import sys
sys.path.insert(0, os.path.join(os.getcwd(), "test"))
from shell_harness import RuleHarness

annotation = sys.argv[1]
expected = open(annotation, "r").read()
with RuleHarness() as h:
    r = h.run("annot_export",
              config={"annotation": annotation, "project_name": "spaced_probe"})
    if r.returncode != 0:
        raise SystemExit("spaced annot_export failed:\n" + r.output)
    out = r.declared_paths()[0]
    if not out.endswith("spaced_probe_annot.csv"):
        raise SystemExit("spaced output path not preserved: %s" % out)
    if open(out, "r").read() != expected:
        raise SystemExit("spaced annotation copy differs from source")
    if h.tmp_entries():
        raise SystemExit("spaced annot_export left scratch behind")
PY

echo "==> dry-run rejects the nonexistent config/annotation.csv path (required source input)"
if "$OXO" dry-run main.oxoflow --samples first:1 annotation=config/annotation.csv \
    > "$TMP/dry-run-missing-annotation.txt" 2>&1; then
    echo "expected dry-run with missing annotation path to fail preflight"
    exit 1
fi
grep -qE "missing 1 required source input" "$TMP/dry-run-missing-annotation.txt"

echo "==> dry-run with antibody_capture enabled (gated rule)"
"$OXO" dry-run main.oxoflow --samples first:1 antibody_capture=AB \
    > "$TMP/dry-run-antibody.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-antibody.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1
if grep -q '{sample}' "$TMP/debug.txt"; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi

echo "==> offline static regression checks (metadata, config/args, fixtures, env pins, fail-closed)"
"$PYTHON" test/check_static.py \
    --dry-run-all "$TMP/dry-run-all.txt" \
    --dry-run-first "$TMP/dry-run-first.txt" \
    --dry-run-override "$TMP/dry-run-override.txt" \
    --dry-run-own-data "$TMP/dry-run-own-data.txt" \
    --dry-run-spaced-annotation "$TMP/dry-run-spaced.txt" \
    --dry-run-missing-annotation "$TMP/dry-run-missing-annotation.txt" \
    --dry-run-antibody "$TMP/dry-run-antibody.txt" \
    --debug "$TMP/debug.txt"

echo "==> rendered-command branch tests (executed per rule/sample, stubs + mutations)"
"$PYTHON" test/test_rendered_branches.py

RSCRIPT_BIN=${RSCRIPT:-Rscript}
if command -v "$RSCRIPT_BIN" >/dev/null 2>&1 && \
   "$RSCRIPT_BIN" -e 'quit(status = if (requireNamespace("data.table", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)) 0 else 1)' >/dev/null 2>&1; then
    echo "==> cleanup helper tests (rule-scoped stale output clearing)"
    "$RSCRIPT_BIN" test/test_cleanup.R
else
    echo "==> cleanup helper tests skipped (R data.table/ggplot2 not available)"
fi

if command -v "$RSCRIPT_BIN" >/dev/null 2>&1 && \
   "$RSCRIPT_BIN" -e 'quit(status = if (requireNamespace("Seurat", quietly = TRUE)) 0 else 1)' >/dev/null 2>&1; then
    echo "==> live Mixscape/LDA/visualize fixture test (real Seurat path)"
    "$RSCRIPT_BIN" test/test_mixscape_fixture.R
else
    echo "==> live Mixscape/LDA/visualize fixture test skipped (Seurat R env not available)"
fi

echo "PASS"
