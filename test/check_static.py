#!/usr/bin/env python3
"""Offline static regression checks for the oxo-flow-mixscape port.

Run from anywhere: python3 test/check_static.py
Optional: --dry-run-all/--dry-run-first/--dry-run-override/--debug FILE
to also validate rendered plan/debug output collected by test/run.sh.

Covers: metadata/scope consistency, config defaults and placeholder expansion,
script-argument contracts (incl. config_export ordering), env pin coverage,
fixture truth (Seurat RDS metadata/guides/assay/cell-gene names), README
claims, and fail-closed output handling. Stdlib only, Python 3.6+, no network.
"""
import argparse
import ast
import csv
import gzip
import json
import re
import shlex
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ERRORS = []


def check(cond, msg):
    if not cond:
        ERRORS.append(msg)
        print("FAIL: %s" % msg)
    return cond


def text(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def text_if_exists(rel):
    path = ROOT / rel
    if not path.is_file():
        return None
    return path.read_text(encoding="utf-8")


def strip_comment(line):
    """Remove a # comment outside double quotes."""
    quote = False
    escaped = False
    for i, ch in enumerate(line):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and quote:
            escaped = True
            continue
        if ch == '"':
            quote = not quote
            continue
        if ch == "#" and not quote:
            return line[:i]
    return line


def parse_value(raw):
    raw = raw.strip()
    if raw == "true":
        return True
    if raw == "false":
        return False
    try:
        return ast.literal_eval(raw)
    except Exception:
        return raw


def parse_config(src):
    m = re.search(r"(?m)^\[config\]\s*$\n?", src)
    section = src[m.end():] if m else ""
    out = {}
    for line in section.splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and out:
            break
        if not stripped or stripped.startswith("#"):
            continue
        m = re.match(r"^([a-z_][a-z0-9_]*)\s*=\s*(.*)$", line)
        if m:
            out[m.group(1)] = parse_value(strip_comment(m.group(2)))
    return out


def rule_blocks(src):
    return re.split(r"(?m)^\[\[rules\]\]\s*$", src)[1:]


def rule_name(block):
    m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
    return m.group(1) if m else None


def rule_outputs(block):
    m = re.search(r"(?ms)^output\s*=\s*\[(.*?)\]", block)
    return re.findall(r'"([^"]+)"', m.group(1)) if m else []


def rule_when(block):
    m = re.search(r"(?m)^when\s*=\s*['\"](.*?)['\"]\s*$", block)
    return m.group(1) if m else None


def unescape_toml(s):
    return s.replace('\\"', '"').replace("\\\\", "\\")


def rule_string(block, field):
    # Triple-quoted blocks must be tested FIRST: the single-line pattern also
    # matches the opening `field = """` line and would return a single quote.
    m = re.search(r'(?ms)^%s\s*=\s*"""(.*?)"""' % re.escape(field), block)
    if m:
        return unescape_toml(m.group(1).strip())
    m = re.search(r'(?m)^%s\s*=\s*"(.*)"\s*$' % re.escape(field), block)
    if m:
        value = unescape_toml(m.group(1))
        return value if value != '"' else None
    return None


def rule_env(block):
    m = re.search(r'(?m)^conda\s*=\s*"([^"]+)"', block)
    return m.group(1) if m else None


def env_dependencies(path):
    deps = []
    in_deps = False
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = strip_comment(line).strip()
        if not stripped:
            continue
        if stripped == "dependencies:":
            in_deps = True
            continue
        if in_deps:
            if stripped.startswith("- "):
                deps.append(stripped[2:].strip())
            elif not stripped.startswith("#"):
                in_deps = False
    return deps


def plan_count(output):
    m = re.search(r"would run:\s*(\d+)", output)
    if m:
        return int(m.group(1))
    m = re.search(r"(\d+)\s+rules would execute", output)
    return int(m.group(1)) if m else None


def unresolved_placeholders(output):
    hits = []
    for line in output.splitlines():
        if "WARN" in line:
            continue
        for m in re.finditer(r"\{(?:sample|config\.[a-z0-9_]+|input|output)", line):
            hits.append(m.group(0))
    return hits


def r_script_arg_errors(script, nargs, rsrc):
    """Return contract violations between a command's arg count and args[]."""
    errors = []
    indices = sorted(set(int(x) for x in re.findall(r"\bargs\[(\d+)\]", rsrc)))
    if not indices:
        return ["%s does not index args[]" % script]
    if nargs != max(indices):
        errors.append("%s passes %d args but script reads args[1..%d]"
                      % (script, nargs, max(indices)))
    if indices != list(range(1, max(indices) + 1)):
        errors.append("%s reads non-contiguous args[] indices %r" % (script, indices))
    return errors


def lda_fail_closed_errors(rsrc):
    """Return violations if lda.R can turn errors/empty data into success."""
    errors = []
    if re.search(r"\btry(Catch)?\s*\(", rsrc):
        errors.append("lda.R wraps computation in try/tryCatch (errors may be swallowed)")
    if re.search(r"\bquit\s*\(", rsrc):
        errors.append("lda.R calls quit() instead of failing nonzero")
    if re.search(r"status\s*=\s*0", rsrc):
        errors.append("lda.R sets exit status 0 on a failure path")
    if re.search(r"empty_lda_outputs|saveRDS\s*\(\s*list\s*\(\s*\)", rsrc):
        errors.append("lda.R can write empty placeholder outputs")
    for need in ("PrepLDA(", "RunLDA("):
        if need not in rsrc:
            errors.append("lda.R missing real %s call" % need)
    if not re.search(r"ko_cells\s*==\s*0[\s\S]{0,400}?\bstop\s*\(", rsrc):
        errors.append("lda.R no-perturbed-cells branch does not stop()")
    if not re.search(r"length\(projected_pcs\)\s*==\s*0[\s\S]{0,400}?\bstop\s*\(", rsrc):
        errors.append("lda.R empty-projection branch does not stop()")
    return errors


def usability_doc_errors(readme, config, env_pins):
    """Return README claims that contradict the shipped files/code.

    Guards the own-data recipe, the outputs/QC map, and the documented
    upstream r-matrix pin divergence. Kept as a function so the mutation
    self-test can prove legacy wording is rejected.
    """
    errors = []
    # 1. annotation: real configured default vs nonexistent config/ file
    if "config/annotation.csv" in readme:
        errors.append("README points users at nonexistent config/annotation.csv")
    if config["annotation"] not in readme:
        errors.append("README does not document configured annotation default %s"
                      % config["annotation"])
    if not (ROOT / config["annotation"]).is_file():
        errors.append("configured annotation file missing: %s" % config["annotation"])
    if (ROOT / "config/annotation.csv").exists():
        errors.append("config/annotation.csv unexpectedly exists (documentation claim drifted)")
    if re.search(r"_annot\.csv[^\n]*\{config\.annotation\}", readme) is None:
        errors.append("README outputs tree does not say the annot copy comes from {config.annotation}")
    if "annotation=/path/to/annotation.csv" not in readme:
        errors.append("README own-data recipe does not show annotation=/path/to/annotation.csv")
    if "required source input" not in readme:
        errors.append("README does not state that the annotation CSV is a required source input")
    # 2. mixscape_stats.csv holds raw cell counts (plot uses percentages)
    for bad in ("per-guide classification proportions",
                "per-guide classification percentages"):
        if bad in readme:
            errors.append("README still describes mixscape_stats.csv as %r" % bad)
    if re.search(r"mixscape_stats\.csv[^\n]*cell counts", readme) is None:
        errors.append("README does not describe mixscape_stats.csv as cell counts")
    # 3. *_stats.txt contain only cells:/features: object dimensions
    for bad in ("Mixscape class statistics", "filtered class statistics"):
        if bad in readme:
            errors.append("README still describes *_stats.txt as %r" % bad)
    for fname in ("ALL_stats.txt", "FILTERED_stats.txt"):
        if re.search(r"%s[^\n]*(dimensions|object size)[^\n]*\(cells:"
                     % re.escape(fname), readme) is None:
            errors.append("README does not describe %s as cells:/features: object dimensions"
                          % fname)
    if "not per-class statistics" not in readme:
        errors.append("README does not clarify *_stats.txt are not per-class statistics")
    # 4. FILTERED_metadata.csv is metadata only; LDA/UMAP coordinates elsewhere
    if "metadata with LDA/UMAP coordinates" in readme:
        errors.append("README still claims FILTERED_metadata.csv has LDA/UMAP coordinates")
    if re.search(r"FILTERED_metadata\.csv[^\n]*(metadata columns only|no LDA/UMAP coordinates)",
                 readme) is None:
        errors.append("README does not state FILTERED_metadata.csv holds metadata columns only")
    if re.search(r"LDA_data\.csv[^\n]*(coordinates|embedding)", readme) is None:
        errors.append("README does not document LDA_data.csv as exported LDA coordinates")
    if "ldaumap" not in readme or ">=3 LDA" not in readme:
        errors.append("README does not document ldaumap gating (>=3 LDA dimensions)")
    # 4b. troubleshooting symptom must quote the actual lda.R error string
    if "lack of sufficient DE genes" in readme:
        errors.append("README still uses the fabricated 'lack of sufficient DE genes' symptom")
    if ("PrepLDA produced no perturbation projections: no perturbation had >= "
            "N significant DE genes at logfc.threshold=...") not in readme:
        errors.append("README symptom does not quote the actual scripts/lda.R PrepLDA error string")
    if "Fewer than N DE genes" not in readme:
        errors.append("README does not mention the RunMixscape 'Fewer than N DE genes' message")
    # 4c. FILTERED_object.rds reductions list must include the inherited pca
    if re.search(r"FILTERED_object\.rds[^\n]*reductions:[^\n]*inherited pca", readme) is None:
        errors.append("README outputs tree omits the inherited pca reduction of FILTERED_object.rds")
    if "inherited `pca`" not in readme:
        errors.append("README FILTERED_object.rds prose omits the inherited pca reduction")
    # 5. plots/LDA_UMAP.png is a violin for single-perturbation (1-D LDA) runs
    if "LDA UMAP projection" in readme:
        errors.append("README still describes plots/LDA_UMAP.png only as a UMAP projection")
    if re.search(r"LDA_UMAP\.png[^\n]*violin", readme, re.I) is None:
        errors.append("README does not document the LDA 1-score violin for 1-D LDA")
    # 6. top-line parity + unified r-matrix pin divergence
    if "same tools and pinned versions" in readme:
        errors.append("README still claims same tools and pinned versions without the core qualifier")
    if "same core tools and pinned versions" not in readme:
        errors.append("README does not state same core tools and pinned versions")
    if "r-matrix=1.6_1.1" not in readme:
        errors.append("README does not document upstream seurat_lda r-matrix=1.6_1.1 divergence")
    if env_pins.get("r-matrix") != {"1.6_5"}:
        errors.append("port env r-matrix pins are not unified at 1.6_5: %r"
                      % env_pins.get("r-matrix"))
    return errors


def metadata_engine_errors(meta):
    """Engine-class contract (site docs/about/workflow-repo-spec.md): a port
    declares the UPSTREAM workflow engine ("nextflow" or "snakemake");
    "oxo-flow" names the runtime and belongs only in installation.engine.
    The upstream epigen/mixscape_seurat v2.0.3 is a Snakemake workflow
    (workflow/Snakefile at the pinned sha), so engine must be "snakemake"."""
    errors = []
    if meta.get("origin") == "port":
        if meta.get("engine") not in ("nextflow", "snakemake"):
            errors.append(
                "port metadata engine must be the upstream workflow engine "
                "'nextflow' or 'snakemake' (per workflow-repo-spec), got %r; "
                "'oxo-flow' is the runtime and lives in installation.engine only"
                % (meta.get("engine"),))
    install = meta.get("installation", {}).get("engine", "")
    if not install.startswith("oxo-flow"):
        errors.append(
            "metadata installation.engine must still declare the oxo-flow "
            "runtime requirement, got %r" % (install,))
    return errors


def run_engine_guard_mutation_selftest(meta):
    """Mutation self-test: the guard must reject the wrong engine values
    (the old misdeclared "oxo-flow", and a missing engine), so the check
    cannot pass vacuously after a guard regression."""
    for wrong in ("oxo-flow", None):
        mutated = dict(meta)
        if wrong is None:
            mutated.pop("engine", None)
        else:
            mutated["engine"] = wrong
        check(bool(metadata_engine_errors(mutated)),
              "metadata engine guard did not reject engine=%r" % (wrong,))


def shell_fail_closed_errors(rule, shell, needs_input=False):
    """Return violations for a hardened shell rule (strict, scratch, guards)."""
    errors = []
    if shell is None:
        return ["%s has no shell" % rule]
    required = [
        ("set -euo pipefail", "strict mode"),
        (". scripts/guard_shell.sh", "guard helper source"),
        ('tmp=$(mktemp -d "${TMPDIR:-/tmp}/', "per-rule TMPDIR scratch"),
        ('cleanup() { rm -rf "$tmp"; }', "cleanup function"),
        ("trap cleanup EXIT", "EXIT trap"),
        ("mx_assert_safe_output", "unsafe output guard"),
        ("mx_clear_declared_file", "stale declared output clear"),
        ("mx_publish_staged_file", "guarded atomic publish"),
    ]
    if needs_input:
        required.append(("mx_guard_input_inside_output", "input/output ownership guard"))
    if rule.startswith("env_export"):
        required.extend([
            ('conda env export > "$staged"', "staged conda export"),
            ('[ ! -s "$staged" ]', "non-empty environment validation"),
            ("grep -q '^name:'", "name: validation"),
            ("grep -q '^dependencies:'", "dependencies: validation"),
        ])
    elif rule == "annot_export":
        required.extend([
            ('input="{input}"', "quoted input assignment"),
            ('output="{output}"', "quoted output assignment"),
            ('cp -- "$input" "$staged"', "staged annotation copy"),
            ('cmp -s -- "$input" "$staged"', "copy byte validation"),
            ("[ ! -r \"$input\" ]", "input readability check"),
        ])
    for needle, label in required:
        if needle not in shell:
            errors.append("%s shell missing %s (%r)" % (rule, label, needle))
    for pattern, label in ((r"\|\|\s*true", "|| true"),
                           (r"\btouch\s", "touch"),
                           (r";\s*exit\s+0", "exit 0")):
        if re.search(pattern, shell):
            errors.append("%s shell contains masked pattern %s" % (rule, label))
    if shell.count("trap cleanup EXIT") != 1:
        errors.append("%s shell must install exactly one cleanup trap" % rule)
    return errors


def guard_shell_errors(gsrc):
    """Return violations for scripts/guard_shell.sh."""
    errors = []
    for needle in ("mx_canonical_path()", "mx_assert_safe_output()",
                   "mx_guard_input_inside_output()", "mx_clear_declared_file()",
                   "mx_publish_staged_file()"):
        if needle not in gsrc:
            errors.append("guard_shell.sh missing function %s" % needle)
    for pattern, label in (
            (r"-lt 40", "bounded symlink resolution"),
            (r"is a directory where a file is expected", "directory output refusal"),
            (r"refusing to clear outputs", "ownership guard refusal"),
            (r'if \[ ! -f "\$src" \] \|\| \[ -L "\$src" \];', "staged source check"),
            (r'if \[ ! -d "\$dir" \] \|\| \[ -L "\$dir" \];', "destination dir check"),
            (r'mktemp "\$dir/\.\$\{base\}\.publish\.XXXXXX"', "destination temp file"),
            (r'! cp -f "\$src" "\$pub"', "guarded publish copy"),
            (r'rm -f "\$pub"', "publish temp cleanup"),
            (r'chmod 0644 "\$pub"', "published permissions"),
            (r'became a non-regular path before publish', "pre-mv recheck"),
            (r'mv -f "\$pub" "\$dest"', "atomic publish move"),
            (r'published output .* missing or not a regular file', "post-publish check"),
            (r'nested_pub="\$dest/', "post-publish nested temp cleanup"),
            (r'rm -f -- "\$nested_pub"', "post-publish nested temp removal"),
            (r'\|\|\s*true', "masked failure")):
        present = re.search(pattern, gsrc) is not None
        if label == "masked failure":
            if present:
                errors.append("guard_shell.sh contains || true")
        elif not present:
            errors.append("guard_shell.sh missing %s (%s)" % (label, pattern))
    return errors


def export_config_errors(src):
    """Return violations for scripts/export_config.py."""
    errors = []
    for needle in ("EXPECTED_CONFIG_ARGS = 22", "EXPECTED_TOTAL_ARGS",
                   "len(args) != EXPECTED_TOTAL_ARGS",
                   "assert_safe_output_path(out_path",
                   "clear_stale_output(out_path",
                   "yaml.dump(", "yaml.safe_load(", "parsed != config",
                   "tempfile.mkdtemp(prefix=\"mixscape-config-export.\"",
                   "os.replace(published, out_path)",
                   "shutil.rmtree(tmp_dir)",
                   "could not remove scratch directory",
                   "could not remove staged publish file",
                   "os.path.islink(out_path) or os.path.isdir(out_path)",
                   "parent directory does not exist",
                   "is a directory where a file is expected"):
        if needle not in src:
            errors.append("export_config.py missing %s" % needle)
    if re.search(r"\|\|\s*true", src):
        errors.append("export_config.py contains || true")
    return errors


def r_script_fail_closed_errors(script, rsrc):
    """Return violations for the hardened R rule scripts."""
    errors = []
    if "assert_inputs_outside_outputs(" not in rsrc:
        errors.append("%s missing input/output ownership guard" % script)
    if re.search(r"\btry(Catch)?\s*\(", rsrc):
        errors.append("%s wraps computation in try/tryCatch" % script)
    if re.search(r"\bquit\s*\(", rsrc):
        errors.append("%s calls quit() instead of failing nonzero" % script)
    if re.search(r"\|\|\s*true", rsrc):
        errors.append("%s contains || true" % script)
    if script == "scripts/mixscape.R":
        for needle in ("validate_output_files(", "validate_output_directories(",
                       'length(args) != 18', "NormalizeData(",
                       "FindVariableFeatures(", "ScaleData("):
            if needle not in rsrc:
                errors.append("mixscape.R missing %s" % needle)
    elif script == "scripts/lda.R":
        for needle in ("validate_output_files(", "assert_nonempty_matrix(",
                       'length(args) != 7'):
            if needle not in rsrc:
                errors.append("lda.R missing %s" % needle)
        for pattern, label in (
                (r"ko_cells\s*==\s*0[\s\S]{0,400}?\bstop\s*\(", "no-perturbed-cells stop"),
                (r"nt_cells\s*==\s*0[\s\S]{0,400}?\bstop\s*\(", "no-non-targeting-cells stop"),
                (r"length\(projected_pcs\)\s*==\s*0[\s\S]{0,400}?\bstop\s*\(", "empty projection stop"),
                (r"if \(lda_dims >= 3\)\s*\{[^}]*RunUMAP", "ldaumap gate"),
                (r"if \(lda_dims == 1\)", "1-D LDA branch"),
                (r"if \(lda_dims == 2\)", "2-D LDA branch")):
            if re.search(pattern, rsrc, re.S) is None:
                errors.append("lda.R missing %s" % label)
    elif script == "scripts/visualize.R":
        if "validate_output_directories(" not in rsrc:
            errors.append("visualize.R missing output directory validation")
        if 'length(args) != 7' not in rsrc:
            errors.append("visualize.R missing argument count check")
    elif script == "scripts/visualize_antibody.R":
        if "validate_output_directories(" not in rsrc:
            errors.append("visualize_antibody.R missing output directory validation")
        for needle in ("length(args) != 4",
                       "antibody_capture must be non-empty",
                       "without path separators"):
            if needle not in rsrc:
                errors.append("visualize_antibody.R missing %s" % needle)
    return errors


def run_static_checks():
    src = text("main.oxoflow")
    config = parse_config(src)
    blocks = rule_blocks(src)
    names = [rule_name(b) for b in blocks]
    meta = json.loads(text("metadata.json"))

    # ---- metadata / scope consistency --------------------------------
    check(len(blocks) == 8, "expected 8 rules in main.oxoflow, found %d" % len(blocks))
    check(meta.get("rule_count") == len(names),
          "metadata rule_count %r != actual rule count %d" % (meta.get("rule_count"), len(names)))
    check(meta.get("scope") == names,
          "metadata scope does not match rule names in main.oxoflow")
    check(meta.get("excluded") == [], "metadata excluded should be empty")
    check(len(set(names)) == len(names), "duplicate rule names in main.oxoflow")
    for err in metadata_engine_errors(meta):
        check(False, err)
    run_engine_guard_mutation_selftest(meta)

    # ---- config defaults, placeholders, config_export order -----------
    expected_defaults = {
        "mem": "32000", "threads": "1",
        "annotation": "test/fixtures/annotation.csv",
        "result_path": "results", "project_name": "myCROPseq",
        "data_dir": "test/fixtures/data", "grna_split_symbol": "-",
        "assay": "SCT", "variable_features_only": "0",
        "grna_col": "gRNAcall", "gene_col": "KOcall",
        "nt_term": "NonTargeting", "n_neighbors": "30", "ndims": "40",
        "cps_split_by_col": "", "fine_mode": "FALSE", "lfc_th": "0.1",
        "mixscape_split_by_col": "", "min_de_genes": "5", "min_cells": "5",
        "prtb_type": "KO", "lda_npcs": "10", "antibody_capture": "",
    }
    check(config == expected_defaults,
          "config defaults drifted from expected defaults (got keys %r)" % sorted(config))
    used_cfg = set(re.findall(r"\{config\.([a-z0-9_]+)\}", src))
    check(used_cfg <= set(config),
          "undefined config placeholders: %r" % sorted(used_cfg - set(config)))
    check(set(config) <= used_cfg,
          "config keys never substituted in main.oxoflow: %r" % sorted(set(config) - used_cfg))

    ce = next((b for b in blocks if rule_name(b) == "config_export"), "")
    ce_cmd = rule_string(ce, "script") or ""
    ce_placeholders = re.findall(r"\{config\.([a-z0-9_]+)\}", ce_cmd)
    exp_src = text("scripts/export_config.py")
    tup = re.search(r"out_path\s*=\s*args\[-1\][\s\S]*?\(\s*(.*?)\s*\)\s*=\s*args\[:-1\]",
                    exp_src, re.S)
    tuple_names = []
    if tup:
        tuple_names = [x.strip() for x in tup.group(1).replace("\n", " ").split(",") if x.strip()]
    check(len(tuple_names) == 22 and len(ce_placeholders) == 22,
          "config_export expects 22 config args (script tuple %d, rule %d)"
          % (len(tuple_names), len(ce_placeholders)))
    check(ce_placeholders == tuple_names,
          "config_export argument order in main.oxoflow differs from scripts/export_config.py")
    for err in export_config_errors(exp_src):
        check(False, err)
    for anchor in ("len(args) != EXPECTED_TOTAL_ARGS",
                   "assert_safe_output_path(out_path, \"config output path\")",
                   "parsed != config",
                   "os.replace(published, out_path)",
                   "shutil.rmtree(tmp_dir)"):
        check(anchor in exp_src,
              "export_config.py static mutation anchor missing: %s" % anchor)
        check(bool(export_config_errors(exp_src.replace(anchor, "pass"))),
              "export_config.py static guard failed to reject mutation %r" % anchor)

    # ---- rule structure, scripts, env pins ----------------------------
    scripts_referenced = set()
    for block in blocks:
        name = rule_name(block)
        check(bool(re.search(r'(?m)^description\s*=\s*"', block)),
              "rule %s has no description" % name)
        for field in ("script", "shell"):
            val = rule_string(block, field)
            if not val:
                continue
            for m in re.finditer(r"(?:^|\s)(scripts/[A-Za-z0-9_./-]+)", val):
                scripts_referenced.add(m.group(1))
    for rel in sorted(scripts_referenced):
        check((ROOT / rel).is_file(), "referenced script missing: %s" % rel)
    check((ROOT / "scripts/utils.R").is_file(), "scripts/utils.R missing")
    check((ROOT / "scripts/guard_shell.sh").is_file(),
          "scripts/guard_shell.sh missing")
    check("scripts/guard_shell.sh" in scripts_referenced,
          "guard_shell.sh is not referenced by any rule shell")
    gsrc = text("scripts/guard_shell.sh")
    for err in guard_shell_errors(gsrc):
        check(False, err)
    for anchor, replacement in (
            ("-lt 40", "-lt 0"),
            ("is a directory where a file is expected", "directory output"),
            ("became a non-regular path before publish", "destination check")):
        check(anchor in gsrc, "guard_shell mutation anchor missing: %s" % anchor)
        check(bool(guard_shell_errors(gsrc.replace(anchor, replacement))),
              "guard_shell static guard failed to reject mutation %r" % anchor)
    for anchor, replacement in (
            ('rm -f -- "$nested_pub" 2>/dev/null || :', ":"),
            ('nested_pub="$dest/$(basename "$pub")"', "nested_pub=/nonexistent")):
        check(anchor in gsrc, "guard_shell post-publish mutation anchor missing: %s" % anchor)
        check(bool(guard_shell_errors(gsrc.replace(anchor, replacement))),
              "guard_shell static guard failed to reject post-publish mutation %r" % anchor)
    for rel in sorted(scripts_referenced):
        if rel.endswith(".R"):
            rsrc = text_if_exists(rel)
            check(rsrc is not None and 'source("scripts/utils.R")' in rsrc,
                  "%s does not source scripts/utils.R" % rel)
        elif rel == "scripts/guard_shell.sh":
            check(not rel.endswith(".R"), "guard shell misclassified")

    env_files = sorted(p.name for p in (ROOT / "envs").glob("*.yaml"))
    env_set = set()
    env_pins = {}
    all_deps = set()
    for fname in env_files:
        deps = env_dependencies(ROOT / "envs" / fname)
        check(bool(deps), "envs/%s has no dependencies" % fname)
        for dep in deps:
            check("=" in dep, "unpinned dependency in envs/%s: %s" % (fname, dep))
            check(re.match(r"^[A-Za-z0-9_.-]+=[^=]+$", dep) is not None,
                  "malformed dependency pin in envs/%s: %s" % (fname, dep))
            pkg, ver = dep.split("=", 1)
            all_deps.add(pkg)
            env_pins.setdefault(pkg, set()).add(ver)

    no_env = []
    referenced_envs = set()
    for block in blocks:
        name = rule_name(block)
        env = rule_env(block)
        if env is None:
            no_env.append(name)
        else:
            referenced_envs.add(env)
            check((ROOT / env).is_file(), "rule %s references missing env %s" % (name, env))
    check(no_env == ["annot_export"], "expected only annot_export without an env, got %r" % no_env)
    # Hardened shell rules: strict mode, scratch cleanup, ownership/stale
    # guards, validation and guarded atomic publish. annot_export also has to
    # quote both path placeholders so spaced annotation paths survive.
    for rule_key, needs_input in (("annot_export", True),
                                  ("env_export_mixscape", False),
                                  ("env_export_lda", False)):
        blk = next((b for b in blocks if rule_name(b) == rule_key), "")
        shell_val = rule_string(blk, "shell")
        for err in shell_fail_closed_errors(rule_key, shell_val, needs_input):
            check(False, err)
        if shell_val:
            for anchor in ("set -euo pipefail", "trap cleanup EXIT",
                           "mx_publish_staged_file"):
                if anchor in shell_val:
                    mutated = shell_val.replace(anchor, "", 1)
                    check(bool(shell_fail_closed_errors(rule_key, mutated, needs_input)),
                          "%s shell static guard failed to reject removal of %r"
                          % (rule_key, anchor))
    check(referenced_envs == set("envs/" + f for f in env_files),
          "env files referenced by rules do not match envs/: %r" % sorted(referenced_envs))

    toolchain = meta.get("installation", {}).get("toolchain", "")
    meta_pins = re.findall(r"([a-z][a-z0-9.-]*)\s+([0-9][A-Za-z0-9._-]*)", toolchain)
    check(len(meta_pins) >= 10, "metadata toolchain pin list too short: %r" % meta_pins)
    for pkg, ver in meta_pins:
        check(pkg in env_pins, "metadata pin %s not declared in envs/" % pkg)
        check(env_pins.get(pkg) == {ver},
              "metadata pin %s %s != env pins %r" % (pkg, ver, env_pins.get(pkg)))
    readme = text("README.md")
    readme_pins = re.findall(r"(r-[a-z0-9-]+|pyyaml)\s+([0-9][A-Za-z0-9._-]*)", readme)
    check(("r-seurat", "4.4.0") in readme_pins and ("r-seuratobject", "4.1.4") in readme_pins,
          "README env pin versions missing (expected r-seurat 4.4.0 / r-seuratobject 4.1.4)")
    for pkg, ver in readme_pins:
        check(pkg in env_pins and ver in env_pins[pkg],
              "README pin %s %s does not match envs/%r" % (pkg, ver, env_pins.get(pkg)))

    meta_tools = [t.lower() for t in meta.get("tools", []) if t.lower() != "conda"]
    for tool in meta_tools:
        check(tool in all_deps or ("r-" + tool) in all_deps,
              "metadata tool %s not present in envs/" % tool)
    for dep in sorted(all_deps):
        short = dep[2:] if dep.startswith("r-") else dep
        check(short in meta_tools, "env dependency %s missing from metadata tools" % dep)

    # ---- R script positional-argument contracts -----------------------
    commands = {}
    for block in blocks:
        name = rule_name(block)
        cmd = None
        script_field = rule_string(block, "script")
        if script_field and "scripts/" in script_field:
            cmd = script_field
        else:
            shell = rule_string(block, "shell") or ""
            for line in shell.splitlines():
                if "scripts/" in line:
                    cmd = line.strip()
                    break
        if cmd:
            commands[name] = cmd

    # Triple-quoted shell rules must be parsed, not silently skipped.
    for rule_key, prefix in (("mixscape", "Rscript scripts/mixscape.R"),
                             ("lda", "Rscript scripts/lda.R")):
        blk = next((b for b in blocks if rule_name(b) == rule_key), "")
        shell_val = rule_string(blk, "shell") or ""
        check(shell_val.startswith(prefix),
              "triple-quoted shell for %s not parsed (got %r)" % (rule_key, shell_val[:40]))

    r_contracts = {}
    for name, cmd in commands.items():
        toks = shlex.split(cmd)
        sidx = next((i for i, t in enumerate(toks) if t.startswith("scripts/")), None)
        if sidx is None:
            check(False, "rule %s command has no scripts/ path: %r" % (name, cmd[:80]))
            continue
        script = toks[sidx]
        nargs = len(toks) - sidx - 1
        if script.endswith(".R"):
            rsrc = text_if_exists(script)
            check(rsrc is not None, "rule %s references missing script %s" % (name, script))
            if rsrc is None:
                continue
            r_contracts[name] = (script, nargs, rsrc)
            for err in r_script_arg_errors(script, nargs, rsrc):
                check(False, "%s: %s" % (name, err))
        elif script.endswith("export_config.py"):
            ssrc = text_if_exists(script)
            check(ssrc is not None, "rule %s references missing script %s" % (name, script))
            check(nargs == len(tuple_names) + 1,
                  "config_export passes %d args to export_config.py (expected %d)"
                  % (nargs, len(tuple_names) + 1))

    for name in ("mixscape", "lda", "visualize", "visualize_antibody"):
        check(name in r_contracts,
              "R positional-argument contract did not cover rule %s (parsed %r)"
              % (name, sorted(r_contracts)))
    if "mixscape" in r_contracts:
        check(r_contracts["mixscape"][1] == 18,
              "mixscape command should pass 18 args, got %d" % r_contracts["mixscape"][1])
    if "lda" in r_contracts:
        check(r_contracts["lda"][1] == 7,
              "lda command should pass 7 args, got %d" % r_contracts["lda"][1])
    if "visualize" in r_contracts:
        check(r_contracts["visualize"][1] == 7,
              "visualize command should pass 7 args, got %d" % r_contracts["visualize"][1])
    if "visualize_antibody" in r_contracts:
        check(r_contracts["visualize_antibody"][1] == 4,
              "visualize_antibody command should pass 4 args, got %d"
              % r_contracts["visualize_antibody"][1])

    # Self-test: the reviewed contract mutations must be rejected.
    for name, old, new in (("mixscape", "args[18]", "args[19]"),
                           ("lda", "args[7]", "args[8]"),
                           ("visualize_antibody", "args[4]", "args[5]")):
        if name not in r_contracts:
            continue
        script, nargs, rsrc = r_contracts[name]
        mutated = rsrc.replace(old, new)
        check(mutated != rsrc,
              "mutation self-test anchor %s not found in %s" % (old, script))
        check(bool(r_script_arg_errors(script, nargs, mutated)),
              "mutation self-test failed: %s %s -> %s still passes" % (script, old, new))

    # ---- fixture truth -------------------------------------------------
    with open(str(ROOT / "test/fixtures/annotation.csv"), newline="") as fh:
        rows = list(csv.DictReader(fh))
    sample_groups = re.search(r"\[\[sample_groups\]\][\s\S]*?\bsamples\s*=\s*\[([^\]]+)\]", src)
    group_samples = ast.literal_eval("[" + sample_groups.group(1) + "]") if sample_groups else []
    annotation_samples = [r.get("name") for r in rows]
    check(annotation_samples == ["S1", "S2"], "annotation sample list drifted: %r" % annotation_samples)
    check(annotation_samples == group_samples,
          "annotation samples %r != sample_groups samples %r" % (annotation_samples, group_samples))
    for row in rows:
        s = row.get("name")
        expected_path = "%s/%s.rds" % (config["data_dir"], s)
        check(row.get("data") == expected_path,
              "annotation data path for %s is %r, expected %r" % (s, row.get("data"), expected_path))
        check((ROOT / expected_path).is_file(), "fixture missing: %s" % expected_path)

    gen = text("test/fixtures/make_fixtures.R")
    for pat in (r"n_genes <- 60", r"n_cells <- 100", r"set\.seed\(seed\)",
                r'make_fixture\("S1", outdir, 42\)',
                r'make_fixture\("S2", outdir, 43\)',
                r"marker_genes <- 3:22",
                r"gene_means\[marker_genes\] <- 1\.5",
                r"lambda = 300",
                r"SCTransform", r"gRNAcall", r"KOcall", r"NonTargeting", r"STAT1"):
        check(re.search(pat, gen) is not None,
              "make_fixtures.R no longer documents fixture invariant: %s" % pat)

    fixture_bytes = {}
    for sample in annotation_samples:
        path = ROOT / "test/fixtures/data" / (sample + ".rds")
        raw = path.read_bytes()
        fixture_bytes[sample] = raw
        check(raw[:2] == b"\x1f\x8b", "%s is not gzip-compressed RDS" % path.name)
        try:
            data = gzip.decompress(raw)
        except Exception as exc:
            check(False, "%s does not decompress: %s" % (path.name, exc))
            continue
        check(data[:2] == b"X\n", "%s is not an XDR RDS stream" % path.name)
        check(len(data) > 100000, "%s unexpectedly small (%d bytes)" % (path.name, len(data)))
        for i in range(1, 101):
            tok = ("%s_CELL%02d" % (sample, i)).encode()
            check(tok in data, "%s missing cell token %s" % (path.name, tok.decode()))
        check(("%s_CELL101" % sample).encode() not in data,
              "%s contains unexpected cell %s_CELL101 (fixture n_cells claim)" % (path.name, sample))
        for g in range(1, 61):
            tok = ("GENE%02d" % g).encode()
            check(tok in data, "%s missing gene token %s" % (path.name, tok.decode()))
        check(b"GENE61" not in data,
              "%s contains unexpected GENE61 (fixture n_genes claim)" % path.name)
        for tok in (b"gRNAcall", b"KOcall", b"NonTargeting", b"STAT1-1", b"STAT1-2",
                    b"STAT1-3", b"SCT"):
            check(tok in data, "%s missing metadata/assay token %s" % (path.name, tok.decode()))
        other = "S2" if sample == "S1" else "S1"
        check(("%s_CELL01" % other).encode() not in data,
              "%s contains cells from the other sample" % path.name)
    check(fixture_bytes.get("S1") != fixture_bytes.get("S2"),
          "S1.rds and S2.rds are identical")

    # ---- README / docs claims -----------------------------------------
    check("8 rules" in readme, "README no longer states the 8-rule port DAG")
    check("7 rules" in readme, "README no longer states the upstream 7-rule DAG")
    check("visualize_antibody" in readme,
          "README no longer documents the gated visualize_antibody rule")
    check("not a declared rule output" not in readme,
          "README still says the antibody output is undeclared")
    check('default `"SCT"`' in readme, "README no longer documents default assay SCT")
    check(config["assay"] == "SCT", "config assay is not SCT")
    check('upstream default `"AB"`' in readme,
          "README no longer documents the upstream antibody_capture=AB default")
    check(config["antibody_capture"] == "", "port antibody_capture default must stay disabled (empty)")
    ref_cfg = text("config/config.yaml")
    check(re.search(r'(?m)^Antibody_Capture:\s*"AB"\s*$', ref_cfg) is not None,
          "reference config/config.yaml upstream Antibody_Capture default is not AB")
    check("check_static.py" in readme, "README Test section does not mention check_static.py")
    for required_doc in ("test_rendered_branches.py", "shell_harness.py",
                         "test_cleanup.R", "test_mixscape_fixture.R",
                         "82 scenarios", "568 assertions",
                         "39 mutation probes", "PyYAML"):
        check(required_doc in readme,
              "README Test section does not document %s" % required_doc)
    for err in usability_doc_errors(readme, config, env_pins):
        check(False, err)

    # Code anchors for the usability claims above, so the docs cannot drift
    # silently from the scripts that produce these outputs.
    utils_src = text("scripts/utils.R")
    check(re.search(
        r'stats\s*<-\s*paste0\("cells: ",\s*ncol\(seurat_obj\),\s*"\\nfeatures: ",\s*nrow\(seurat_obj\)\)',
        utils_src) is not None,
        "utils.R *_stats.txt format changed (README documents cells:/features: dimensions)")
    mix_doc_src = text("scripts/mixscape.R")
    check(re.search(r"stat_table\s*<-\s*table\(", mix_doc_src) is not None and
          re.search(r"fwrite\(as\.data\.frame\(stat_table\),\s*file\s*=\s*file\.path\(mixscape_stats_path\)",
                    mix_doc_src) is not None,
          "mixscape.R no longer exports raw count table to mixscape_stats.csv")
    check(re.search(r"prop\.table\(stat_table,\s*2\)", mix_doc_src) is not None,
          "mixscape.R stats plot no longer uses prop.table for percentages")
    lda_doc_src = text("scripts/lda.R")
    check(re.search(r"if \(lda_dims >= 3\)\s*\{[^}]*RunUMAP", lda_doc_src, re.S) is not None,
          "lda.R no longer gates RunUMAP on lda_dims >= 3")
    check(re.search(r"if \(lda_dims == 1\)", lda_doc_src) is not None and
          re.search(r"geom_violin\(", lda_doc_src) is not None,
          "lda.R 1-D LDA class violin branch missing")
    check(re.search(r"fwrite\(as\.data\.frame\(lda_data\),\s*file\s*=\s*file\.path\(lda_data_path\)",
                    lda_doc_src) is not None,
          "lda.R no longer writes LDA coordinates to LDA_data.csv")
    check(re.search(r'save_seurat_object\(seurat_obj\s*=\s*sub,\s*result_dir\s*=\s*dirname\(lda_object_path\),\s*prefix\s*=\s*"FILTERED_"\)',
                    lda_doc_src, re.S) is not None,
          "lda.R FILTERED_ metadata export contract changed")

    # Self-test: legacy README claims from the reviewed PR must be rejected.
    legacy_mutations = [
        ("verbatim copy of {config.annotation} (default test/fixtures/annotation.csv; provenance)",
         "copy of config/annotation.csv (documentation/provenance)"),
        ("annotation=/path/to/annotation.csv", "annotation=config/annotation.csv"),
        ("per-guide classification cell counts by class (rows = gRNA)",
         "per-guide classification proportions"),
        ("object dimensions (cells: and features: counts)", "Mixscape class statistics"),
        ("per-cell metadata columns only (no LDA/UMAP coordinates)",
         "per-cell metadata with LDA/UMAP coordinates"),
        ("LDA projection (LDA-UMAP when >=3 LDA dims; LDA 1-score class violin for single-perturbation samples)",
         "LDA UMAP projection"),
        ("same core tools and pinned versions", "same tools and pinned versions"),
        ("r-matrix=1.6_1.1", "r-matrix=1.6_5 (same as port)"),
        ("PrepLDA produced no perturbation projections: no perturbation had >= "
         "N significant DE genes at logfc.threshold=...",
         "lack of sufficient DE genes"),
        ("reductions: inherited pca plus lda; ldaumap only when >=3 LDA dims",
         "reductions: lda; ldaumap only when >=3 LDA dims"),
    ]
    for accurate, legacy in legacy_mutations:
        check(accurate in readme,
              "README doc-guard mutation anchor missing: %r" % accurate)
        mutated = readme.replace(accurate, legacy)
        check(bool(usability_doc_errors(mutated, config, env_pins)),
              "README doc guard failed to reject legacy claim %r" % legacy)

    # ---- fail-closed / declared-output handling -----------------------
    for pat in (r"\|\|\s*true", r"\btouch\s", r";\s*exit\s+0"):
        check(re.search(pat, src) is None,
              "main.oxoflow contains a masked/fail-open pattern %r" % pat)
    for rel in ("scripts/mixscape.R", "scripts/lda.R", "scripts/visualize.R",
                "scripts/visualize_antibody.R"):
        s = text_if_exists(rel)
        check(s is not None, "%s missing" % rel)
        if s is None:
            continue
        check(re.search(r"\btouch\s|\|\|\s*true", s) is None,
              "%s contains a masked/touch pattern" % rel)
        for err in r_script_fail_closed_errors(rel, s):
            check(False, err)
        anchors = {
            "scripts/mixscape.R": ["assert_inputs_outside_outputs(",
                                   "validate_output_files(",
                                   "validate_output_directories("],
            "scripts/lda.R": ["assert_inputs_outside_outputs(",
                              "validate_output_files(",
                              "assert_nonempty_matrix("],
            "scripts/visualize.R": ["assert_inputs_outside_outputs(",
                                    "validate_output_directories("],
            "scripts/visualize_antibody.R": ["assert_inputs_outside_outputs(",
                                             "validate_output_directories("],
        }[rel]
        for anchor in anchors:
            check(anchor in s,
                  "%s static mutation anchor missing: %s" % (rel, anchor))
            check(bool(r_script_fail_closed_errors(rel, s.replace(anchor, "NOOP_"))),
                  "%s static guard failed to reject removal of %r" % (rel, anchor))
    for helper in ("canonical_rule_path <- function",
                   "assert_parent_not_symlink <- function",
                   "assert_inputs_outside_outputs <- function",
                   "validate_output_files <- function",
                   "validate_output_directories <- function",
                   "assert_nonempty_matrix <- function",
                   "is_symlink_path <- function",
                   "allow_empty = FALSE",
                   "symlink loop or more than 40 hops",
                   "symlinked parent directory",
                   "symlinked plots directory"):
        check(helper in utils_src,
              "scripts/utils.R missing hardened helper %s" % helper)

    lda_block = next((b for b in blocks if rule_name(b) == "lda"), "")
    lda_outputs = rule_outputs(lda_block)
    lda_src = text("scripts/lda.R")
    expected_lda_outputs = [
        "{config.result_path}/mixscape_seurat/{sample}/FILTERED_object.rds",
        "{config.result_path}/mixscape_seurat/{sample}/FILTERED_metadata.csv",
        "{config.result_path}/mixscape_seurat/{sample}/FILTERED_stats.txt",
        "{config.result_path}/mixscape_seurat/{sample}/LDA_data.csv",
        "{config.result_path}/mixscape_seurat/{sample}/FILTERED_{config.assay}_data.csv",
        "{config.result_path}/mixscape_seurat/{sample}/FILTERED_PRTB_data.csv",
        "{config.result_path}/mixscape_seurat/{sample}/plots/LDA_UMAP.png",
    ]
    check(lda_outputs == expected_lda_outputs,
          "lda declared outputs changed (expected 7 incl FILTERED_stats.txt): %r"
          % (lda_outputs,))
    for out in lda_outputs:
        base = out.rsplit("/", 1)[-1]
        if "{config.assay}" in base:
            check('paste0("FILTERED_", assay, "_data.csv")' in lda_src,
                  "lda.R does not write declared dynamic output %s" % base)
        elif base == "LDA_UMAP.png":
            check('"LDA_UMAP.png"' in lda_src and '"plots"' in lda_src,
                  "lda.R does not write declared output %s" % base)
        else:
            check('"%s"' % base in lda_src,
                  "lda.R does not write declared output %s" % base)
    check(re.search(r'prefix\s*=\s*"FILTERED_"', lda_src) is not None,
          "lda.R missing save_seurat_object prefix FILTERED_")
    check(re.search(r'assert_safe_output_path\(', lda_src) is not None and
          re.search(r'clear_output_files\(', lda_src) is not None,
          "lda.R should use safe output path/cleanup helpers")
    for needle, label in (
            ("stale_assay_outputs <- list.files(", "assay-variant listing"),
            ('pattern = "^FILTERED_.*_data\\\\.csv$"', "assay-variant pattern"),
            ("clear_outputs <- unique(c(stale_outputs, stale_assay_outputs))",
             "assay-variant clear set"),
            ("clear_output_files(clear_outputs,", "assay-variant clearing")):
        check(needle in lda_src, "lda.R missing stale assay switch guard: %s" % label)
    check(lda_src.find("clear_output_files(clear_outputs") <
          lda_src.find("readRDS("),
          "lda.R must clear all stale assay variants before reading input")
    for err in lda_fail_closed_errors(lda_src):
        check(False, err)
    # Self-test: the previously reviewed fail-open pattern must be rejected.
    fail_open = lda_src + (
        '\nempty_lda_outputs <- function() {'
        ' saveRDS(list(), FILTERED_object.rds);'
        ' quit(save = "no", status = 0) }\n'
    )
    check(bool(lda_fail_closed_errors(fail_open)),
          "fail-closed mutation self-test failed to reject empty/exit-0 pattern")

    # ---- Mixscape / visualize outputs and stale-output cleanup --------
    mix_block = next((b for b in blocks if rule_name(b) == "mixscape"), "")
    mix_outputs = rule_outputs(mix_block)
    mix_src = text("scripts/mixscape.R")
    expected_mix_outputs = [
        "{config.result_path}/mixscape_seurat/{sample}/ALL_object.rds",
        "{config.result_path}/mixscape_seurat/{sample}/ALL_metadata.csv",
        "{config.result_path}/mixscape_seurat/{sample}/ALL_stats.txt",
        "{config.result_path}/mixscape_seurat/{sample}/ALL_PRTB_data.csv",
        "{config.result_path}/mixscape_seurat/{sample}/mixscape_stats.csv",
        "{config.result_path}/mixscape_seurat/{sample}/plots/stats",
    ]
    check(mix_outputs == expected_mix_outputs,
          "mixscape declared outputs changed: %r" % (mix_outputs,))
    for pat in (r'length\(args\)\s*!=\s*18', r'clear_output_files\(',
                r'clear_output_directory\(', r'ensure_output_directory\(',
                r'prefix\s*=\s*"ALL_"',
                r'"ALL_metadata\.csv"', r'"ALL_stats\.txt"',
                r'"ALL_PRTB_data\.csv"', r'"mixscape_stats\.csv"',
                r'"stats"'):
        check(re.search(pat, mix_src) is not None,
              "mixscape.R missing required output/cleanup pattern: %s" % pat)
    check(mix_src.find("clear_output_files(") < mix_src.find("readRDS(") and
          mix_src.find("clear_output_directory(") < mix_src.find("readRDS("),
          "mixscape.R must clear stale outputs before reading input/computing")

    vis_block = next((b for b in blocks if rule_name(b) == "visualize"), "")
    vis_outputs = rule_outputs(vis_block)
    vis_src = text("scripts/visualize.R")
    expected_vis_outputs = [
        "{config.result_path}/mixscape_seurat/{sample}/plots/PerturbScore",
        "{config.result_path}/mixscape_seurat/{sample}/plots/PosteriorProbability",
    ]
    check(vis_outputs == expected_vis_outputs,
          "visualize declared outputs changed: %r" % (vis_outputs,))
    for pat in (r'length\(args\)\s*!=\s*7', r'clear_output_directory\(',
                r'ensure_output_directory\(',
                r'remove_stale_antibody_plot_dirs\(',
                r'PlotPerturbScore\(',
                r'PlotPerturbScore\([\s\S]{0,800}?ggsave_new\('):
        check(re.search(pat, vis_src) is not None,
              "visualize.R missing required cleanup/plot pattern: %s" % pat)
    check(vis_src.find("clear_output_directory(") < vis_src.find("readRDS("),
          "visualize.R must clear stale plot dirs before reading input/computing")
    check("GetAssayData(" not in vis_src,
          "visualize.R still contains the optional antibody expression block")

    ab_block = next((b for b in blocks if rule_name(b) == "visualize_antibody"), "")
    ab_when = rule_when(ab_block)
    check(ab_when is not None and "config.antibody_capture" in ab_when and "!=" in ab_when,
          "visualize_antibody must be gated on config.antibody_capture: %r" % ab_when)
    ab_outputs = rule_outputs(ab_block)
    check(ab_outputs == [
        "{config.result_path}/mixscape_seurat/{sample}/plots/{config.antibody_capture}_expression"
    ], "visualize_antibody output is not the declared capture-specific dir: %r" % ab_outputs)
    ab_src = text("scripts/visualize_antibody.R")
    for pat in (r'length\(args\)\s*!=\s*4', r'clear_output_directory\(',
                r'ensure_output_directory\(',
                r'remove_stale_antibody_plot_dirs\(',
                r'GetAssayData\(', r'"mixscape_class\.global"', r'not present'):
        check(re.search(pat, ab_src) is not None,
              "visualize_antibody.R missing required pattern: %s" % pat)
    check(ab_src.find("clear_output_directory(") < ab_src.find("readRDS("),
          "visualize_antibody.R must clear stale plots before reading input/computing")

    # ---- real Mixscape/LDA/visualize fixture integration test ----------
    rtest_path = ROOT / "test/test_mixscape_fixture.R"
    cleanup_test_path = ROOT / "test/test_cleanup.R"
    check(rtest_path.is_file(),
          "real Mixscape/LDA/visualize fixture integration test missing")
    check(cleanup_test_path.is_file(), "test/test_cleanup.R missing")
    if rtest_path.is_file():
        rtest = rtest_path.read_text(encoding="utf-8")
        for pat in (r"scripts/mixscape\.R", r"scripts/lda\.R",
                    r"scripts/visualize\.R", r"scripts/visualize_antibody\.R",
                    r"FILTERED_object\.rds", r"FILTERED_stats\.txt",
                    r"ALL_stats\.txt should contain only cells:/features: dimension lines",
                    r"FILTERED_stats\.txt should contain only cells:/features: dimension lines",
                    r"mixscape_stats\.csv must contain raw cell counts",
                    r"FILTERED_metadata\.csv columns differ from Seurat metadata",
                    r"unexpectedly contains LDA/UMAP coordinates",
                    r"should not have an ldaumap reduction",
                    r"LDA_data\.csv columns are not the LDA coordinates",
                    r"expect_success = FALSE", r"seed_stale_lda_outputs",
                    r"ncol\(filtered\) == 100L", r"Reductions\(filtered\)",
                    r"expected_guide_counts", r"STAT1\.png",
                    r"STAT1 NP", r"RunMixscape",
                    r"non-empty STAT1 perturbation plot",
                    r"STAT2_batch", r"non-empty STAT2 perturbation plots",
                    r"AB_expression", r"remove stale",
                    r"PosteriorProbability",
                    r"expected 18 positional arguments",
                    r"expected 7 positional arguments",
                    r"expected 4 positional arguments",
                    r"must be non-empty", r"without path separators",
                    r"refusing to clear outputs", r"lies inside input directory",
                    r"no non-targeting cells", r"logfc\.threshold=100",
                    r"Normalizing data", r"Scaling data",
                    r"VariableFeatures", r"lda_npcs=30",
                    r'fine_mode = "TRUE"', r'grna_split_symbol = "_"',
                    r"FILTERED_RNA_data\.csv", r"ldaumap",
                    r"3-D LDA", r"2-D LDA", r"single-cell group skip",
                    r"STAT1_donor", r"pre-normalized antibody",
                    r"cps_split_by_col = \"batch\"",
                    r"lda assay-switch stale cleanup OK",
                    r"assay switch left stale FILTERED_SCT_data\.csv",
                    r"FILTERED_SCT_data\.csv.*FILTERED_RNA_data\.csv",
                    r"setequal\(list\.files\(switch_dir"):
            check(re.search(pat, rtest) is not None,
                  "test/test_mixscape_fixture.R missing assertion: %s" % pat)
    cleanup_test = cleanup_test_path.read_text(encoding="utf-8")
    for pat in (r"assert_inputs_outside_outputs",
                r"validate_output_files", r"validate_output_directories",
                r"assert_nonempty_matrix", r"canonical_rule_path",
                r"is_symlink_path", r"refusing to write through symlinked",
                r"allow_empty = TRUE", r"validate_output_directories\(valid_dir",
                r"symlink loop or more than 40 hops",
                r"symlinked parent directory",
                r"symlinked plots directory",
                r"assert_parent_not_symlink"):
        check(re.search(pat, cleanup_test) is not None,
              "test/test_cleanup.R missing helper assertion: %s" % pat)
    rendered_test_path = ROOT / "test/test_rendered_branches.py"
    harness_path = ROOT / "test/shell_harness.py"
    check(rendered_test_path.is_file(), "test/test_rendered_branches.py missing")
    check(harness_path.is_file(), "test/shell_harness.py missing")
    rendered_test = rendered_test_path.read_text(encoding="utf-8")
    for pat in (r"expect_mutation", r"probe_annot_", r"env_export_mixscape",
                r"env_export_lda", r"config_export", r"visualize_antibody",
                r"STUB_RSCRIPT_MODE", r"STUB_CONDA_MODE", r"STUB_CP_MODE",
                r"publish race", r"late publish race",
                r"post-publish race temp cleanup", r"PYTHONPATH"):
        check(re.search(pat, rendered_test) is not None,
              "test_rendered_branches.py missing required pattern: %s" % pat)
    run_sh = text("test/run.sh")
    for pat in (r"test_mixscape_fixture\.R", r"test_cleanup\.R",
                r"test_rendered_branches\.py",
                r"user_annotation\.csv", r"project_name=recipe_probe",
                r"dry-run-own-data", r"dry-run-missing-annotation",
                r"annotation=config/annotation\.csv"):
        check(re.search(pat, run_sh) is not None,
              "test/run.sh missing required test pattern: %s" % pat)
    ci = text(".github/workflows/ci.yml")
    for pat in (r"mamba-org/setup-micromamba",
                r"environment-file:\s*envs/seurat_mixscape\.yaml",
                r"environment-name:\s*seurat-mixscape",
                r"actions/setup-python",
                r"pyyaml==6\.0\.1",
                r"shell:\s*bash -el \{0\}",
                r"\./test/run\.sh"):
        check(re.search(pat, ci) is not None,
              "CI workflow missing pinned Seurat env/test pattern: %s" % pat)
    check("written as empty results" not in readme,
          "README still claims LDA emits empty success results")

    return names


def run_output_checks(args):
    if args.dry_run_all:
        out = Path(args.dry_run_all).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 10,
              "default dry-run plan should have 10 instances (2 samples), got %r" % plan_count(out))
        for inst in ("mixscape_cohort_S1", "mixscape_cohort_S2",
                     "lda_cohort_S1", "lda_cohort_S2",
                     "visualize_cohort_S1", "visualize_cohort_S2",
                     "env_export_mixscape", "env_export_lda",
                     "config_export", "annot_export"):
            check(re.search(r"\b%s\b" % re.escape(inst), out) is not None,
                  "default dry-run missing rule instance %s" % inst)
        for tok in ("results/mixscape_seurat/S1/ALL_object.rds",
                    "results/mixscape_seurat/S1/ALL_stats.txt",
                    "results/mixscape_seurat/S2/FILTERED_stats.txt",
                    "results/mixscape_seurat/S2/FILTERED_SCT_data.csv",
                    "Rscript scripts/mixscape.R test/fixtures/data/S2.rds",
                    '"SCT"', '"NonTargeting"',
                    'input="test/fixtures/annotation.csv"',
                    'output="results/mixscape_seurat/configs/myCROPseq_annot.csv"',
                    'output="results/mixscape_seurat/envs/seurat_mixscape.yaml"',
                    'staged="$tmp/seurat_mixscape.yaml"',
                    ". scripts/guard_shell.sh", "trap cleanup EXIT",
                    "mx_publish_staged_file"):
            check(tok in out, "default dry-run missing expanded token %r" % tok)
        check(not re.search(r"visualize_antibody_cohort_S1\s+\[run:", out),
              "default dry-run unexpectedly runs gated visualize_antibody rule")
        check(re.search(
            r"visualize_antibody_cohort_S1\s+\[skip: when condition false\]",
            out) is not None,
            "default dry-run does not show visualize_antibody gated off")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in default dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_first:
        out = Path(args.dry_run_first).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 7,
              "--samples first:1 dry-run plan should have 7 instances, got %r" % plan_count(out))
        for inst in ("mixscape_cohort_S1", "lda_cohort_S1", "visualize_cohort_S1",
                     "env_export_mixscape", "env_export_lda", "config_export", "annot_export"):
            check(re.search(r"\b%s\b" % re.escape(inst), out) is not None,
                  "first:1 dry-run missing rule instance %s" % inst)
        check("mixscape_cohort_S2" not in out and "S2/ALL_object.rds" not in out,
              "--samples first:1 unexpectedly expanded S2 instances")
        check("Rscript scripts/mixscape.R test/fixtures/data/S1.rds results/mixscape_seurat/S1/ALL_object.rds \"SCT\"" in out,
              "first:1 dry-run missing expanded mixscape command")
        check('"KO" "10"' in out, "first:1 dry-run missing default lda_npcs=10 expansion")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in first:1 dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_override:
        out = Path(args.dry_run_override).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 7,
              "override dry-run plan should have 7 instances, got %r" % plan_count(out))
        for tok in ('results/mixscape_seurat/configs/probe_annot.csv',
                    'results/mixscape_seurat/configs/probe_config.yaml',
                    'output="results/mixscape_seurat/configs/probe_annot.csv"',
                    'output="results/mixscape_seurat/envs/seurat_lda.yaml"',
                    'Rscript scripts/mixscape.R test/fixtures/data/S1.rds results/mixscape_seurat/S1/ALL_object.rds "RNA"',
                    'Rscript scripts/lda.R results/mixscape_seurat/S1/ALL_object.rds "RNA" "KOcall" "NonTargeting" "KO" "0.1" "7"',
                    '"KO" "7"'):
            check(tok in out, "override dry-run missing expanded token %r" % tok)
        check('"SCT"' not in out and "myCROPseq" not in out,
              "override dry-run leaks default assay/project_name values")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in override dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_antibody:
        out = Path(args.dry_run_antibody).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 8,
              "antibody-enabled dry-run should have 8 run instances, got %r"
              % plan_count(out))
        for inst in ("mixscape_cohort_S1", "lda_cohort_S1",
                     "visualize_cohort_S1", "visualize_antibody_cohort_S1",
                     "env_export_mixscape", "env_export_lda",
                     "config_export", "annot_export"):
            check(re.search(r"\b%s\b" % re.escape(inst), out) is not None,
                  "antibody dry-run missing rule instance %s" % inst)
        check("visualize_antibody_cohort_S2" not in out,
              "antibody dry-run with first:1 expanded S2 gated rule")
        check("results/mixscape_seurat/S1/plots/AB_expression" in out,
              "antibody dry-run missing declared AB_expression output path")
        check(re.search(r"visualize_antibody_cohort_S1\s+\[run:", out) is not None,
              "antibody dry-run did not enable gated visualize_antibody rule")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in antibody dry-run: %r"
              % unresolved_placeholders(out))

    if args.dry_run_own_data:
        out = Path(args.dry_run_own_data).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 7,
              "own-data dry-run plan should have 7 instances, got %r" % plan_count(out))
        for inst in ("mixscape_cohort_S1", "lda_cohort_S1", "visualize_cohort_S1",
                     "env_export_mixscape", "env_export_lda", "config_export", "annot_export"):
            check(re.search(r"\b%s\b" % re.escape(inst), out) is not None,
                  "own-data dry-run missing rule instance %s" % inst)
        check("mixscape_cohort_S2" not in out and "S2/ALL_object.rds" not in out,
              "own-data dry-run (first:1) unexpectedly expanded S2 instances")
        check(re.search(
            r'input="[^"]*user_annotation\.csv"',
            out) is not None and
            'output="results/mixscape_seurat/configs/recipe_probe_annot.csv"' in out,
            "own-data dry-run did not reference the user-created annotation CSV "
            "as the annotation input/output")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in own-data dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_spaced_annotation:
        out = Path(args.dry_run_spaced_annotation).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 7,
              "spaced-annotation dry-run plan should have 7 instances, got %r" % plan_count(out))
        # The annot_export shell must quote both path assignments so
        # annotations under directories containing spaces survive rendering
        # and execution through the staged-copy helper.
        check(re.search(
            r'input="[^"]*spaced dir with spaces/my annot\.csv"',
            out) is not None and
            'output="results/mixscape_seurat/configs/spaced_probe_annot.csv"' in out,
            "spaced-annotation dry-run did not render quoted path assignments")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in spaced-annotation dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_missing_annotation:
        out = Path(args.dry_run_missing_annotation).read_text(encoding="utf-8", errors="replace")
        check(re.search(r"missing \d+ required source input", out) is not None and
              "config/annotation.csv" in out,
              "missing-annotation dry-run did not reject config/annotation.csv as a "
              "required source input")

    if args.debug:
        out = Path(args.debug).read_text(encoding="utf-8", errors="replace")
        for inst in ("mixscape_cohort_S1", "mixscape_cohort_S2",
                     "lda_cohort_S1", "lda_cohort_S2",
                     "visualize_cohort_S1", "visualize_cohort_S2",
                     "env_export_mixscape", "env_export_lda",
                     "config_export", "annot_export"):
            check(("Rule: %s" % inst) in out, "debug output missing rule %s" % inst)
        for tok in ('Shell (expanded): Rscript scripts/mixscape.R test/fixtures/data/S2.rds results/mixscape_seurat/S2/ALL_object.rds "SCT"',
                    'output="results/mixscape_seurat/envs/seurat_lda.yaml"',
                    'staged="$tmp/seurat_lda.yaml"',
                    'input="test/fixtures/annotation.csv"',
                    'output="results/mixscape_seurat/configs/myCROPseq_annot.csv"',
                    "results/mixscape_seurat/S2/FILTERED_SCT_data.csv"):
            check(tok in out, "debug output missing expanded token %r" % tok)
        check(not unresolved_placeholders(out),
              "unresolved placeholders in debug output: %r" % unresolved_placeholders(out))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run-all")
    parser.add_argument("--dry-run-first")
    parser.add_argument("--dry-run-override")
    parser.add_argument("--dry-run-antibody")
    parser.add_argument("--dry-run-own-data")
    parser.add_argument("--dry-run-spaced-annotation")
    parser.add_argument("--dry-run-missing-annotation")
    parser.add_argument("--debug")
    args = parser.parse_args()

    run_static_checks()
    run_output_checks(args)
    if ERRORS:
        print("FAILED: %d check(s) failed" % len(ERRORS))
        return 1
    print("static checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
