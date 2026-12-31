#!/usr/bin/env python3
"""Port of the upstream `config_export` rule (epigen/mixscape_seurat
v2.0.3). The upstream rule is a Snakemake `run:` block that serializes the
runtime config dict as YAML (yaml.dump(config)). oxo-flow renders each
runtime config value into this script's command line, so the exported file
reflects the exact configuration used for the run.

The port fails closed: it validates the argument count and output path,
clears a stale declared output shape-safely before recomputing, serializes and
round-trip-validates the YAML in a private scratch directory under TMPDIR, and
publishes atomically into the declared path (a temporary file in the
destination directory followed by os.replace, so a directory-shaped stale
output can never nest the new file and a failure leaves no partial output).

Usage: export_config.py <22 config values in upstream order> <output yaml>
"""
import os
import shutil
import sys
import tempfile

import yaml

EXPECTED_CONFIG_ARGS = 22
EXPECTED_TOTAL_ARGS = EXPECTED_CONFIG_ARGS + 1


def fail(message):
    sys.stderr.write("export_config.py: error: %s\n" % message)
    sys.exit(1)


def canonical_path(path):
    return os.path.realpath(os.path.abspath(path))


def assert_safe_output_path(path, label="output path"):
    if not isinstance(path, str) or not path or "\n" in path or "\r" in path:
        fail("%s must be a single non-empty path" % label)
    resolved = canonical_path(path)
    forbidden = {
        canonical_path("/"),
        canonical_path(os.path.expanduser("~")),
        canonical_path(os.getcwd()),
    }
    if path in (".", "..", "~") or resolved in forbidden:
        fail("refusing to write unsafe %s '%s'" % (label, path))
    return resolved


def clear_stale_output(path, label="config output"):
    """Remove only the declared output path, shape-safely.

    A symlink is unlinked without following it, a regular file is removed, and
    a directory where the declared file output belongs fails closed.
    """
    if os.path.islink(path):
        os.unlink(path)
    elif os.path.isdir(path):
        fail("declared %s '%s' is a directory where a file is expected; "
             "refusing to clear it" % (label, path))
    elif os.path.exists(path):
        os.unlink(path)
    if os.path.lexists(path):
        fail("could not remove stale declared %s '%s'" % (label, path))


def main():
    args = sys.argv[1:]
    if len(args) != EXPECTED_TOTAL_ARGS:
        fail("expected %d positional arguments (%d config values + output path); got %d"
             % (EXPECTED_TOTAL_ARGS, EXPECTED_CONFIG_ARGS, len(args)))
    out_path = args[-1]
    (
        mem, threads, annotation, result_path, project_name,
        grna_split_symbol, assay, variable_features_only,
        grna_col, gene_col, nt_term, n_neighbors, ndims, cps_split_by_col,
        fine_mode, lfc_th, mixscape_split_by_col, min_de_genes, min_cells,
        prtb_type, lda_npcs, antibody_capture,
    ) = args[:-1]

    assert_safe_output_path(out_path, "config output path")
    clear_stale_output(out_path, "config output")

    # Same structure as the upstream config/config.yaml
    config = {
        "mem": mem,
        "threads": threads,
        "annotation": annotation,
        "result_path": result_path,
        "project_name": project_name,
        "grna_split_symbol": grna_split_symbol,
        "assay": assay,
        "variable_features_only": variable_features_only,
        "CalcPerturbSig": {
            "grna_col": grna_col,
            "gene_col": gene_col,
            "nt_term": nt_term,
            "n_neighbors": n_neighbors,
            "ndims": ndims,
            "split_by_col": cps_split_by_col,
        },
        "RunMixscape": {
            "mixscape_fine_mode": fine_mode,
            "lfc_th": lfc_th,
            "split_by_col": mixscape_split_by_col,
            "min_de_genes": min_de_genes,
            "min_cells": min_cells,
            "prtb_type": prtb_type,
        },
        "MixscapeLDA": {
            "npcs": lda_npcs,
        },
        "Antibody_Capture": antibody_capture,
    }

    text = yaml.dump(config)
    if not isinstance(text, str) or not text.strip():
        fail("yaml.dump produced an empty configuration output")
    try:
        parsed = yaml.safe_load(text)
    except Exception as exc:  # fail closed on corrupt serialization
        fail("yaml.dump produced unparseable YAML: %s" % exc)
    if parsed != config:
        fail("serialized configuration does not round-trip to the runtime config")

    parent = os.path.dirname(os.path.abspath(out_path))
    if not os.path.isdir(parent):
        fail("declared config output parent directory does not exist: '%s'" % parent)

    staging_root = os.environ.get("TMPDIR") or "/tmp"
    try:
        tmp_dir = tempfile.mkdtemp(prefix="mixscape-config-export.", dir=staging_root)
    except Exception as exc:
        fail("could not create scratch directory under TMPDIR '%s': %s"
             % (staging_root, exc))

    published = None
    try:
        staged = os.path.join(tmp_dir, "config.yaml")
        with open(staged, "w") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        if not os.path.isfile(staged) or os.path.getsize(staged) == 0:
            fail("staged configuration output is missing or empty")

        base = os.path.basename(out_path)
        fd, published = tempfile.mkstemp(prefix=".%s.publish." % base, dir=parent)
        with os.fdopen(fd, "w") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(published, 0o644)
        if os.path.islink(out_path) or os.path.isdir(out_path):
            fail("declared config output '%s' became a non-regular path before publish"
                 % out_path)
        os.replace(published, out_path)
        published = None
        if (os.path.islink(out_path) or not os.path.isfile(out_path)
                or os.path.getsize(out_path) == 0):
            fail("published configuration output is missing or empty: '%s'" % out_path)
    finally:
        if published is not None:
            try:
                os.unlink(published)
            except OSError as exc:
                sys.stderr.write(
                    "export_config.py: warning: could not remove staged publish file '%s': %s\n"
                    % (published, exc))
        try:
            shutil.rmtree(tmp_dir)
        except OSError as exc:
            sys.stderr.write(
                "export_config.py: warning: could not remove scratch directory '%s': %s\n"
                % (tmp_dir, exc))


if __name__ == "__main__":
    main()
