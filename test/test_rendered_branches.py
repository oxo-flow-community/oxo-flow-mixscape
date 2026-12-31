#!/usr/bin/env python3
"""Executed branch tests that render and run the production rule commands.

Every scenario renders the rule declaration from main.oxoflow exactly as the
engine does (placeholder substitution plus interpreter selection), stages it
in a throwaway copy of the repository, and executes the resulting bash command
against deterministic boundary stubs for Rscript, conda, and cp (or the real
scripts/export_config.py for config_export). This exercises the production
shells, helper functions, failure propagation, stale-output clearing, scratch
cleanup, guarded atomic publication, and mutation probes for each rule and
sample instance without requiring Seurat or conda on the test host.

Run directly (python3 test/test_rendered_branches.py) or through test/run.sh.
"""
import json
import os
import shutil
import stat
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from shell_harness import RuleHarness  # noqa: E402

CHECKS = 0
CASES = 0
MUTATIONS = 0
MUTATION_LABELS = []
SKIPPED = []


class SkipTest(Exception):
    pass


def check(cond, message):
    global CHECKS
    CHECKS += 1
    if not cond:
        raise AssertionError(message)


def read_text(path):
    with open(path, "r") as handle:
        return handle.read()


def write_text(path, text):
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent)
    with open(path, "w") as handle:
        handle.write(text)


def file_replace(rel, old, new, count=1):
    def mutate(workdir):
        path = os.path.join(workdir, rel)
        content = read_text(path)
        check(old in content,
              "mutation anchor missing in %s: %r" % (rel, old[:80]))
        write_text(path, content.replace(old, new, count))
        return {rel: content}
    mutate.is_workdir = True
    return mutate


def cmd_replace(old, new, count=1):
    def mutate(command):
        check(old in command,
              "command mutation anchor missing: %r" % old[:80])
        return command.replace(old, new, count)
    mutate.is_command = True
    return mutate


def cmd_remove_line(substring):
    def mutate(command):
        lines = command.splitlines()
        check(any(substring in line for line in lines),
              "command line to remove not found: %r" % substring)
        return "\n".join(line for line in lines if substring not in line)
    mutate.is_command = True
    return mutate


def run_case(name, probe):
    global CASES
    CASES += 1
    h = RuleHarness()
    try:
        try:
            probe(h, None)
        except SkipTest as exc:
            SKIPPED.append("%s: %s" % (name, exc))
            sys.stdout.write("SKIP %s: %s\n" % (name, exc))
            sys.stdout.flush()
            return
    finally:
        h.close()
    sys.stdout.write("ok   %s\n" % name)
    sys.stdout.flush()


def expect_mutation(name, mutate, probe):
    global MUTATIONS
    h = RuleHarness()
    saved = {}
    try:
        if getattr(mutate, "is_workdir", False):
            saved = mutate(h.workdir)
            arg = None
        else:
            arg = mutate
        try:
            probe(h, arg)
        except AssertionError as exc:
            MUTATIONS += 1
            MUTATION_LABELS.append(name)
            sys.stdout.write("ok   mutation [%s]: %s\n"
                             % (name, str(exc).splitlines()[0][:140]))
            return
        raise AssertionError("mutation was NOT caught: %s" % name)
    finally:
        for rel, original in saved.items():
            if original is not None:
                write_text(os.path.join(h.workdir, rel), original)
        h.close()


def shell(h, body, env=None):
    command = "set -euo pipefail\n. scripts/guard_shell.sh\n" + body
    return h.run_command(command, extra_env=env)


# ---------------------------------------------------------------------------
# guard_shell.sh helper tests
# ---------------------------------------------------------------------------
def probe_helper_safe_path(h, mutate=None):
    r = shell(h, "mkdir -p safe\nmx_assert_safe_output safe/out.yaml label\n"
                 "mx_assert_safe_output safe/dir label\n", None)
    check(r.returncode == 0, "safe path rejected: %s" % r.output)
    for bad in ("/", ".", "..", ""):
        if bad == "":
            r = shell(h, 'mx_assert_safe_output "" label\n')
        else:
            r = shell(h, 'mx_assert_safe_output "%s" label\n' % bad)
        check(r.returncode != 0, "unsafe path %r accepted" % bad)
        check("refusing to write unsafe" in r.output or "must be non-empty" in r.output,
              "unsafe path %r wrong error: %s" % (bad, r.output))
    r = shell(h, 'mx_assert_safe_output missing/out.yaml label\n')
    check(r.returncode != 0 and "parent directory does not exist" in r.output,
          "missing parent not rejected: %s" % r.output)
    # A three-hop file symlink chain that resolves to an existing valid path.
    write_text(h.path("target.txt"), "x")
    os.symlink("target.txt", h.path("s1"))
    os.symlink("s1", h.path("s2"))
    os.symlink("s2", h.path("s3"))
    r = shell(h, 'out=$(mx_canonical_path s3)\n'
                 'test "$out" = "%s/target.txt"\n' % os.path.realpath(h.workdir))
    check(r.returncode == 0, "symlink resolution failed: %s" % r.output)


def probe_helper_input_guard(h, mutate=None):
    write_text(h.path("out", "a.txt"), "data")
    write_text(h.path("data", "in.csv"), "data")
    os.makedirs(h.path("indir"))
    os.symlink(h.path("out", "a.txt"), h.path("link_to_out"))
    r = shell(h, 'mx_guard_input_inside_output data/in.csv out/b.csv\n')
    check(r.returncode == 0, "safe input/output rejected: %s" % r.output)
    for command in (
            'mx_guard_input_inside_output out/a.txt out/a.txt\n',
            'mx_guard_input_inside_output out/a.txt out\n',
            'mx_guard_input_inside_output link_to_out out/a.txt\n'):
        r = shell(h, command)
        check(r.returncode != 0, "input inside output accepted: %s" % command)
        check("refusing to clear outputs" in r.output,
              "wrong input guard error: %s" % r.output)
    r = shell(h, 'mx_guard_input_inside_output indir indir/out.txt\n')
    check(r.returncode != 0 and "lies inside input directory" in r.output,
          "output inside input dir not rejected: %s" % r.output)


def probe_helper_clear_shapes(h, mutate=None):
    write_text(h.path("stale.txt"), "stale")
    write_text(h.path("other.txt"), "keep")
    write_text(h.path("target.txt"), "target")
    os.symlink(h.path("target.txt"), h.path("link.txt"))
    os.symlink(h.path("does_not_exist"), h.path("dangling.txt"))
    r = shell(h, 'mx_clear_declared_file stale.txt label\n'
                 'mx_clear_declared_file link.txt label\n'
                 'mx_clear_declared_file dangling.txt label\n')
    check(r.returncode == 0, "regular/symlink clear failed: %s" % r.output)
    check(not os.path.lexists(h.path("stale.txt")), "stale file remains")
    check(not os.path.lexists(h.path("link.txt")), "symlink remains")
    check(not os.path.lexists(h.path("dangling.txt")), "dangling symlink remains")
    check(read_text(h.path("other.txt")) == "keep", "unrelated file modified")
    check(read_text(h.path("target.txt")) == "target", "symlink target modified")
    os.makedirs(h.path("adir"))
    write_text(h.path("adir", "keep.txt"), "keep")
    r = shell(h, 'mx_clear_declared_file adir label\n')
    check(r.returncode != 0 and "is a directory where a file is expected" in r.output,
          "directory-shaped output not rejected: %s" % r.output)
    check(read_text(h.path("adir", "keep.txt")) == "keep",
          "directory content modified")


def probe_helper_publish(h, mutate=None):
    write_text(h.path("stage.txt"), "staged-content")
    r = shell(h, 'mkdir -p dest\n'
                 'mx_publish_staged_file stage.txt dest/out.txt\n')
    check(r.returncode == 0, "publish failed: %s" % r.output)
    check(read_text(h.path("dest", "out.txt")) == "staged-content",
          "published content differs")
    check(not h.hidden_publish_entries(h.path("dest")),
          "hidden publish temp remains")
    check(stat.S_IMODE(os.stat(h.path("dest", "out.txt")).st_mode) == 0o644,
          "published mode is not 0644")
    # Symlink source refused.
    os.symlink(h.path("stage.txt"), h.path("stage-link.txt"))
    r = shell(h, 'mx_publish_staged_file stage-link.txt dest/link-out.txt\n')
    check(r.returncode != 0 and "staged output" in r.output,
          "symlink source accepted: %s" % r.output)
    # Destination directory refused.
    os.makedirs(h.path("dest", "outdir"))
    write_text(h.path("dest", "outdir", "marker"), "m")
    r = shell(h, 'mx_publish_staged_file stage.txt dest/outdir\n')
    check(r.returncode != 0 and "exists and is not a regular file" in r.output,
          "directory destination accepted: %s" % r.output)
    check(read_text(h.path("dest", "outdir", "marker")) == "m",
          "directory destination content changed")
    # Destination symlink refused.
    os.symlink(h.path("dest", "out.txt"), h.path("dest", "symlink-out.txt"))
    r = shell(h, 'mx_publish_staged_file stage.txt dest/symlink-out.txt\n')
    check(r.returncode != 0 and "exists and is not a regular file" in r.output,
          "symlink destination accepted: %s" % r.output)
    # Failed cp must remove the publish temporary.
    r = shell(h, 'mx_publish_staged_file stage.txt dest/fail-out.txt\n',
              {"STUB_CP_MODE": "fail_on", "STUB_CP_CALL": "1"})
    check(r.returncode != 0, "cp failure not propagated")
    check(not os.path.exists(h.path("dest", "fail-out.txt")),
          "failed publish left output")
    check(not h.hidden_publish_entries(h.path("dest")),
          "failed publish left hidden temp")
    # Destination becomes a directory between the pre-check and mv.
    r = shell(h, 'mx_publish_staged_file stage.txt dest/race-out.txt\n',
              {"STUB_CP_MODE": "race_dir_on", "STUB_CP_CALL": "1",
               "STUB_CP_RACE_DEST": h.path("dest", "race-out.txt")})
    check(r.returncode != 0 and "became a non-regular path" in r.output,
          "publish race not caught: %s" % r.output)
    entries = sorted(os.listdir(h.path("dest", "race-out.txt")))
    check(entries == ["raced_marker"], "publish nested file into raced dir: %r" % entries)
    check(not h.hidden_publish_entries(h.path("dest")),
          "race failure left hidden temp")
    # Destination directory is swapped after the pre-mv recheck: simulate the
    # final window by overriding mv so the staged temp is moved into a newly
    # created directory at the destination path. The post-publish check must
    # fail closed and clean the hidden temp from the raced directory.
    r = shell(h, 'mkdir -p dest\n'
                 'mv() {\n'
                 '    local src="$2" dst="$3"\n'
                 '    mkdir "$dst"\n'
                 '    command mv -f "$src" "$dst/"\n'
                 '}\n'
                 'mx_publish_staged_file stage.txt dest/race-late-out.txt\n')
    check(r.returncode != 0 and "missing or not a regular file" in r.output,
          "late publish race not caught: %s" % r.output)
    check(not h.hidden_publish_entries(h.path("dest")),
          "late race failure left hidden temp: %r" % h.hidden_publish_entries(h.path("dest")))
    check(not h.hidden_publish_entries(h.path("dest", "race-late-out.txt")),
          "late race left hidden temp inside raced dir")


def probe_helper_symlink_loop(h, mutate=None):
    os.symlink("b", h.path("a"))
    os.symlink("a", h.path("b"))
    r = shell(h, 'mx_canonical_path a\n')
    check(r.returncode != 0 and "symlink loop" in r.output,
          "symlink loop not rejected: %s" % r.output)


def test_shell_helpers():
    run_case("guard_shell: safe output paths and symlink canonicalization",
             probe_helper_safe_path)
    run_case("guard_shell: input-inside-output ownership guard",
             probe_helper_input_guard)
    run_case("guard_shell: shape-safe stale clearing",
             probe_helper_clear_shapes)
    run_case("guard_shell: guarded atomic publish",
             probe_helper_publish)
    run_case("guard_shell: symlink loop detection", probe_helper_symlink_loop)

    guard = "scripts/guard_shell.sh"
    expect_mutation(
        "guard_shell: root/cwd/home guard",
        file_replace(
            guard,
            '    if [ "$can" = "$cwd" ] || [ "$can" = "$root" ] || \\\n'
            '       { [ -n "$home" ] && [ "$can" = "$home" ]; }; then\n'
            '        echo "ERROR: refusing to write unsafe $label \'$p\'" >&2\n'
            '        return 1\n'
            '    fi\n',
            '    if false; then\n        return 1\n    fi\n'),
        probe_helper_safe_path)
    expect_mutation(
        "guard_shell: bounded symlink resolution",
        file_replace(guard, 'while [ -L "$p" ] && [ "$n" -lt 40 ]; do',
                     'while [ -L "$p" ] && [ "$n" -lt 2 ]; do'),
        probe_helper_safe_path)
    expect_mutation(
        "guard_shell: input equals/inside output",
        file_replace(guard, '"$out_can"|"$out_can"/*)',
                     '"__never__"|"__never__"/*)'),
        probe_helper_input_guard)
    expect_mutation(
        "guard_shell: output inside input directory",
        file_replace(guard, '"$input_can"|"$input_can"/*)',
                     '"__never__")'),
        probe_helper_input_guard)
    expect_mutation(
        "guard_shell: directory-shaped output refusal",
        file_replace(guard,
                     '    elif [ -d "$p" ]; then\n'
                     '        echo "ERROR: $label \'$p\' is a directory where a file is expected; refusing to clear it" >&2\n'
                     '        return 1\n',
                     '    elif [ -d "$p" ]; then\n'
                     '        echo "ERROR: $label \'$p\' is a directory where a file is expected; refusing to clear it" >&2\n'
                     '        return 0\n'),
        probe_helper_clear_shapes)
    expect_mutation(
        "guard_shell: publish source regular-file check",
        file_replace(guard, 'if [ ! -f "$src" ] || [ -L "$src" ]; then',
                     'if false; then'),
        probe_helper_publish)
    expect_mutation(
        "guard_shell: publish initial destination-shape guard",
        file_replace(guard,
                     'if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then',
                     'if false; then', 1),
        probe_helper_publish)
    expect_mutation(
        "guard_shell: publish pre-mv destination recheck",
        file_replace(guard,
                     'if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then',
                     'if false; then', 2),
        probe_helper_publish)
    expect_mutation(
        "guard_shell: failed-copy publish temp cleanup",
        file_replace(guard,
                     'if ! cp -f "$src" "$pub"; then\n        rm -f "$pub"\n',
                     'if ! cp -f "$src" "$pub"; then\n'),
        probe_helper_publish)
    expect_mutation(
        "guard_shell: post-publish race temp cleanup",
        file_replace(guard,
                     '            if [ -e "$nested_pub" ] || [ -L "$nested_pub" ]; then\n'
                     '                rm -f -- "$nested_pub" 2>/dev/null || :\n'
                     '            fi\n',
                     '            :\n'),
        probe_helper_publish)


# ---------------------------------------------------------------------------
# annot_export
# ---------------------------------------------------------------------------
def probe_annot_success(h, mutate=None):
    r = h.run("annot_export", extra_env=None, mutate_workdir=mutate)
    check(r.returncode == 0, "annot_export failed: %s" % r.output)
    out = r.declared_paths()[0]
    check(os.path.isfile(out) and not os.path.islink(out),
          "annotation output missing or symlink")
    check(read_text(out) == read_text(h.path("test/fixtures/annotation.csv")),
          "annotation output differs from input")
    check(h.tmp_entries() == [], "scratch left behind: %r" % h.tmp_entries())
    check(not h.hidden_publish_entries(os.path.dirname(out)),
          "hidden publish temp left behind")
    calls = r.stub_calls("cp")
    check(len(calls) == 2, "expected stage+publish cp calls, got %d" % len(calls))
    first_args = [a for a in calls[0]["args"] if a not in ("--", "-f", "-p")]
    check(first_args[0] == "test/fixtures/annotation.csv",
          "first cp source wrong: %r" % calls[0]["args"])


def probe_annot_spaced(h, mutate=None):
    write_text(h.path("data dir", "my annotation.csv"), "name,data\nS 1,x\n")
    r = h.run("annot_export",
              config={"annotation": "data dir/my annotation.csv",
                      "project_name": "proj name"},
              mutate_workdir=mutate)
    check(r.returncode == 0, "spaced annot failed: %s" % r.output)
    out = r.declared_paths()[0]
    check("proj name_annot.csv" in out, "spaced project/output name not rendered")
    check(read_text(out) == "name,data\nS 1,x\n", "spaced content wrong")
    check(h.tmp_entries() == [], "scratch left after spaced run")


def probe_annot_empty_input(h, mutate=None):
    write_text(h.path("empty_annotation.csv"), "")
    r = h.run("annot_export", config={"annotation": "empty_annotation.csv"},
              mutate_workdir=mutate)
    check(r.returncode == 0, "empty annotation (legitimate) rejected: %s" % r.output)
    out = r.declared_paths()[0]
    check(os.path.isfile(out) and os.path.getsize(out) == 0,
          "empty annotation copy is not a zero-byte file")


def probe_annot_stale_rerun(h, mutate=None):
    out = h.path("results/mixscape_seurat/configs/myCROPseq_annot.csv")
    write_text(out, "stale contents\n")
    r = h.run("annot_export", mutate_workdir=mutate)
    check(r.returncode == 0, "stale rerun failed: %s" % r.output)
    check(read_text(out) == read_text(h.path("test/fixtures/annotation.csv")),
          "stale annotation not replaced")
    check(not h.hidden_publish_entries(os.path.dirname(out)),
          "hidden temp after stale rerun")


def probe_annot_missing_input(h, mutate=None):
    out = h.path("results/mixscape_seurat/configs/myCROPseq_annot.csv")
    write_text(out, "stale output must be cleared\n")
    r = h.run("annot_export", input_override={0: "test/fixtures/missing.csv"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "missing annotation input accepted")
    check("missing or not a regular file" in r.output,
          "wrong missing-input error: %s" % r.output)
    check(not os.path.lexists(out), "stale output remains after failure")
    check(h.tmp_entries() == [], "scratch remains after missing-input failure")


def probe_annot_input_is_dir(h, mutate=None):
    r = h.run("annot_export", input_override={0: "test/fixtures"},
              mutate_workdir=mutate)
    check(r.returncode != 0 and "missing or not a regular file" in r.output,
          "directory input not rejected: %s" % r.output)


def probe_annot_input_equals_output(h, mutate=None):
    out_rel = "results/mixscape_seurat/configs/myCROPseq_annot.csv"
    write_text(h.path(out_rel), "input content that must survive\n")
    r = h.run("annot_export", input_override={0: out_rel},
              mutate_workdir=mutate)
    check(r.returncode != 0, "input==output accepted")
    check("refusing to clear outputs" in r.output,
          "wrong input-guard error: %s" % r.output)
    check(read_text(h.path(out_rel)) == "input content that must survive\n",
          "input file deleted or modified by output clear")


def probe_annot_output_dir(h, mutate=None):
    out_rel = "results/mixscape_seurat/configs/myCROPseq_annot.csv"
    os.makedirs(h.path(out_rel))
    write_text(h.path(out_rel, "marker.txt"), "keep")
    r = h.run("annot_export", mutate_workdir=mutate)
    check(r.returncode != 0 and "is a directory where a file is expected" in r.output,
          "directory output not rejected: %s" % r.output)
    check(read_text(h.path(out_rel, "marker.txt")) == "keep",
          "directory output content modified")


def probe_annot_unsafe_output(h, mutate=None):
    r = h.run("annot_export", output_override={0: "/"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "unsafe output path accepted")
    check("refusing to write unsafe annotation export output path" in r.output,
          "wrong unsafe-output error: %s" % r.output)


def probe_annot_cp_fail(h, mutate=None):
    r = h.run("annot_export",
              extra_env={"STUB_CP_MODE": "fail_on", "STUB_CP_CALL": "1"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "cp failure masked")
    check(not os.path.exists(r.declared_paths()[0]),
          "output exists after cp failure")
    check(h.tmp_entries() == [], "scratch remains after cp failure")
    check(h.hidden_publish_entries(os.path.dirname(r.declared_paths()[0])) == [],
          "hidden temp remains after cp failure")


def probe_annot_cp_corrupt(h, mutate=None):
    r = h.run("annot_export",
              extra_env={"STUB_CP_MODE": "corrupt_on", "STUB_CP_CALL": "1"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "corrupted staged copy accepted")
    check("differs from input" in r.output, "wrong corrupt error: %s" % r.output)
    check(not os.path.exists(r.declared_paths()[0]),
          "corrupt output published")


def probe_annot_cp_noop(h, mutate=None):
    r = h.run("annot_export",
              extra_env={"STUB_CP_MODE": "noop_on", "STUB_CP_CALL": "1"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "missing staged copy accepted")
    check("staged annotation copy is missing" in r.output,
          "wrong missing-stage error: %s" % r.output)
    check(not os.path.exists(r.declared_paths()[0]),
          "output published without staged copy")


def probe_annot_ok_then_fail(h, mutate=None):
    r = h.run("annot_export",
              extra_env={"STUB_CP_MODE": "ok_then_fail_on", "STUB_CP_CALL": "1"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "nonzero cp status was masked")


def probe_annot_publish_race(h, mutate=None):
    out = h.path("results/mixscape_seurat/configs/myCROPseq_annot.csv")
    r = h.run("annot_export",
              extra_env={"STUB_CP_MODE": "race_dir_on", "STUB_CP_CALL": "2",
                         "STUB_CP_RACE_DEST": out},
              mutate_workdir=mutate)
    check(r.returncode != 0, "publish race not rejected")
    check("became a non-regular path" in r.output,
          "pre-mv publish-race recheck did not fire: %s" % r.output)
    check(os.path.isdir(out), "raced directory was replaced")
    entries = sorted(os.listdir(out))
    check(entries == ["raced_marker"],
          "publish nested output into raced dir: %r" % entries)
    check(not h.hidden_publish_entries(os.path.dirname(out)),
          "hidden temp remains after publish race")


def test_annot_export():
    run_case("annot_export: default executed render/run", probe_annot_success)
    run_case("annot_export: spaced paths and project name", probe_annot_spaced)
    run_case("annot_export: legitimate empty annotation copied", probe_annot_empty_input)
    run_case("annot_export: stale output replaced", probe_annot_stale_rerun)
    run_case("annot_export: missing input failure clears stale", probe_annot_missing_input)
    run_case("annot_export: directory input rejected", probe_annot_input_is_dir)
    run_case("annot_export: input==output ownership guard", probe_annot_input_equals_output)
    run_case("annot_export: directory-shaped output refused", probe_annot_output_dir)
    run_case("annot_export: unsafe output path refused", probe_annot_unsafe_output)
    run_case("annot_export: cp failure propagated", probe_annot_cp_fail)
    run_case("annot_export: corrupt staged copy rejected", probe_annot_cp_corrupt)
    run_case("annot_export: missing staged copy rejected", probe_annot_cp_noop)
    run_case("annot_export: nonzero cp after valid copy not masked",
             probe_annot_ok_then_fail)
    run_case("annot_export: publish race guarded", probe_annot_publish_race)

    expect_mutation("annot_export: strict shell",
                    cmd_remove_line("set -euo pipefail"), probe_annot_ok_then_fail)
    expect_mutation("annot_export: EXIT trap scratch cleanup",
                    cmd_remove_line("trap cleanup EXIT"), probe_annot_success)
    expect_mutation("annot_export: stale declared-output clear",
                    cmd_remove_line('mx_clear_declared_file "$output"'),
                    probe_annot_missing_input)
    expect_mutation("annot_export: input-inside-output guard",
                    cmd_remove_line("mx_guard_input_inside_output"),
                    probe_annot_input_equals_output)
    expect_mutation("annot_export: staged copy cmp validation",
                    cmd_replace('if ! cmp -s -- "$input" "$staged"; then',
                                'if false; then'),
                    probe_annot_cp_corrupt)
    expect_mutation("annot_export: staged copy regular-file check",
                    cmd_replace('if [ ! -f "$staged" ] || [ -L "$staged" ]; then',
                                'if false; then'),
                    probe_annot_cp_noop)
    expect_mutation("annot_export: unsafe output path guard",
                    cmd_remove_line("mx_assert_safe_output"),
                    probe_annot_unsafe_output)
    expect_mutation("annot_export: guarded publish pre-mv recheck",
                    file_replace("scripts/guard_shell.sh",
                                 'if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then',
                                 'if false; then', 2),
                    probe_annot_publish_race)


# ---------------------------------------------------------------------------
# env_export_mixscape / env_export_lda
# ---------------------------------------------------------------------------
def make_env_probe(rule, scenario):
    def probe(h, mutate=None):
        out = h.path("results/mixscape_seurat/envs",
                     "seurat_%s.yaml" % ("mixscape" if rule.endswith("mixscape") else "lda"))
        if scenario == "success":
            r = h.run(rule, mutate_workdir=mutate)
            check(r.returncode == 0, "%s failed: %s" % (rule, r.output))
            check(os.path.isfile(out) and not os.path.islink(out),
                  "%s output missing" % rule)
            text = read_text(out)
            check(text.startswith("name: stub-env\n") and "dependencies:" in text,
                  "%s output malformed" % rule)
            check(h.tmp_entries() == [], "%s scratch left: %r" % (rule, h.tmp_entries()))
            check(not h.hidden_publish_entries(os.path.dirname(out)),
                  "%s hidden publish temp left" % rule)
            calls = r.stub_calls("conda")
            check(len(calls) == 1 and calls[0]["args"] == ["env", "export"],
                  "%s conda argv wrong: %r" % (rule, calls))
            cp_calls = r.stub_calls("cp")
            check(len(cp_calls) == 1, "%s expected one publish cp" % rule)
        elif scenario == "override":
            r = h.run(rule, config={"result_path": "alt results"},
                      mutate_workdir=mutate)
            check(r.returncode == 0, "%s override failed: %s" % (rule, r.output))
            alt = h.path("alt results/mixscape_seurat/envs",
                         os.path.basename(out))
            check(os.path.isfile(alt), "%s override output missing" % rule)
        elif scenario == "stale":
            write_text(out, "stale env\n")
            r = h.run(rule, mutate_workdir=mutate)
            check(r.returncode == 0, "%s stale failed: %s" % (rule, r.output))
            check(read_text(out).startswith("name: stub-env\n"),
                  "%s stale output not replaced" % rule)
            check(not h.hidden_publish_entries(os.path.dirname(out)),
                  "%s hidden temp after stale" % rule)
        elif scenario in ("fail", "partial", "empty", "corrupt",
                          "missing_deps", "missing_name"):
            write_text(out, "stale env must be removed\n")
            r = h.run(rule, extra_env={"STUB_CONDA_MODE": scenario},
                      mutate_workdir=mutate)
            check(r.returncode != 0, "%s conda %s accepted" % (rule, scenario))
            expected = {
                "fail": "injected failure",
                "partial": "partial export then failed",
                "empty": "empty environment file",
                "corrupt": "missing name:/dependencies:",
                "missing_deps": "missing name:/dependencies:",
                "missing_name": "missing name:/dependencies:",
            }[scenario]
            check(expected in r.output,
                  "%s %s wrong diagnostic: %s" % (rule, scenario, r.output))
            check(not os.path.lexists(out),
                  "%s stale output remains after %s failure" % (rule, scenario))
            check(h.tmp_entries() == [],
                  "%s scratch remains after %s failure" % (rule, scenario))
            check(h.hidden_publish_entries(os.path.dirname(out)) == [],
                  "%s hidden temp after %s failure" % (rule, scenario))
        elif scenario == "partial_ok_then_fail":
            r = h.run(rule, extra_env={"STUB_CONDA_MODE": "partial"},
                      mutate_workdir=mutate)
            check(r.returncode != 0, "%s nonzero conda with valid stdout masked" % rule)
        elif scenario == "output_dir":
            os.makedirs(out)
            write_text(os.path.join(out, "marker.txt"), "keep")
            r = h.run(rule, mutate_workdir=mutate)
            check(r.returncode != 0 and
                  "is a directory where a file is expected" in r.output,
                  "%s directory output not rejected: %s" % (rule, r.output))
            check(read_text(os.path.join(out, "marker.txt")) == "keep",
                  "%s directory output content modified" % rule)
        elif scenario == "unsafe_output":
            r = h.run(rule, output_override={0: "/"}, mutate_workdir=mutate)
            check(r.returncode != 0, "%s unsafe output accepted" % rule)
            check("refusing to write unsafe env export output path" in r.output,
                  "%s wrong unsafe-output error: %s" % (rule, r.output))
        elif scenario == "race":
            r = h.run(rule, extra_env={
                "STUB_CP_MODE": "race_dir_on", "STUB_CP_CALL": "1",
                "STUB_CP_RACE_DEST": out}, mutate_workdir=mutate)
            check(r.returncode != 0, "%s publish race not rejected" % rule)
            check("became a non-regular path" in r.output,
                  "%s pre-mv publish-race recheck did not fire: %s"
                  % (rule, r.output))
            check(os.path.isdir(out), "%s raced directory replaced" % rule)
            entries = sorted(os.listdir(out))
            check(entries == ["raced_marker"],
                  "%s publish nested into raced dir: %r" % (rule, entries))
            check(not h.hidden_publish_entries(os.path.dirname(out)),
                  "%s hidden temp after race" % rule)
        else:
            raise ValueError(scenario)
    return probe


def test_env_export(rule):
    probes = {name: make_env_probe(rule, name) for name in (
        "success", "override", "stale", "fail", "partial", "empty", "corrupt",
        "missing_deps", "missing_name", "output_dir", "unsafe_output", "race")}
    for name in ("success", "override", "stale", "fail", "partial", "empty",
                 "corrupt", "missing_deps", "missing_name", "output_dir",
                 "unsafe_output", "race"):
        run_case("%s: executed scenario %s" % (rule, name), probes[name])

    expect_mutation("%s: strict shell" % rule,
                    cmd_remove_line("set -euo pipefail"),
                    probes["partial"])
    expect_mutation("%s: EXIT trap scratch cleanup" % rule,
                    cmd_remove_line("trap cleanup EXIT"), probes["success"])
    expect_mutation("%s: stale declared-output clear" % rule,
                    cmd_remove_line('mx_clear_declared_file "$output"'),
                    probes["fail"])
    expect_mutation("%s: non-empty export validation" % rule,
                    cmd_replace('if [ ! -s "$staged" ]; then', 'if false; then'),
                    probes["empty"])
    expect_mutation("%s: name:/dependencies: validation" % rule,
                    cmd_replace("if ! grep -q '^name:' \"$staged\" || ! grep -q '^dependencies:' \"$staged\"; then",
                                "if false; then"),
                    probes["corrupt"])
    expect_mutation("%s: unsafe output path guard" % rule,
                    cmd_remove_line("mx_assert_safe_output"),
                    probes["unsafe_output"])
    expect_mutation("%s: guarded publish pre-mv recheck" % rule,
                    file_replace("scripts/guard_shell.sh",
                                 'if [ -L "$dest" ] || [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then',
                                 'if false; then', 2),
                    probes["race"])


# ---------------------------------------------------------------------------
# config_export (real Python script)
# ---------------------------------------------------------------------------
def has_yaml():
    return subprocess.call([sys.executable, "-c", "import yaml"],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE) == 0


FAKE_YAML = r'''import os
MODE = os.environ.get("FAKE_YAML_MODE", "empty")
def dump(obj):
    if MODE == "raise":
        raise RuntimeError("fake yaml dump failure")
    if MODE == "empty":
        return ""
    if MODE == "corrupt":
        return "not: [valid\n"
    if MODE == "wrong":
        return "unexpected: true\n"
    if MODE == "valid_text":
        return "name: stub\n"
    return "ok: true\n"
def safe_load(text):
    if MODE in ("corrupt", "load_raise"):
        raise ValueError("fake yaml parse failure")
    if MODE == "wrong":
        return {"unexpected": False}
    if MODE == "valid_text":
        return {}
    return {}
'''


def fake_yaml_env(h, mode):
    fake_dir = os.path.join(h.root, "fake_yaml")
    if not os.path.isdir(fake_dir):
        os.makedirs(fake_dir)
        write_text(os.path.join(fake_dir, "yaml.py"), FAKE_YAML)
    return {"PYTHONPATH": fake_dir, "FAKE_YAML_MODE": mode}


def expected_config(cfg):
    return {
        "mem": str(cfg["mem"]),
        "threads": str(cfg["threads"]),
        "annotation": str(cfg["annotation"]),
        "result_path": str(cfg["result_path"]),
        "project_name": str(cfg["project_name"]),
        "grna_split_symbol": str(cfg["grna_split_symbol"]),
        "assay": str(cfg["assay"]),
        "variable_features_only": str(cfg["variable_features_only"]),
        "CalcPerturbSig": {
            "grna_col": str(cfg["grna_col"]),
            "gene_col": str(cfg["gene_col"]),
            "nt_term": str(cfg["nt_term"]),
            "n_neighbors": str(cfg["n_neighbors"]),
            "ndims": str(cfg["ndims"]),
            "split_by_col": str(cfg["cps_split_by_col"]),
        },
        "RunMixscape": {
            "mixscape_fine_mode": str(cfg["fine_mode"]),
            "lfc_th": str(cfg["lfc_th"]),
            "split_by_col": str(cfg["mixscape_split_by_col"]),
            "min_de_genes": str(cfg["min_de_genes"]),
            "min_cells": str(cfg["min_cells"]),
            "prtb_type": str(cfg["prtb_type"]),
        },
        "MixscapeLDA": {"npcs": str(cfg["lda_npcs"])},
        "Antibody_Capture": str(cfg["antibody_capture"]),
    }


def probe_config_success(h, mutate=None):
    import yaml
    r = h.run("config_export", mutate_workdir=mutate)
    check(r.returncode == 0, "config_export failed: %s" % r.output)
    out = r.declared_paths()[0]
    check(os.path.isfile(out) and not os.path.islink(out),
          "config output missing")
    text = read_text(out)
    parsed = yaml.safe_load(text)
    check(parsed == expected_config(r_cfg(r)), "exported config content mismatch")
    check(text.endswith("\n"), "config output lacks trailing newline")
    check(h.tmp_entries() == [], "config scratch left: %r" % h.tmp_entries())
    check(not h.hidden_publish_entries(os.path.dirname(out)),
          "config hidden publish temp left")
    calls = r.stub_calls("Rscript")
    check(calls == [], "config_export invoked Rscript")


def r_cfg(result):
    # Re-render the defaults to recover the config mapping used by the run.
    return RuleHarness._default_cfg_cache


def probe_config_override(h, mutate=None):
    import yaml
    overrides = {
        "assay": "RNA", "lda_npcs": "7", "project_name": "probe run",
        "antibody_capture": "AB", "fine_mode": "TRUE",
        "cps_split_by_col": "batch", "mixscape_split_by_col": "batch",
        "grna_split_symbol": "_", "variable_features_only": "1",
        "annotation": "data dir/annot.csv", "lfc_th": "0.25",
    }
    r = h.run("config_export", config=overrides, mutate_workdir=mutate)
    check(r.returncode == 0, "config override failed: %s" % r.output)
    out = r.declared_paths()[0]
    check("probe run_config.yaml" in out, "project_name path not rendered")
    parsed = yaml.safe_load(read_text(out))
    cfg = dict(r_cfg(r))
    cfg.update(overrides)
    check(parsed == expected_config(cfg), "override config content mismatch")
    check(parsed["Antibody_Capture"] == "AB", "antibody_capture value wrong")
    check(parsed["MixscapeLDA"]["npcs"] == "7", "lda_npcs value wrong")


def probe_config_stale(h, mutate=None):
    import yaml
    out = h.path("results/mixscape_seurat/configs/myCROPseq_config.yaml")
    write_text(out, "stale: true\n")
    r = h.run("config_export", mutate_workdir=mutate)
    check(r.returncode == 0, "config stale rerun failed: %s" % r.output)
    check(yaml.safe_load(read_text(out)) == expected_config(r_cfg(r)),
          "stale config not replaced")
    check(not h.hidden_publish_entries(os.path.dirname(out)),
          "hidden temp after config stale rerun")


def probe_config_symlink_stale(h, mutate=None):
    import yaml
    out = h.path("results/mixscape_seurat/configs/myCROPseq_config.yaml")
    target = h.path("symlink-target.txt")
    write_text(target, "target must survive\n")
    os.makedirs(os.path.dirname(out))
    os.symlink(target, out)
    r = h.run("config_export", mutate_workdir=mutate)
    check(r.returncode == 0, "config symlink stale failed: %s" % r.output)
    check(not os.path.islink(out) and os.path.isfile(out),
          "config output is still a symlink")
    check(yaml.safe_load(read_text(out)) == expected_config(r_cfg(r)),
          "config content wrong after symlink clear")
    check(read_text(target) == "target must survive\n",
          "symlink target modified by stale clear")


def probe_config_wrong_args(h, mutate=None):
    values = ["v%d" % i for i in range(21)]  # 21 config values + output = 22 total
    command = "python scripts/export_config.py " + " ".join(values) + " out.yaml\n"
    r = h.run_command(command, extra_env=None)
    check(r.returncode != 0, "wrong argument count accepted")
    check("expected 23 positional arguments" in r.output,
          "wrong arg count diagnostic: %s" % r.output)
    check("got 22" in r.output, "arg count number wrong: %s" % r.output)
    check(not os.path.exists(h.path("out.yaml")), "output created on wrong args")


def make_fake_yaml_probe(mode, expected_message):
    def probe(h, mutate=None):
        out = h.path("results/mixscape_seurat/configs/myCROPseq_config.yaml")
        write_text(out, "stale config must be cleared\n")
        r = h.run("config_export", extra_env=fake_yaml_env(h, mode),
                  mutate_workdir=mutate)
        check(r.returncode != 0, "fake yaml mode %s accepted" % mode)
        check(expected_message in r.output,
              "fake yaml %s diagnostic: %s" % (mode, r.output))
        check(not os.path.lexists(out),
              "stale output remains after %s failure" % mode)
        check(h.tmp_entries() == [],
              "config scratch remains after %s failure" % mode)
        check(h.hidden_publish_entries(os.path.dirname(out)) == [],
              "hidden temp after %s failure" % mode)
    return probe


def probe_config_output_dir(h, mutate=None):
    out = h.path("results/mixscape_seurat/configs/myCROPseq_config.yaml")
    os.makedirs(out)
    write_text(os.path.join(out, "marker.txt"), "keep")
    r = h.run("config_export", mutate_workdir=mutate)
    check(r.returncode != 0, "directory config output accepted")
    check("is a directory where a file is expected" in r.output,
          "wrong directory output error: %s" % r.output)
    check(read_text(os.path.join(out, "marker.txt")) == "keep",
          "directory output content modified")


def probe_config_unsafe_output(h, mutate=None):
    r = h.run("config_export", output_override={0: "/"},
              mutate_workdir=mutate)
    check(r.returncode != 0, "unsafe config output accepted")
    check("refusing to write unsafe config output path" in r.output,
          "wrong unsafe config error: %s" % r.output)


def probe_config_missing_parent(h, mutate=None):
    out_rel = "missing parent/probe_config.yaml"
    # Use the production rendered command but redirect only its output argument
    # to a non-existent parent without letting the harness pre-create it.
    rendered, outputs, cfg = h.render("config_export",
                                      config={"project_name": "probe"})
    check(outputs[0].endswith("probe_config.yaml"),
          "unexpected rendered config output path: %s" % outputs[0])
    rendered = rendered.replace(outputs[0], out_rel)
    r = h.run_command(rendered, extra_env=None)
    check(r.returncode != 0, "missing output parent accepted")
    check("parent directory does not exist" in r.output,
          "wrong missing-parent error: %s" % r.output)
    check(not os.path.exists(h.path(out_rel)), "output created in missing parent")
    check(h.tmp_entries() == [], "scratch remains after missing-parent failure")


def probe_config_scratch_failure(h, mutate=None):
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        raise SkipTest("cannot test read-only directory as root")
    locked = h.path("results/mixscape_seurat/configs/locked")
    os.makedirs(locked)
    out_rel = "results/mixscape_seurat/configs/locked/myCROPseq_config.yaml"
    os.chmod(locked, 0o555)
    try:
        r = h.run("config_export", output_override={0: out_rel},
                  mutate_workdir=mutate)
    finally:
        os.chmod(locked, 0o755)
    check(r.returncode != 0, "unwritable output parent accepted")
    check(not os.path.exists(h.path(out_rel)), "output created in locked parent")
    check(h.tmp_entries() == [], "scratch not cleaned after publish-stage failure")
    check(h.hidden_publish_entries(locked) == [], "hidden temp left in locked parent")


def test_config_export():
    if not has_yaml():
        SKIPPED.append("config_export rendered execution (PyYAML unavailable to %s)"
                       % sys.executable)
        sys.stdout.write("SKIP config_export rendered execution: PyYAML unavailable\n")
        return
    # Cache the default config for probes.
    h0 = RuleHarness()
    try:
        _, _, cfg = h0.render("config_export")
        RuleHarness._default_cfg_cache = cfg
    finally:
        h0.close()
    run_case("config_export: default executed script", probe_config_success)
    run_case("config_export: override values and export path", probe_config_override)
    run_case("config_export: stale output replaced", probe_config_stale)
    run_case("config_export: stale symlink unlinked, target preserved",
             probe_config_symlink_stale)
    run_case("config_export: wrong argument count rejected", probe_config_wrong_args)
    run_case("config_export: directory output refused", probe_config_output_dir)
    run_case("config_export: unsafe output refused", probe_config_unsafe_output)
    run_case("config_export: missing output parent rejected",
             probe_config_missing_parent)
    run_case("config_export: empty yaml rejected",
             make_fake_yaml_probe("empty", "empty configuration output"))
    run_case("config_export: yaml dump exception propagated",
             make_fake_yaml_probe("raise", "fake yaml dump failure"))
    run_case("config_export: unparseable yaml rejected",
             make_fake_yaml_probe("corrupt", "unparseable YAML"))
    run_case("config_export: yaml round-trip mismatch rejected",
             make_fake_yaml_probe("wrong", "does not round-trip"))
    run_case("config_export: scratch cleanup after late failure",
             probe_config_scratch_failure)

    expect_mutation("config_export: argument count check",
                    file_replace("scripts/export_config.py",
                                 "    if len(args) != EXPECTED_TOTAL_ARGS:\n",
                                 "    if False:\n"),
                    probe_config_wrong_args)
    expect_mutation("config_export: stale output clear",
                    file_replace("scripts/export_config.py",
                                 '    clear_stale_output(out_path, "config output")\n',
                                 "    pass\n"),
                    make_fake_yaml_probe("empty", "empty configuration output"))
    expect_mutation("config_export: empty YAML validation",
                    file_replace("scripts/export_config.py",
                                 '    if not isinstance(text, str) or not text.strip():\n',
                                 "    if False:\n"),
                    make_fake_yaml_probe("empty", "empty configuration output"))
    expect_mutation("config_export: YAML round-trip validation",
                    file_replace("scripts/export_config.py",
                                 "    if parsed != config:\n",
                                 "    if False:\n"),
                    make_fake_yaml_probe("wrong", "does not round-trip"))
    expect_mutation("config_export: directory-shaped output guard",
                    file_replace("scripts/export_config.py",
                                 "    elif os.path.isdir(path):\n"
                                 '        fail("declared %s \'%s\' is a directory where a file is expected; "\n'
                                 '             "refusing to clear it" % (label, path))\n',
                                 "    elif False:\n      pass\n"),
                    probe_config_output_dir)
    expect_mutation("config_export: unsafe output path guard",
                    file_replace("scripts/export_config.py",
                                 '    if path in (".", "..", "~") or resolved in forbidden:\n',
                                 "    if False:\n"),
                    probe_config_unsafe_output)
    expect_mutation("config_export: scratch directory cleanup",
                    file_replace("scripts/export_config.py",
                                 "        try:\n"
                                 "            shutil.rmtree(tmp_dir)\n"
                                 "        except OSError as exc:\n"
                                 "            sys.stderr.write(\n"
                                 "                \"export_config.py: warning: could not remove scratch directory '%s': %s\\n\"\n"
                                 "                % (tmp_dir, exc))\n",
                                 "        pass\n"),
                    probe_config_scratch_failure)


# ---------------------------------------------------------------------------
# R rule rendered commands: argv contract, gating, failure propagation
# ---------------------------------------------------------------------------
def test_r_rules():
    def probe_mixscape(sample, expected):
        def probe(h, mutate=None):
            r = h.run("mixscape", sample=sample, mutate_workdir=mutate)
            check(r.returncode == 0, "mixscape %s failed: %s" % (sample, r.output))
            calls = r.stub_calls("Rscript")
            check(len(calls) == 1, "expected one Rscript call")
            check(calls[0]["script"] == "scripts/mixscape.R",
                  "mixscape script path wrong: %r" % calls[0]["script"])
            check(calls[0]["args"] == expected,
                  "mixscape %s argv mismatch:\n got %r\n exp %r"
                  % (sample, calls[0]["args"], expected))
            for path in r.declared_paths():
                check(os.path.exists(path), "declared output missing: %s" % path)
            check(h.tmp_entries() == [], "mixscape created scratch under TMPDIR")
        return probe

    def probe_lda(sample, expected):
        def probe(h, mutate=None):
            r = h.run("lda", sample=sample, mutate_workdir=mutate)
            check(r.returncode == 0, "lda %s failed: %s" % (sample, r.output))
            calls = r.stub_calls("Rscript")
            check(len(calls) == 1 and calls[0]["script"] == "scripts/lda.R",
                  "lda script path wrong")
            check(calls[0]["args"] == expected,
                  "lda %s argv mismatch:\n got %r\n exp %r"
                  % (sample, calls[0]["args"], expected))
            for path in r.declared_paths():
                check(os.path.exists(path), "declared output missing: %s" % path)
        return probe

    def probe_visualize(sample, expected):
        def probe(h, mutate=None):
            r = h.run("visualize", sample=sample, mutate_workdir=mutate)
            check(r.returncode == 0, "visualize %s failed: %s" % (sample, r.output))
            calls = r.stub_calls("Rscript")
            check(len(calls) == 1 and calls[0]["script"] == "scripts/visualize.R",
                  "visualize script path wrong")
            check(calls[0]["args"] == expected,
                  "visualize %s argv mismatch:\n got %r\n exp %r"
                  % (sample, calls[0]["args"], expected))
            for path in r.declared_paths():
                check(os.path.isdir(path), "declared plot dir missing: %s" % path)
            for dirname in ("PerturbScore", "PosteriorProbability"):
                files = os.listdir(h.path(
                    "results/mixscape_seurat", sample, "plots", dirname))
                check(files == ["STAT1_.png"], "stub plot files wrong: %r" % files)
        return probe

    def probe_antibody(sample, expected):
        def probe(h, mutate=None):
            r = h.run("visualize_antibody", sample=sample,
                      config={"antibody_capture": "AB"}, mutate_workdir=mutate)
            check(r.returncode == 0,
                  "visualize_antibody %s failed: %s" % (sample, r.output))
            calls = r.stub_calls("Rscript")
            check(len(calls) == 1 and
                  calls[0]["script"] == "scripts/visualize_antibody.R",
                  "visualize_antibody script path wrong")
            check(calls[0]["args"] == expected,
                  "visualize_antibody %s argv mismatch:\n got %r\n exp %r"
                  % (sample, calls[0]["args"], expected))
            outdir = r.declared_paths()[0]
            check(os.path.isdir(outdir), "antibody output dir missing")
            check(sorted(os.listdir(outdir)) == ["CD3.png", "CD4.png"],
                  "antibody stub outputs wrong: %r" % os.listdir(outdir))
        return probe

    for sample in ("S1", "S2"):
        base = "results/mixscape_seurat/%s" % sample
        expected_mix = [
            "test/fixtures/data/%s.rds" % sample,
            "%s/ALL_object.rds" % base, "SCT", "0", "-", "gRNAcall",
            "KOcall", "NonTargeting", "30", "40", "", "FALSE", "0.1", "",
            "5", "5", "KO", "10",
        ]
        run_case("mixscape %s: rendered argv and outputs" % sample,
                 probe_mixscape(sample, expected_mix))
        expected_lda = [
            "%s/ALL_object.rds" % base, "SCT", "KOcall", "NonTargeting",
            "KO", "0.1", "10",
        ]
        run_case("lda %s: rendered argv and outputs" % sample,
                 probe_lda(sample, expected_lda))
        expected_vis = [
            "%s/ALL_object.rds" % base, "KOcall", "NonTargeting", "KO",
            "", "", "",
        ]
        run_case("visualize %s: rendered argv and outputs" % sample,
                 probe_visualize(sample, expected_vis))
        expected_ab = [
            "%s/ALL_object.rds" % base, "KOcall", "NonTargeting", "AB",
        ]
        run_case("visualize_antibody %s: enabled rendered argv and outputs"
                 % sample, probe_antibody(sample, expected_ab))

        # Failure propagation for every R rule/sample instance.
        for rule, extra_cfg in (
                ("mixscape", None), ("lda", None), ("visualize", None),
                ("visualize_antibody", {"antibody_capture": "AB"})):
            def fail_probe(h, mutate=None, _rule=rule, _sample=sample,
                           _cfg=extra_cfg):
                r = h.run(_rule, sample=_sample, config=_cfg,
                          extra_env={"STUB_RSCRIPT_MODE": "fail"},
                          mutate_workdir=mutate)
                check(r.returncode != 0, "%s %s Rscript failure masked"
                      % (_rule, _sample))
                check("injected failure" in r.output,
                      "%s %s missing injected failure diagnostic: %s"
                      % (_rule, _sample, r.output))
                for path in r.declared_paths():
                    check(not os.path.exists(path),
                          "%s %s stale/partial output present after failure: %s"
                          % (_rule, _sample, path))
            run_case("%s %s: Rscript nonzero propagates" % (rule, sample),
                     fail_probe)

            def fail_after_probe(h, mutate=None, _rule=rule, _sample=sample,
                                 _cfg=extra_cfg):
                r = h.run(_rule, sample=_sample, config=_cfg,
                          extra_env={"STUB_RSCRIPT_MODE": "fail_after"},
                          mutate_workdir=mutate)
                check(r.returncode != 0, "%s %s post-write failure masked"
                      % (_rule, _sample))
                check("injected post-write failure" in r.output,
                      "%s %s missing post-write failure diagnostic"
                      % (_rule, _sample))
            run_case("%s %s: post-write nonzero propagates" % (rule, sample),
                     fail_after_probe)

    # Gating branch: visualize_antibody is disabled on the default config and
    # enabled only when antibody_capture is non-empty.
    def probe_gating(h, mutate=None):
        check(h.when_enabled("visualize_antibody") is False,
              "visualize_antibody enabled on default config")
        check(h.when_enabled("visualize_antibody",
                             {"antibody_capture": "AB"}) is True,
              "visualize_antibody disabled with AB capture")
        check(h.when_enabled("visualize_antibody",
                             {"antibody_capture": ""}) is False,
              "visualize_antibody enabled with empty capture")
        check(h.when_enabled("mixscape") is True,
              "unconditional rule reported disabled")
    run_case("rule gating: visualize_antibody when-expression", probe_gating)

    # Override rendering exercises every config placeholder in all R rules.
    def probe_overrides(h, mutate=None):
        cfg = {
            "assay": "RNA", "grna_split_symbol": "_", "grna_col": "guide",
            "gene_col": "target", "nt_term": "NT", "n_neighbors": "12",
            "ndims": "15", "cps_split_by_col": "batch",
            "fine_mode": "TRUE", "lfc_th": "0.25",
            "mixscape_split_by_col": "batch", "min_de_genes": "3",
            "min_cells": "4", "prtb_type": "PERT", "lda_npcs": "7",
            "antibody_capture": "CITE", "project_name": "probe",
            "result_path": "alt",
        }
        sample = "S2"
        base = "alt/mixscape_seurat/%s" % sample
        r = h.run("mixscape", sample=sample, config=cfg, mutate_workdir=mutate)
        check(r.returncode == 0, "override mixscape failed: %s" % r.output)
        args = r.stub_calls("Rscript")[0]["args"]
        check(args == [
            "test/fixtures/data/S2.rds", base + "/ALL_object.rds",
            "RNA", "0", "_", "guide", "target", "NT", "12", "15", "batch",
            "TRUE", "0.25", "batch", "3", "4", "PERT", "7",
        ], "override mixscape argv mismatch: %r" % args)
        r = h.run("lda", sample=sample, config=cfg, mutate_workdir=mutate)
        check(r.returncode == 0, "override lda failed: %s" % r.output)
        args = r.stub_calls("Rscript")[0]["args"]
        check(args == [
            base + "/ALL_object.rds", "RNA", "target", "NT", "PERT",
            "0.25", "7",
        ], "override lda argv mismatch: %r" % args)
        check(os.path.exists(h.path(base, "FILTERED_RNA_data.csv")),
              "dynamic assay output FILTERED_RNA_data.csv missing")
        r = h.run("visualize", sample=sample, config=cfg, mutate_workdir=mutate)
        check(r.returncode == 0, "override visualize failed: %s" % r.output)
        args = r.stub_calls("Rscript")[0]["args"]
        check(args == [
            base + "/ALL_object.rds", "target", "NT", "PERT", "batch",
            "batch", "CITE",
        ], "override visualize argv mismatch: %r" % args)
        r = h.run("visualize_antibody", sample=sample, config=cfg,
                  mutate_workdir=mutate)
        check(r.returncode == 0, "override antibody failed: %s" % r.output)
        args = r.stub_calls("Rscript")[0]["args"]
        check(args == [
            base + "/ALL_object.rds", "target", "NT", "CITE",
        ], "override antibody argv mismatch: %r" % args)
        check(os.path.isdir(h.path(base, "plots", "CITE_expression")),
              "override antibody output path wrong")
    run_case("all R rules: config overrides rendered into argv/paths",
             probe_overrides)


# ---------------------------------------------------------------------------
def main():
    test_shell_helpers()
    test_annot_export()
    test_env_export("env_export_mixscape")
    test_env_export("env_export_lda")
    test_config_export()
    test_r_rules()
    sys.stdout.write(
        "\nRENDERED BRANCHES SUMMARY: cases=%d checks=%d mutations=%d skipped=%d\n"
        % (CASES, CHECKS, MUTATIONS, len(SKIPPED)))
    for item in SKIPPED:
        sys.stdout.write("SKIPPED: %s\n" % item)
    if CASES == 0:
        sys.stderr.write("no rendered branch cases ran\n")
        return 1
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SkipTest as exc:
        sys.stdout.write("SKIP: %s\n" % exc)
        sys.exit(0)
