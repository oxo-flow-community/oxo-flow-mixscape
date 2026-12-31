"""Rendered-command harness for executed branch tests of oxo-flow-mixscape.

Renders the production rule command from main.oxoflow (the exact `shell` or
`script` declaration with engine placeholder substitution and interpreter
selection), stages it in a throwaway copy of the repository, and executes it
with deterministic boundary stubs for Rscript, conda, and optionally cp.
"""
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import check_static as cs  # noqa: E402

MAIN = os.path.join(REPO, "main.oxoflow")


def _parse_rule_inputs(block):
    import re
    m = re.search(r"(?ms)^input\s*=\s*\[(.*?)\]", block)
    return re.findall(r'"([^"]+)"', m.group(1)) if m else []


class RuleResult(object):
    def __init__(self, rule, sample, command, cmd, cwd, env, outputs,
                 returncode, stub_log, cp_log):
        self.rule = rule
        self.sample = sample
        self.command = command
        self.cmd = cmd
        self.cwd = cwd
        self.env = env
        self.outputs = outputs
        self.returncode = returncode
        self.stub_log = stub_log
        self.cp_log = cp_log
        self.stdout = cmd.stdout if cmd.stdout is not None else ""
        self.stderr = cmd.stderr if cmd.stderr is not None else ""
        self.output = self.stdout + self.stderr

    def declared_paths(self):
        return [os.path.join(self.cwd, p) for p in self.outputs]

    def stub_calls(self, tool):
        path = self.cp_log if tool == "cp" else self.stub_log
        if not os.path.isfile(path):
            return []
        calls = []
        with open(path, "r") as handle:
            for line in handle:
                line = line.strip()
                if line:
                    calls.append(json.loads(line))
        return calls


RSCRIPT_STUB = r'''#!__PYTHON__
import json
import os
import sys

args = sys.argv[1:]
script = args[0] if args else ""
rest = args[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "Rscript", "script": script, "args": rest}) + "\n")

rule = os.path.basename(script)
expected = {
    "mixscape.R": 18,
    "lda.R": 7,
    "visualize.R": 7,
    "visualize_antibody.R": 4,
}
if rule not in expected:
    sys.stderr.write("stub Rscript: unexpected script %s\n" % script)
    sys.exit(3)
if len(rest) != expected[rule]:
    sys.stderr.write("stub Rscript: %s expected %d args, got %d\n"
                     % (rule, expected[rule], len(rest)))
    sys.exit(4)

mode = os.environ.get("STUB_RSCRIPT_MODE", "ok")
if mode == "fail":
    sys.stderr.write("stub Rscript: injected failure for %s\n" % rule)
    sys.exit(2)
if mode == "fail_after":
    pass  # write outputs below, then exit nonzero

def write_file(path, text):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)

if mode not in ("missing",):
    if rule == "mixscape.R":
        output_rds = rest[1]
        sample_dir = os.path.dirname(output_rds)
        assay, vfo, sym, grna, gene, nt, nn, ndims, cps, fine, lfc, mix, mdeg, mcells, prtb, npcs = rest[2:18]
        write_file(output_rds, "stub-mixscape assay=%s vfo=%s sym=%s fine=%s lfc=%s cps=%s mix=%s prtb=%s npcs=%s\n"
                   % (assay, vfo, sym, fine, lfc, cps, mix, prtb, npcs))
        write_file(os.path.join(sample_dir, "ALL_metadata.csv"),
                   "cell,mixscape_class.global\nS1_CELL01,KO\nS1_CELL02,NonTargeting\n")
        write_file(os.path.join(sample_dir, "ALL_stats.txt"), "cells: 100\nfeatures: 60\n")
        write_file(os.path.join(sample_dir, "ALL_PRTB_data.csv"), "gene,S1_CELL01,S1_CELL02\nGENE01,1,0\n")
        write_file(os.path.join(sample_dir, "mixscape_stats.csv"),
                   "gRNA,KO,NonTargeting\nNonTargeting,0,50\nSTAT1-1,15,0\n")
        write_file(os.path.join(sample_dir, "plots", "stats", "STAT1.png"), "PNG:STAT1\n")
    elif rule == "lda.R":
        input_rds = rest[0]
        assay = rest[1]
        sample_dir = os.path.dirname(input_rds)
        write_file(os.path.join(sample_dir, "FILTERED_object.rds"),
                   "stub-lda assay=%s lfc=%s npcs=%s\n" % (assay, rest[5], rest[6]))
        write_file(os.path.join(sample_dir, "FILTERED_metadata.csv"), "cell,class\nS1_CELL01,KO\n")
        write_file(os.path.join(sample_dir, "FILTERED_stats.txt"), "cells: 100\nfeatures: 60\n")
        write_file(os.path.join(sample_dir, "LDA_data.csv"), "cell,LDA_1\nS1_CELL01,1.5\n")
        write_file(os.path.join(sample_dir, "FILTERED_%s_data.csv" % assay),
                   "gene,S1_CELL01\nGENE01,1\n")
        write_file(os.path.join(sample_dir, "FILTERED_PRTB_data.csv"),
                   "gene,S1_CELL01\nGENE01,1\n")
        write_file(os.path.join(sample_dir, "plots", "LDA_UMAP.png"), "PNG:LDA\n")
    elif rule == "visualize.R":
        input_rds = rest[0]
        cps, mix = rest[4], rest[5]
        antibody = rest[6]
        sample_dir = os.path.dirname(input_rds)
        suffix = cps if cps else (mix if mix else "")
        write_file(os.path.join(sample_dir, "plots", "PerturbScore", "STAT1_%s.png" % suffix),
                   "PNG:PerturbScore:%s:%s\n" % (cps, mix))
        write_file(os.path.join(sample_dir, "plots", "PosteriorProbability", "STAT1_%s.png" % suffix),
                   "PNG:PosteriorProbability:%s:%s\n" % (cps, mix))
        if not antibody:
            stale = os.path.join(sample_dir, "plots", "AB_expression")
            if os.path.isdir(stale):
                import shutil as _sh
                _sh.rmtree(stale)
    elif rule == "visualize_antibody.R":
        input_rds = rest[0]
        capture = rest[3]
        sample_dir = os.path.dirname(input_rds)
        write_file(os.path.join(sample_dir, "plots", "%s_expression" % capture, "CD3.png"),
                   "PNG:antibody:%s\n" % capture)
        write_file(os.path.join(sample_dir, "plots", "%s_expression" % capture, "CD4.png"),
                   "PNG:antibody:%s\n" % capture)

if mode == "fail_after":
    sys.stderr.write("stub Rscript: injected post-write failure for %s\n" % rule)
    sys.exit(2)
sys.exit(0)
'''


CONDA_STUB = r'''#!__PYTHON__
import json
import os
import sys

args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "conda", "args": args}) + "\n")

mode = os.environ.get("STUB_CONDA_MODE", "ok")
valid = (
    "name: stub-env\n"
    "channels:\n"
    "  - conda-forge\n"
    "dependencies:\n"
    "  - r-seurat=4.4.0\n"
    "prefix: /stub/env\n"
)
if args != ["env", "export"]:
    sys.stderr.write("stub conda: unexpected args %r\n" % (args,))
    sys.exit(4)
if mode == "fail":
    sys.stderr.write("stub conda: injected failure\n")
    sys.exit(3)
if mode == "partial":
    sys.stdout.write(valid)
    sys.stdout.flush()
    sys.stderr.write("stub conda: wrote partial export then failed\n")
    sys.exit(3)
if mode == "empty":
    sys.exit(0)
if mode == "corrupt":
    sys.stdout.write("this is not a conda env export: [\n")
    sys.exit(0)
if mode == "missing_deps":
    sys.stdout.write("name: stub-env\nchannels:\n  - conda-forge\n")
    sys.exit(0)
if mode == "missing_name":
    sys.stdout.write("dependencies:\n  - r-seurat=4.4.0\n")
    sys.exit(0)
sys.stdout.write(valid)
sys.exit(0)
'''


CP_STUB = r'''#!__PYTHON__
import json
import os
import shutil
import sys

raw = sys.argv[1:]
args = [a for a in raw if a not in ("--", "-f", "-p")]
log = os.environ.get("STUB_CP_LOG")
call_no = 1
if log:
    if os.path.isfile(log):
        with open(log, "r") as fh:
            call_no = len([l for l in fh if l.strip()]) + 1
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "cp", "args": raw, "call": call_no}) + "\n")

mode = os.environ.get("STUB_CP_MODE", "ok")
target = int(os.environ.get("STUB_CP_CALL", "0"))
if mode == "fail_on" and call_no == target:
    sys.stderr.write("stub cp: injected failure on call %d\n" % call_no)
    sys.exit(1)
if mode == "noop_on" and call_no == target:
    sys.exit(0)
if mode == "write_then_fail_on" and call_no == target:
    if len(args) >= 2:
        with open(args[1], "w") as fh:
            fh.write("partial\n")
    sys.stderr.write("stub cp: wrote partial then failed on call %d\n" % call_no)
    sys.exit(1)
if mode == "ok_then_fail_on" and call_no == target:
    if len(args) >= 2:
        shutil.copy(args[0], args[1])
    sys.stderr.write("stub cp: copied then failed on call %d\n" % call_no)
    sys.exit(1)
if mode == "corrupt_on" and call_no == target:
    if len(args) >= 2:
        with open(args[1], "w") as fh:
            fh.write("corrupted copy\n")
    sys.exit(0)
if mode == "race_dir_on" and call_no == target:
    race_dest = os.environ.get("STUB_CP_RACE_DEST")
    if race_dest:
        os.makedirs(race_dest, exist_ok=True)
        with open(os.path.join(race_dest, "raced_marker"), "w") as fh:
            fh.write("raced\n")

if len(args) != 2:
    sys.stderr.write("stub cp: unexpected args %r\n" % (raw,))
    sys.exit(2)
src, dest = args
if os.path.isdir(dest):
    sys.stderr.write("stub cp: destination is a directory: %s\n" % dest)
    sys.exit(1)
shutil.copy(src, dest)
sys.exit(0)
'''


class RuleHarness(object):
    """One throwaway repository copy with stub tools, per test."""

    def __init__(self, prefix="mixscape-branch-"):
        self.root = tempfile.mkdtemp(prefix=prefix)
        self.workdir = os.path.join(self.root, "work")
        os.makedirs(self.workdir)
        shutil.copytree(os.path.join(REPO, "scripts"),
                        os.path.join(self.workdir, "scripts"))
        shutil.copytree(os.path.join(REPO, "test", "fixtures"),
                        os.path.join(self.workdir, "test", "fixtures"))
        self.tmpdir = os.path.join(self.root, "tmpdir")
        os.makedirs(self.tmpdir)
        self.stub_bin = os.path.join(self.root, "stub_bin")
        os.makedirs(self.stub_bin)
        self._write_stub("Rscript", RSCRIPT_STUB)
        self._write_stub("conda", CONDA_STUB)
        self._write_stub("cp", CP_STUB)
        python_wrapper = os.path.join(self.stub_bin, "python")
        with open(python_wrapper, "w") as fh:
            fh.write("#!/bin/sh\nexec %s \"$@\"\n" % shlex.quote(sys.executable))
        os.chmod(python_wrapper, 0o755)
        self.env = os.environ.copy()
        self.env["PATH"] = self.stub_bin + os.pathsep + self.env.get("PATH", "")
        self.env["TMPDIR"] = self.tmpdir
        self.env["STUB_LOG"] = os.path.join(self.root, "stub-calls.log")
        self.env["STUB_CP_LOG"] = os.path.join(self.root, "stub-cp.log")
        self.env["PYTHONDONTWRITEBYTECODE"] = "1"

    def _write_stub(self, name, body):
        path = os.path.join(self.stub_bin, name)
        with open(path, "w") as fh:
            fh.write(body.replace("__PYTHON__", sys.executable))
        os.chmod(path, 0o755)

    def close(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False

    def _render_text(self, text, cfg, sample, inputs, outputs):
        text = text.replace("{sample}", sample)
        for key, value in sorted(cfg.items(), key=lambda kv: -len(kv[0])):
            text = text.replace("{config.%s}" % key, str(value))
        for idx, value in enumerate(inputs):
            text = text.replace("{input[%d]}" % idx, value)
        for idx, value in enumerate(outputs):
            text = text.replace("{output[%d]}" % idx, value)
        text = text.replace("{input}", " ".join(inputs))
        text = text.replace("{output}", " ".join(outputs))
        return text

    def render(self, rule_name, sample="S1", config=None, input_override=None,
               output_override=None):
        with open(MAIN, "r") as handle:
            src = handle.read()
        blocks = cs.rule_blocks(src)
        block = None
        for candidate in blocks:
            if cs.rule_name(candidate) == rule_name:
                block = candidate
                break
        if block is None:
            raise ValueError("unknown rule %s" % rule_name)
        cfg = cs.parse_config(src)
        cfg.update(config or {})
        raw_inputs = _parse_rule_inputs(block)
        inputs = []
        for idx, item in enumerate(raw_inputs):
            if input_override and idx in input_override:
                inputs.append(input_override[idx])
            else:
                inputs.append(self._render_text(item, cfg, sample, [], []))
        raw_outputs = cs.rule_outputs(block)
        outputs = []
        for idx, item in enumerate(raw_outputs):
            if output_override and idx in output_override:
                outputs.append(output_override[idx])
            else:
                outputs.append(self._render_text(item, cfg, sample, inputs, []))
        shell = cs.rule_string(block, "shell")
        script = cs.rule_string(block, "script")
        if shell is not None:
            command = self._render_text(shell, cfg, sample, inputs, outputs)
        elif script is not None:
            rendered = self._render_text(script, cfg, sample, inputs, outputs)
            first = shlex.split(rendered)[0]
            if first.endswith(".R"):
                command = "Rscript " + rendered
            elif first.endswith(".py"):
                command = "python " + rendered
            else:
                raise ValueError("cannot infer interpreter for %s" % rendered)
        else:
            raise ValueError("rule %s has no shell or script" % rule_name)
        return command, outputs, cfg

    def when_enabled(self, rule_name, config=None):
        with open(MAIN, "r") as handle:
            src = handle.read()
        cfg = cs.parse_config(src)
        cfg.update(config or {})
        for block in cs.rule_blocks(src):
            if cs.rule_name(block) != rule_name:
                continue
            cond = cs.rule_when(block)
            if cond is None:
                return True
            import re
            m = re.search(r"config\.([a-z0-9_]+)\s*(!?=)\s*(['\"])(.*?)\3", cond)
            if not m:
                raise ValueError("unsupported when expression: %s" % cond)
            value = str(cfg.get(m.group(1), ""))
            if m.group(2) == "!=":
                return value != m.group(4)
            return value == m.group(4)
        raise ValueError("unknown rule %s" % rule_name)

    def run(self, rule_name, sample="S1", config=None, input_override=None,
            output_override=None, extra_env=None, mutate_workdir=None,
            command_mutator=None):
        if mutate_workdir is not None and getattr(mutate_workdir, "is_command", False):
            command_mutator = mutate_workdir
            mutate_workdir = None
        command, outputs, cfg = self.render(
            rule_name, sample=sample, config=config,
            input_override=input_override, output_override=output_override)
        if command_mutator:
            command = command_mutator(command)
        # Mirror the engine: create declared-output parent directories first.
        for rel in outputs:
            parent = os.path.dirname(os.path.join(self.workdir, rel))
            if parent:
                os.makedirs(parent, exist_ok=True)
        saved = {}
        if mutate_workdir:
            saved = mutate_workdir(self.workdir)
        env = self.env.copy()
        self.run_counter = getattr(self, "run_counter", 0) + 1
        stub_log = os.path.join(self.root, "stub-calls-%d.log" % self.run_counter)
        cp_log = os.path.join(self.root, "stub-cp-%d.log" % self.run_counter)
        env["STUB_LOG"] = stub_log
        env["STUB_CP_LOG"] = cp_log
        if extra_env:
            for key, value in extra_env.items():
                if value is None:
                    env.pop(key, None)
                else:
                    env[key] = str(value)
        try:
            cmd = subprocess.run(
                ["bash", "-c", command], cwd=self.workdir, env=env,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                universal_newlines=True)
        finally:
            for rel, original in saved.items():
                path = os.path.join(self.workdir, rel)
                if original is None:
                    if os.path.exists(path):
                        os.unlink(path)
                else:
                    with open(path, "w") as handle:
                        handle.write(original)
        return RuleResult(rule_name, sample, command, cmd, self.workdir, env,
                          outputs, cmd.returncode, stub_log, cp_log)

    def run_command(self, command, extra_env=None):
        env = self.env.copy()
        self.run_counter = getattr(self, "run_counter", 0) + 1
        stub_log = os.path.join(self.root, "stub-calls-%d.log" % self.run_counter)
        cp_log = os.path.join(self.root, "stub-cp-%d.log" % self.run_counter)
        env["STUB_LOG"] = stub_log
        env["STUB_CP_LOG"] = cp_log
        if extra_env:
            for key, value in extra_env.items():
                if value is None:
                    env.pop(key, None)
                else:
                    env[key] = str(value)
        cmd = subprocess.run(
            ["bash", "-c", command], cwd=self.workdir, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True)
        return RuleResult("raw", None, command, cmd, self.workdir, env, [], cmd.returncode,
                          stub_log, cp_log)

    def path(self, *parts):
        return os.path.join(self.workdir, *parts)

    def tmp_entries(self):
        return sorted(os.listdir(self.tmpdir))

    def hidden_publish_entries(self, directory):
        if not os.path.isdir(directory):
            return []
        return sorted(n for n in os.listdir(directory)
                      if ".publish." in n and n.startswith("."))
