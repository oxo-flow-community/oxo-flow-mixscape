# oxo-flow-mixscape — Pooled CRISPR perturbation analysis with Seurat Mixscape

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-mixscape/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-mixscape/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`epigen/mixscape_seurat`](https://github.com/epigen/mixscape_seurat) @ `v2.0.3` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

This workflow runs perturbation analyses of pooled (multimodal) CRISPR screens
with scRNA-seq read-out (scCRISPR-seq, CROP-seq, Perturb-seq), powered by the
R package [Seurat's](https://satijalab.org/seurat/index.html) method
[Mixscape](https://satijalab.org/seurat/articles/mixscape_vignette.html).

Starting from one processed Seurat object per sample, it calculates local
perturbation signatures (`CalcPerturbSig`), classifies perturbed vs.
non-perturbed cells (`RunMixscape`), analyzes perturbation responses with
Linear Discriminant Analysis (`MixscapeLDA`) and UMAP, produces the
visualization suite (classification statistics, perturbation-score density
plots, posterior-probability violin plots, optional antibody-expression
violin plots), and exports the reproducibility artifacts (conda envs, runtime
config, annotation file).

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.12.0**. The recommended way is the prebuilt release
binary (Linux x86_64):

```bash
curl -fL -o oxo-flow.tar.gz https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively, conda users can install the CLI with
`conda install -c bioconda oxo-flow-cli` — note that the conda package may lag
behind the releases; other platform binaries are available on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-mixscape.git
```

### 3. Requirements

**Input data (you provide):**

- One processed Seurat object per sample, as `<data_dir>/<sample>.rds` (e.g.
  `data_dir=/path/to/your/data` containing `S1.rds`, `S2.rds`, …). The
  workflow expects already normalized/integrated objects — QC, normalization
  and integration run upstream of this workflow (see the Fidelity section).
  The assay analysed is the `assay` config value: the default `"SCT"`
  matches the upstream default (upstream Mixscape consumes
  SCTransform-normalized objects — `make_fixtures.R` generates the
  bundled fixtures that way); set `assay = "RNA"` when your objects only
  carry a plain RNA assay.
- An annotation CSV (`annotation=...`) with at least `name` and `data`
  columns mapping each sample name to its object path (default
  `test/fixtures/annotation.csv`).
- Optional: a 10X `Antibody_Capture` assay named `AB` if you want the
  antibody-expression violin plots (`antibody_capture` config; set to `""`
  to disable). When configured, the gated `visualize_antibody` rule runs and
  declares `plots/{antibody_capture}_expression` as its output.

**Compute:**

- The `mixscape` rule needs up to 8 CPUs (upstream `8 * threads`) and
  32000 MB (32 GB) of memory; `lda`, `visualize`, and the gated
  `visualize_antibody` rule need 1 CPU and 32 GB each (upstream `threads`);
  the export rules need 1 CPU and 1 GB. Use `oxo-flow run -j N` to control
  parallelism.

**Tool delivery:**

- Tools run in conda environments with pinned versions declared in
  `main.oxoflow` — `envs/seurat_mixscape.yaml` and `envs/seurat_lda.yaml`
  (r-seurat 4.4.0, r-seuratobject 4.1.4, r-matrix 1.6_5, r-irlba, r-mixtools,
  r-ggplot2, r-scales, r-patchwork, r-data.table) and `envs/config_export.yaml`
  (pyyaml 6.0.1). Conda (or mamba) must be available at runtime; the
  `env_export_*` rules additionally require a `conda` binary on PATH.

## Usage

```bash
# 1. install oxo-flow (see Requirements)
# 2. prepare data: one processed Seurat .rds per sample, named
#    <data_dir>/<sample>.rds  (see test/fixtures/data/ and annotation.csv)
# 3. preview the plan (defaults point at the fixtures)
oxo-flow dry-run main.oxoflow
# 4. run on your own data
oxo-flow run main.oxoflow -j 8 data_dir=/path/to/your/data annotation=/path/to/your_annotation.csv
# 5. run a subset
oxo-flow run main.oxoflow -t visualize --samples first:2
```

All upstream knobs are exposed as `[config]` keys in `main.oxoflow`
(resources, annotation, data_dir, result_path, project_name, the
`CalcPerturbSig` / `RunMixscape` / `MixscapeLDA` parameters and
`antibody_capture`) and can be overridden on the command line as `key=value`.
Results land under `{config.result_path}/mixscape_seurat/` with the upstream
file names; the `config_export` rule writes the effective runtime
configuration (including CLI overrides) to
`configs/<project_name>_config.yaml`.

## Source

Ported from **[epigen/mixscape_seurat](https://github.com/epigen/mixscape_seurat)** @
`v2.0.3` (MIT, sha `bcf72d5769e2fc7246ba9813892fb438288b6160`). Created
2026-08-15; this workflow may lag behind upstream releases. Full upstream
attribution in [NOTICE.md](NOTICE.md).

## Fidelity

Default-parameters main execution path only. The upstream annotation CSV maps
each sample name to the path of its processed Seurat object; the port reads
the same per-sample `.rds` inputs from `{config.data_dir}/{sample}.rds` and
writes all results under `{config.result_path}/mixscape_seurat/` with the
upstream file names. The port exposes 8 rules (upstream DAG: 7 rules): the
optional antibody-expression block of upstream `visualize` is split into the
gated `visualize_antibody` rule so its conditional output directory is
declared and cleaned like every other rule output; it is skipped by default
(`antibody_capture = ""`).

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| `mixscape` | `mixscape` | Seurat 4.4.0 (r-seurat) | identical R script logic (CalcPerturbSig, RunMixscape, stats plots, ALL_* outputs); `snakemake@` I/O/config access replaced with CLI args. Threads 8 = upstream `8 * threads` (threads=1), mem 32000 MB. Rule-scoped outputs (including `ALL_stats.txt` and `plots/stats`) are cleared before every run so failed reruns or changed gene sets cannot leave stale files. |
| `lda` | `lda` | Seurat 4.4.0 (r-seurat) | same LDA/UMAP/FILTERED_* outputs via `PrepLDA`/`RunLDA` (with `lfc_th` forwarded; supports 1-D LDA for single perturbations). Fail-closed: missing perturbed/non-targeting cells, fewer than `npcs+1` significant DE genes, or `PrepLDA`/`RunLDA` errors exit nonzero after clearing stale outputs rather than writing empty placeholder results (upstream has no empty-result path either). |
| `visualize` | `visualize` | Seurat 4.4.0 (r-seurat) | identical R script logic for PerturbScore and PosteriorProbability plots. `plots/PerturbScore` and `plots/PosteriorProbability` are cleared before every run; stale `*_expression` directories from a previous capture configuration are removed while the active capture is left to its gated rule. |
| `visualize` (optional antibody block) | `visualize_antibody` | Seurat 4.4.0 (r-seurat) | gated by `when = 'config.antibody_capture != ""'`; produces the same `plots/{Antibody_Capture}_expression` violin plots, now a declared rule output cleared before every run. Skipped when `antibody_capture` is empty (port default). |
| `env_export` | `env_export_mixscape`, `env_export_lda` | conda (user's install) | upstream's single rule with an `{env}` wildcard split into two explicit rules (environments cannot be wildcarded); `conda env export > {output}` verbatim. `conda` itself is unpinned, exactly as upstream. The export is a snapshot of the host-resolved environment (builds/URLs included), so it varies by resolver/host rather than being a portable lockfile. |
| `config_export` | `config_export` | pyyaml 6.0.1 | upstream `run:` block (`yaml.dump(config)`) ported to `scripts/export_config.py`; runtime config values passed as CLI args. pyyaml pinned at port time (2026-08-15) — upstream relied on the unpinned Snakemake runtime env. |
| `annot_export` | `annot_export` | — | `cp {input} {output}` verbatim. |
| `all` (target) | — | — | not ported: oxo-flow's target is implicit (all rules are targets). |
| demultiplexing | — | — | not ported: not present at v2.0.3 — the Snakefile includes only `common`/`mixscape`/`visualize`/`envs_export` (DAG: 7 rules); pre-processing lives in the separate [epigen/scrnaseq_processing_seurat](https://github.com/epigen/scrnaseq_processing_seurat) module (upstream README §Resources). |
| scdna | — | — | not ported: not present at v2.0.3 (zero references in the repo); single-cell DNA is a separate MrBiomics recipe domain, not a mixscape_seurat module. |
| normalization (QC/normalization/integration) | — | — | not ported: no QC/normalization/integration rule at v2.0.3; the input is a processed Seurat object (upstream delegates processing to `scrnaseq_processing_seurat`). The in-script `NormalizeData` fallbacks (`mixscape.R`, `visualize.R`, `visualize_antibody.R`) are ported. |
| differential_test (perturbation DE) | — | — | not ported: no DE rule at v2.0.3; the per-gene DE runs inside `Seurat::RunMixscape` (`min_de_genes` / `lfc_th` config, both ported); the separate downstream DE module is [epigen/dea_seurat](https://github.com/epigen/dea_seurat). |

Other deviations: (1) sample input paths come from the `{config.data_dir}`
convention instead of per-row CSV paths — the annotation CSV is retained as
the reproducibility artifact (copied by `annot_export`); (2) the upstream
nested config keys (`CalcPerturbSig.*`, `RunMixscape.*`, `MixscapeLDA.npcs`,
`Antibody_Capture`) are flattened in `[config]` — values identical; defaults
identical except `antibody_capture` (port default `""` = disabled, because the
bundled fixtures carry no CITE-seq assay; upstream default `"AB"` — set
`antibody_capture = "AB"` for the upstream behavior); (3) `test/fixtures/*.rds` are tiny synthetic Seurat objects generated with the pinned Seurat 4.4.0 environment by `test/fixtures/make_fixtures.R`; they carry a 20-gene STAT1 signature so the real `mixscape`, `lda`, and `visualize` paths (including non-empty `FILTERED_*` outputs, a real `FILTERED_object.rds`, and per-gene plots) are exercised deterministically. They validate the pipeline path only and are not biological benchmarks; (4) the `snakemake@` object access in the R scripts is
replaced with positional CLI args (the ported scripts document the arg
order); (5) a commented-out draft plotting block in upstream `mixscape.R`
was dropped; (6) the conditional antibody-expression block of upstream
`visualize` is split into the gated `visualize_antibody` rule so its output
directory is declared, and `visualize.R` removes stale `*_expression`
directories when the configured capture changes or is disabled.

### Real data limitations

The `lda` rule assumes each sample contains both a perturbed class
(`prtb_type`, default `KO`) with enough cells and non-targeting cells, and that
at least one perturbation yields at least `lda_npcs + 1` significant DE genes
at `lfc_th`. Real screens that are underpowered or classified with no perturbed
cells cannot produce an LDA projection: the workflow fails the `lda` rule with a
diagnostic (nonzero exit) rather than emitting empty `FILTERED_*` files. Lower
`lfc_th`/`lda_npcs` or supply appropriately processed data. The bundled
fixtures are synthetic and validate only that the real Mixscape/LDA codepath
runs end-to-end.

## Test

```bash
bash test/run.sh   # validate + lint + dry-run + debug + offline regression checks
```

`test/check_static.py` (stdlib-only Python 3.6+) adds offline assertions for
metadata/scope consistency, config and script-argument expansion, the gated
`visualize_antibody` branch, fixture integrity (Seurat object
metadata/guides/assay), env pin coverage, and fail-closed output handling.
When an R environment with Seurat is available, `test/run.sh` also runs
`test/test_cleanup.R` (cleanup helpers) and `test/test_mixscape_fixture.R`,
which executes the real `mixscape.R`, `lda.R`, `visualize.R`, and
`visualize_antibody.R` scripts on the deterministic fixtures and asserts
numeric/categorical outputs (classification counts, finite PRTB values and LDA
embeddings, plot files) including the mixed KO/NP PlotPerturbScore branch,
fail-closed failure paths, and stale-output cleanup after changed
gene/capture configurations. CI creates the pinned Seurat
4.4.0 R environment from `envs/seurat_mixscape.yaml` so these real R tests run
explicitly and are not skipped.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. The upstream
`epigen/mixscape_seurat` workflow is MIT — see [NOTICE.md](NOTICE.md) and
[LICENSE.upstream](LICENSE.upstream).
