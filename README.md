# oxo-flow-mixscape — Pooled CRISPR perturbation analysis with Seurat Mixscape

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mixscape-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-mixscape/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-mixscape/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Port of [`epigen/mixscape_seurat`](https://github.com/epigen/mixscape_seurat) @ `v2.0.3` — same tools and pinned versions; see [Fidelity](#fidelity) for the documented differences. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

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

Requires **oxo-flow >= 0.38.0** (`min_version` in `main.oxoflow`); tested
with **v0.38.0**, which is pinned (versioned asset + SHA-256) in CI and in
the install command below.

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.38.0
```

Alternatively, conda users can install the CLI with
`conda install -c bioconda oxo-flow-cli` — note that the conda package may lag
behind the releases; verify `oxo-flow --version` is >= 0.38.0. Other platform
binaries are available on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-mixscape.git
cd oxo-flow-mixscape
```

Run commands from the repository root: `data_dir`, `annotation`, `result_path`
and fixture paths are relative to the working directory by default.

### 3. Requirements

**Input data (you provide):**

- One processed Seurat object per sample, as `<data_dir>/<sample>.rds` (e.g.
  `data_dir=/path/to/your/data` containing `mySampleA.rds`,
  `mySampleB.rds`, …). The sample names come from the `[[sample_groups]]`
  block in `main.oxoflow` (default `["S1", "S2"]`); **edit that list** to
  match your `.rds` file stems. The workflow expects already
  normalized/integrated objects — QC, normalization and integration run
  upstream of this workflow (see [Fidelity](#fidelity)).
- The annotated docs/export CSV (`annotation=...`, default
  `test/fixtures/annotation.csv`, columns `name,data`) is copied by
  `annot_export` as a provenance record. Input paths are resolved from
  `{config.data_dir}/{sample}.rds`, **not** from this CSV; update it to match
  your samples if you want the exported record to reflect your run.
- The assay analysed is the `assay` config value: the default `"SCT"`
  matches the upstream default (upstream Mixscape consumes
  SCTransform-normalized objects — `make_fixtures.R` generates the
  bundled fixtures that way); set `assay = "RNA"` when your objects only
  carry a plain RNA assay.
- Optional: a 10X `Antibody_Capture` assay named `AB` if you want the
  antibody-expression violin plots (`antibody_capture` config; set to `""`
  to disable). When configured, the gated `visualize_antibody` rule runs and
  declares `plots/{antibody_capture}_expression` as its output.

**Input object contract (metadata/assay requirements):**

| Item | Expected in the Seurat object | Config key (default) |
|---|---|---|
| Assay | An assay named by `assay`, with counts/data slots (scale.data is created automatically if empty). `"SCT"` for SCTransform objects or `"RNA"` for plain RNA. | `assay` (`"SCT"`) |
| Perturbation/gene labels | Per-cell metadata column holding the target gene name for perturbed cells and the non-targeting label for controls, e.g. `STAT1` and `NonTargeting`. | `gene_col` (`"KOcall"`), `nt_term` (`"NonTargeting"`) |
| Guide labels | Per-cell metadata column holding the guide call, e.g. `STAT1-1`, `STAT1-2`, `NonTargeting`. `-` separates the target gene from the guide number in the stats plots; adjust if your guide IDs use another separator (e.g. `STAT1_1` -> `grna_split_symbol = "_"`). | `grna_col` (`"gRNAcall"`), `grna_split_symbol` (`"-"`) |
| Perturbed class name | Mixscape `prtb_type` label in the classification results (`KO`). | `prtb_type` (`"KO"`) |
| Optional split columns | Metadata column(s) for `CalcPerturbSig`/`RunMixscape` `split.by`; leave empty for no split. | `cps_split_by_col`, `mixscape_split_by_col` (`""`) |
| Optional antibody assay | A 10X feature-barcode antibody assay (e.g. `"AB"`) when `antibody_capture` is non-empty; otherwise the antibody plots are skipped. | `antibody_capture` (`""`; upstream default `"AB"`) |
| Cell counts | Enough non-targeting cells for the perturbation-signature neighbours (`n_neighbors` default 30; the fixture uses >=35) and perturbed cells, plus at least one perturbation with `lda_npcs + 1` (default 11) significant DE genes at `lfc_th`. | `n_neighbors`, `lda_npcs`, `lfc_th` |

Missing columns/assay fail inside Seurat with an error; see
[Troubleshooting](#troubleshooting).

**Compute:**

- The `mixscape` rule needs up to 8 CPUs (upstream `8 * threads`) and
  32000 MB (32 GB) of memory; `lda`, `visualize`, and the gated
  `visualize_antibody` rule need 1 CPU and 32 GB each (upstream `threads`);
  the export rules need 1 CPU and 1 GB. `-j` controls parallel rules, so peak
  memory is roughly `-j × 32 GB` (for example `-j 8` can request ~256 GB);
  choose `-j` to fit the host, or lower `[rules.resources] memory` in
  `main.oxoflow` if your data tolerate less.

**Tool delivery:**

- Tools run in conda environments with pinned versions declared in
  `main.oxoflow` — `envs/seurat_mixscape.yaml` and `envs/seurat_lda.yaml`
  (r-seurat 4.4.0, r-seuratobject 4.1.4, r-matrix 1.6_5, r-irlba, r-mixtools,
  r-ggplot2, r-scales, r-patchwork, r-data.table) and `envs/config_export.yaml`
  (pyyaml 6.0.1). Conda (or mamba) must be available at runtime; the
  `env_export_*` rules additionally require a `conda` binary on PATH.

## Usage

### Bundled demo

```bash
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 2    # defaults point at the bundled S1/S2 fixtures
# run a subset of rules/samples
oxo-flow run main.oxoflow -t visualize --samples first:2
```

### Running on your own data

1. Put one processed Seurat object per sample at `<data_dir>/<sample>.rds`
   and make sure each object has the configured assay and metadata columns
   (`gRNAcall`/`KOcall` by default; see the
   [input object contract](#3-requirements)).
2. Edit `[[sample_groups]]` in `main.oxoflow` to your sample IDs (the `.rds`
   file stems). This is the sample fan-out; the annotation CSV does not
   create or rename samples:

   ```toml
   [[sample_groups]]
   name = "cohort"
   samples = ["mySampleA", "mySampleB"]
   ```

3. Set `[config]` values for your data — at minimum `data_dir`, `assay`
   (`"SCT"` or `"RNA"`), and any remapped metadata columns
   (`grna_col`/`gene_col`/`nt_term`/`grna_split_symbol`); set `result_path`
   if you do not want results under `results/`. Update
   `config/annotation.csv` to match your samples for a faithful exported
   provenance copy (it is not used to resolve inputs).
4. Validate, preview and run:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow data_dir=/path/to/your/data result_path=results
   oxo-flow run main.oxoflow -j 2 data_dir=/path/to/your/data result_path=results project_name=my_project
   ```

### Configuration defaults and units

All upstream knobs are exposed as `[config]` keys in `main.oxoflow` and can
be overridden on the command line as `key=value` (or `--arg key=value`).
Values are passed to the R scripts as strings (matching upstream's YAML
values), so keep quotes around numeric/boolean values as shipped.

| Key | Default | Unit / meaning |
|---|---|---|
| `mem`, `threads` | `"32000"`, `"1"` | Recorded upstream defaults (memory MB, upstream threads). Actual rule resources are `mixscape` 8 threads / 32000M; `lda`, `visualize`, `visualize_antibody` 1 thread / 32000M; exports 1 thread / 1000M. |
| `annotation` | `test/fixtures/annotation.csv` | Documentation/provenance CSV copied by `annot_export`; not used to resolve input paths. |
| `result_path` | `results` | Output root; results land under `{result_path}/mixscape_seurat/`. |
| `project_name` | `myCROPseq` | Names the exported config (`configs/{project_name}_config.yaml`) and annotation copy (`..._annot.csv`). |
| `data_dir` | `test/fixtures/data` | Directory containing per-sample `{sample}.rds` objects. |
| `assay` | `"SCT"` | Seurat assay to analyse; use `"RNA"` for plain RNA objects. Must exist in the object. |
| `variable_features_only` | `"0"` | `"1"` = use only variable features; `"0"` = all features. |
| `grna_split_symbol` | `"-"` | Separator between target gene and guide number in `gRNAcall`/guide IDs (e.g. `STAT1-3` -> gene `STAT1`, guide `3`). |
| `grna_col` | `"gRNAcall"` | Metadata column holding guide calls. |
| `gene_col` | `"KOcall"` | Metadata column holding perturbation/target-gene calls. |
| `nt_term` | `"NonTargeting"` | Non-targeting label in `gene_col`/`grna_col`. |
| `n_neighbors` | `"30"` | Neighbours used by `CalcPerturbSig`; each sample needs more non-targeting cells than this (e.g. >=35 in the fixture). |
| `ndims` | `"40"` | Number of PCA dimensions used for perturbation signatures. |
| `cps_split_by_col`, `mixscape_split_by_col` | `""`, `""` | Optional metadata column names to split `CalcPerturbSig` / `RunMixscape`; empty = no split. |
| `fine_mode` | `"FALSE"` | `RunMixscape` fine mode (`"TRUE"`/`"FALSE"`; fine mode labels use `grna_col`). |
| `lfc_th` | `"0.1"` | Log fold-change threshold for Mixscape DE (`RunMixscape`) and `PrepLDA` (`lda`). |
| `min_de_genes`, `min_cells` | `"5"`, `"5"` | Minimum DE genes and minimum cells per perturbation class in `RunMixscape`. |
| `prtb_type` | `"KO"` | Perturbed class label (`RunMixscape` / `lda`). |
| `lda_npcs` | `"10"` | Number of LDA components; `PrepLDA` requires at least `lda_npcs + 1` significant DE genes. |
| `antibody_capture` | `""` | 10X antibody assay name for the gated `visualize_antibody` rule; empty disables it. Upstream default `"AB"`; the bundled fixtures have no CITE-seq assay, so the port ships it disabled. |

### Outputs

Results land under `{config.result_path}/mixscape_seurat/` (default
`results/mixscape_seurat/`) with the upstream file names:

```text
results/mixscape_seurat/
├── {sample}/
│   ├── ALL_object.rds                  Seurat object after Mixscape (PRTB assay + mixscape_class)
│   ├── ALL_metadata.csv                per-cell metadata incl. mixscape_class.global (KO / NP / NonTargeting)
│   ├── ALL_stats.txt                   Mixscape class statistics
│   ├── ALL_PRTB_data.csv               per-cell perturbation signature matrix (PRTB assay data)
│   ├── mixscape_stats.csv              per-guide classification proportions
│   ├── plots/stats/{gene}.png          per-target-gene classification bar plots
│   ├── FILTERED_object.rds             perturbed + non-targeting subset after LDA
│   ├── FILTERED_metadata.csv           per-cell metadata with LDA/UMAP coordinates
│   ├── FILTERED_stats.txt              filtered class statistics
│   ├── LDA_data.csv                    LDA embedding coordinates
│   ├── FILTERED_{assay}_data.csv       filtered assay expression matrix
│   ├── FILTERED_PRTB_data.csv          filtered perturbation-signature matrix
│   ├── plots/LDA_UMAP.png              LDA UMAP projection
│   ├── plots/PerturbScore/             per-gene perturbation-score density plots
│   ├── plots/PosteriorProbability/     per-gene posterior-probability violin plots
│   └── plots/{antibody_capture}_expression/   optional antibody-expression violins (only when enabled)
├── configs/{project_name}_config.yaml  runtime-effective configuration (incl. CLI overrides)
├── configs/{project_name}_annot.csv    copy of config/annotation.csv (documentation/provenance)
└── envs/{seurat_mixscape,seurat_lda}.yaml   resolved conda environment snapshots
```

**How to inspect results.** Start with `{sample}/ALL_metadata.csv` (per-cell
`mixscape_class.global`, `KO`/`NP`/`NonTargeting` counts),
`{sample}/mixscape_stats.csv` (per-guide classification percentages) and
`{sample}/plots/stats/` bar plots. For the perturbed subset, check
`{sample}/FILTERED_object.rds` / `FILTERED_metadata.csv`,
`{sample}/LDA_data.csv` and `{sample}/plots/LDA_UMAP.png`, plus the
`plots/PerturbScore/` and `plots/PosteriorProbability/` directories.
Expected outputs are non-empty tables/objects; the gated antibody directory
appears only when `antibody_capture` is set to an assay present in the
objects. The workflow clears rule-scoped outputs before each run, so stale
files from a previous gene/capture configuration do not survive.

### Troubleshooting

| Symptom | Cause / fix |
|---|---|
| Seurat error that the assay does not exist / assay not found | The object lacks the configured assay. Set `assay = "RNA"` (or your assay's name) to match the object, or provide SCTransform-normalized objects for `"SCT"`. |
| Error about a missing metadata column (e.g. `gRNAcall`, `KOcall`) | The object does not carry the default metadata columns. Add them or remap `grna_col` / `gene_col` / `nt_term` to your column names and labels. |
| `lda` stops with "no perturbed cells" or "no non-targeting cells" | `RunMixscape` classified none of the requested class (`prtb_type`, default `KO`) or the non-targeting label (`nt_term`) is absent. Check `gene_col`/`nt_term` values, that the object has both perturbed and non-targeting cells, and the `mixscape_stats.csv` / `ALL_metadata.csv` classes. |
| `lack of sufficient DE genes` / LDA projection failure | `PrepLDA` needs at least `lda_npcs + 1` significant DE genes at `lfc_th` for a perturbation. Lower `lda_npcs` or `lfc_th`, or supply a screen with stronger/more cells; the rule fails closed rather than writing empty outputs. |
| `CalcPerturbSig` fails or perturbation signatures look wrong | Ensure there are more non-targeting cells than `n_neighbors` (default 30; the fixture has >=35); lower `n_neighbors` only if appropriate. |
| Guide numbers/target genes missing in stats plots | `grna_split_symbol` must match your guide naming (default `-`: `STAT1-3` -> gene `STAT1`, guide `3`). Set it to your separator (e.g. `_`). |
| Antibody-expression plots are missing | `antibody_capture` is empty by default (disabled). Set it to the 10X antibody assay name present in your objects (e.g. `AB`) to run `visualize_antibody`; otherwise it stays skipped. |
| Run is killed / OOMs | Per-rule default is 32 GB and `-j` multiplies it (`-j 8` ≈ 256 GB). Lower `-j` or lower the rule `memory` in `main.oxoflow` if appropriate. |
| Conda/Seurat environment error or `env_export` fails | Keep `conda` or `mamba` on `PATH`; tools run in the pinned `envs/seurat_mixscape.yaml` / `seurat_lda.yaml` environments and `env_export_*` shells invoke `conda env export`. |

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
