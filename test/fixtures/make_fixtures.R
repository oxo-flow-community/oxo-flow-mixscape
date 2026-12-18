#!/usr/bin/env Rscript
# Generate the tiny Seurat fixture objects used by the oxo-flow mixscape port.
# The fixtures are real, minimal Seurat objects of the same format as the
# upstream workflow's input (a processed per-sample Seurat object with
# gRNAcall/KOcall metadata columns), sized so the dry-run is deterministic
# on CI without downloading real perturbation screens.
#
# Each fixture deliberately contains a 20-gene STAT1 perturbation signature
# so RunMixscape classifies perturbed cells and PrepLDA finds enough
# significant DE genes to exercise the real Mixscape LDA path at the default
# lfc_th=0.1 and lda_npcs=10 (requires >= npcs+1 = 11 genes). The synthetic
# data validate the pipeline path only; they are not biological benchmarks.
#
# Usage: Rscript make_fixtures.R <outdir>   (default: test/fixtures/data)
# Regenerate with the pinned Seurat 4.4.0 environment (envs/seurat_mixscape.yaml).
suppressMessages(library(Seurat))

outdir <- commandArgs(TRUE)[1]
if (is.na(outdir)) outdir <- "test/fixtures/data"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

make_fixture <- function(sample_name, outdir, seed) {
    set.seed(seed)
    n_genes <- 60
    n_cells <- 100  # every class needs comfortable headroom over n_neighbors=30
    # Gene-varying Poisson means (0.5..20) keep SCTransform/RunPCA stable;
    # the perturbation markers are held at low baseline so their normalized
    # log-fold change is not compressed by SCTransform's library-size scaling.
    gene_means <- runif(n_genes, 0.5, 20)
    marker_genes <- 3:22
    gene_means[marker_genes] <- 1.5
    counts <- matrix(rpois(n_genes * n_cells, lambda = rep(gene_means, n_cells)),
                     nrow = n_genes, ncol = n_cells)
    counts[1, ] <- counts[1, ] + rpois(n_cells, lambda = 15)   # marker 1
    counts[2, ] <- counts[2, ] + rpois(n_cells, lambda = 15)   # marker 2
    rownames(counts) <- sprintf("GENE%02d", seq_len(n_genes))
    colnames(counts) <- sprintf("%s_CELL%02d", sample_name, seq_len(n_cells))
    # metadata columns the Mixscape workflow reads (gRNAcall / KOcall)
    guides <- c(sprintf("STAT1-%d", 1:3), "NonTargeting")
    # >=35 NonTargeting cells: CalcPerturbSig's nn2 needs more NT cells
    # than n_neighbors=30.
    gRNAcall <- c(rep("NonTargeting", n_cells %/% 2),
                   sample(guides[1:3], n_cells - n_cells %/% 2, replace = TRUE))
    # Strong perturbation signature on STAT1 cells: 20 low-baseline genes get
    # a large extra count module so CalcPerturbSig has real signal, RunMixscape
    # classifies KO cells, and PrepLDA yields a non-empty projection list.
    stat1_cells <- which(gRNAcall != "NonTargeting")
    counts[marker_genes, stat1_cells] <- counts[marker_genes, stat1_cells] +
        matrix(rpois(length(marker_genes) * length(stat1_cells), lambda = 300),
               nrow = length(marker_genes), ncol = length(stat1_cells))
    obj <- CreateSeuratObject(counts = counts, project = sample_name)
    obj$gRNAcall <- gRNAcall
    obj$KOcall <- ifelse(gRNAcall == "NonTargeting", "NonTargeting", "STAT1")
    # Upstream (nf-core scrnaseq) feeds Mixscape SCTransform-normalized
    # objects (DefaultAssay = "SCT"); the fixture mirrors that contract.
    obj <- SCTransform(obj, verbose = FALSE)
    saveRDS(obj, file.path(outdir, paste0(sample_name, ".rds")))
}

# Deterministic per-sample seeds; both samples must exercise the real LDA path.
make_fixture("S1", outdir, 42)
make_fixture("S2", outdir, 43)
cat("wrote:", list.files(outdir, pattern = "\\.rds$"), "\n")
