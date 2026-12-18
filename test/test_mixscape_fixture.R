#!/usr/bin/env Rscript
# Real-path regression test for the oxo-flow-mixscape port.
#
# Runs scripts/mixscape.R and scripts/lda.R on the two bundled deterministic
# fixtures and asserts that the real Mixscape/LDA path produces non-empty
# Seurat and CSV outputs. Then verifies fail-closed behavior: no perturbed
# cells, no significant DE genes, and PrepLDA errors must exit nonzero and
# leave no declared outputs (including clearing stale outputs from a prior run).
#
# Requires an R environment with Seurat (e.g. envs/seurat_mixscape.yaml or
# envs/seurat_lda.yaml). Run from anywhere:
#   Rscript test/test_mixscape_fixture.R

args_all <- commandArgs(FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "test/test_mixscape_fixture.R"
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
old_wd <- setwd(root)
on.exit(setwd(old_wd), add = TRUE)

suppressPackageStartupMessages(library(Seurat))
rscript <- file.path(R.home("bin"), "Rscript")

work <- tempfile("mixscape-fixture-")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

fail <- function(...) stop(paste0(...), call. = FALSE)
assert <- function(cond, ...) if (!isTRUE(cond)) fail(...)

run_rule <- function(script, args, expect_success = TRUE, expect_pattern = NULL) {
    out <- suppressWarnings(system2(
        rscript,
        args = shQuote(c(script, args)),
        stdout = TRUE,
        stderr = TRUE
    ))
    status <- attr(out, "status")
    if (is.null(status)) status <- 0L
    text <- paste(out, collapse = "\n")
    if (expect_success) {
        assert(status == 0L, script, " failed with status ", status, ":\n",
               paste(tail(out, 20), collapse = "\n"))
    } else {
        assert(status != 0L, script, " unexpectedly succeeded with status 0:\n",
               paste(tail(out, 20), collapse = "\n"))
    }
    if (!is.null(expect_pattern)) {
        assert(grepl(expect_pattern, text, fixed = FALSE),
               script, " output did not match /", expect_pattern, "/:\n",
               paste(tail(out, 20), collapse = "\n"))
    }
    invisible(list(status = status, output = text))
}

mixscape_args <- function(input, all_object) {
    c(
        input, all_object,
        "SCT", "0", "-", "gRNAcall", "KOcall", "NonTargeting",
        "30", "40", "", "FALSE", "0.1", "", "5", "5", "KO", "10"
    )
}

lda_args <- function(all_object) {
    c(all_object, "SCT", "KOcall", "NonTargeting", "KO", "0.1", "10")
}

declared_lda_outputs <- c(
    "FILTERED_object.rds",
    "FILTERED_metadata.csv",
    "LDA_data.csv",
    "FILTERED_PRTB_data.csv",
    "FILTERED_SCT_data.csv",
    "plots/LDA_UMAP.png"
)

# ---- real Mixscape + LDA path on both fixtures -----------------------------
all_objects <- list()
for (sample_name in c("S1", "S2")) {
    sample_dir <- file.path(work, "mixscape_seurat", sample_name)
    dir.create(file.path(sample_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
    input_path <- file.path("test", "fixtures", "data", paste0(sample_name, ".rds"))
    all_object_path <- file.path(sample_dir, "ALL_object.rds")

    run_rule("scripts/mixscape.R", mixscape_args(input_path, all_object_path))
    all_obj <- readRDS(all_object_path)
    assert(inherits(all_obj, "Seurat"), sample_name, ": ALL_object.rds is not a Seurat object")
    assert(sum(all_obj$mixscape_class.global == "KO", na.rm = TRUE) > 0,
           sample_name, ": fixture produced no KO cells")
    assert(sum(all_obj$mixscape_class.global == "NonTargeting", na.rm = TRUE) > 0,
           sample_name, ": fixture produced no NonTargeting cells")
    all_objects[[sample_name]] <- all_obj

    run_rule("scripts/lda.R", lda_args(all_object_path))
    filtered <- readRDS(file.path(sample_dir, "FILTERED_object.rds"))
    assert(inherits(filtered, "Seurat"),
           sample_name, ": FILTERED_object.rds is not a Seurat object")
    assert(ncol(filtered) > 0, sample_name, ": FILTERED_object.rds has no cells")
    assert("lda" %in% Reductions(filtered),
           sample_name, ": FILTERED_object.rds has no lda reduction")
    emb <- Embeddings(filtered, "lda")
    assert(nrow(emb) == ncol(filtered) && nrow(emb) > 0 && ncol(emb) > 0,
           sample_name, ": lda embedding is empty or mis-sized")
    assert(all(is.finite(emb)), sample_name, ": lda embedding has non-finite values")

    for (rel in c("FILTERED_metadata.csv", "LDA_data.csv",
                  "FILTERED_PRTB_data.csv", "FILTERED_SCT_data.csv")) {
        path <- file.path(sample_dir, rel)
        assert(file.exists(path), sample_name, ": missing ", rel)
        d <- read.csv(path, check.names = FALSE)
        assert(nrow(d) > 0, sample_name, ": ", rel, " is empty")
    }
    meta_rows <- nrow(read.csv(file.path(sample_dir, "FILTERED_metadata.csv"), check.names = FALSE))
    lda_rows <- nrow(read.csv(file.path(sample_dir, "LDA_data.csv"), check.names = FALSE))
    assert(meta_rows == ncol(filtered), sample_name, ": metadata row count mismatch")
    assert(lda_rows == ncol(filtered), sample_name, ": LDA_data row count mismatch")
    plot_path <- file.path(sample_dir, "plots", "LDA_UMAP.png")
    assert(file.exists(plot_path) && file.info(plot_path)$size > 0,
           sample_name, ": LDA_UMAP.png missing or empty")
    cat("real LDA path OK:", sample_name, "cells:", ncol(filtered),
        "lda dims:", paste(dim(emb), collapse = "x"), "\n")
}

# ---- fail-closed: no perturbed cells ---------------------------------------
no_ko_dir <- file.path(work, "fail-no-ko")
dir.create(file.path(no_ko_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
no_ko <- all_objects[["S1"]]
no_ko$mixscape_class.global <- rep("NonTargeting", ncol(no_ko))
no_ko_path <- file.path(no_ko_dir, "ALL_object.rds")
saveRDS(no_ko, no_ko_path)
writeLines("stale", file.path(no_ko_dir, "FILTERED_object.rds"))
run_rule("scripts/lda.R", lda_args(no_ko_path),
         expect_success = FALSE, expect_pattern = "no perturbed cells")
for (rel in declared_lda_outputs) {
    assert(!file.exists(file.path(no_ko_dir, rel)),
           "no-KO failure left stale/empty output ", rel)
}
cat("fail-closed OK: no perturbed cells\n")

# ---- fail-closed: no significant DE genes ----------------------------------
no_de_dir <- file.path(work, "fail-no-de")
dir.create(file.path(no_de_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
no_de <- all_objects[["S1"]]
no_de$KOcall <- rep("NonTargeting", ncol(no_de))
no_de_path <- file.path(no_de_dir, "ALL_object.rds")
saveRDS(no_de, no_de_path)
writeLines("stale", file.path(no_de_dir, "FILTERED_object.rds"))
run_rule("scripts/lda.R", lda_args(no_de_path),
         expect_success = FALSE, expect_pattern = "PrepLDA produced no perturbation projections")
for (rel in declared_lda_outputs) {
    assert(!file.exists(file.path(no_de_dir, rel)),
           "no-DE failure left stale/empty output ", rel)
}
cat("fail-closed OK: no significant DE genes\n")

# ---- fail-closed: PrepLDA error is not swallowed ---------------------------
prep_error_dir <- file.path(work, "fail-preplda")
dir.create(file.path(prep_error_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
prep_error <- all_objects[["S1"]]
prep_error[["PRTB"]] <- NULL
prep_error_path <- file.path(prep_error_dir, "ALL_object.rds")
saveRDS(prep_error, prep_error_path)
writeLines("stale", file.path(prep_error_dir, "FILTERED_object.rds"))
run_rule("scripts/lda.R", lda_args(prep_error_path),
         expect_success = FALSE, expect_pattern = "PRTB")
for (rel in declared_lda_outputs) {
    assert(!file.exists(file.path(prep_error_dir, rel)),
           "PrepLDA error left stale/empty output ", rel)
}
cat("fail-closed OK: PrepLDA error\n")

cat("mixscape fixture integration test PASS\n")
