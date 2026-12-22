#!/usr/bin/env Rscript
# Real-path regression test for the oxo-flow-mixscape port.
#
# Runs scripts/mixscape.R, scripts/lda.R, scripts/visualize.R and
# scripts/visualize_antibody.R on deterministic fixtures. Asserts numeric and
# categorical outputs (classification counts/posterior probabilities, finite
# PRTB values, separating LDA embeddings, plot files), fail-closed behavior
# (no perturbed cells, no significant DE genes, PrepLDA errors, missing
# antibody assay), and stale-output cleanup on changed-genes/capture reruns
# and failure injection.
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
    "FILTERED_stats.txt",
    "LDA_data.csv",
    "FILTERED_PRTB_data.csv",
    "FILTERED_SCT_data.csv",
    "plots/LDA_UMAP.png"
)

seed_stale_lda_outputs <- function(dir) {
    dir.create(file.path(dir, "plots"), recursive = TRUE, showWarnings = FALSE)
    for (rel in declared_lda_outputs) {
        writeLines("stale", file.path(dir, rel))
    }
}
# (used by the fail-closed branch tests below to seed every declared output)

declared_mixscape_outputs <- c(
    "ALL_object.rds",
    "ALL_metadata.csv",
    "ALL_stats.txt",
    "ALL_PRTB_data.csv",
    "mixscape_stats.csv",
    "plots/stats"
)

expected_guide_counts <- list(
    S1 = c("STAT1-1" = 15L, "STAT1-2" = 17L, "STAT1-3" = 18L),
    S2 = c("STAT1-1" = 17L, "STAT1-2" = 17L, "STAT1-3" = 16L)
)

visualize_args <- function(input, gene_col = "KOcall", nt_term = "NonTargeting",
                           prtb_type = "KO", cps_split = "",
                           mixscape_split = "", antibody_capture = "") {
    c(input, gene_col, nt_term, prtb_type, cps_split, mixscape_split,
      antibody_capture)
}

visualize_antibody_args <- function(input, gene_col = "KOcall",
                                    nt_term = "NonTargeting",
                                    antibody_capture = "AB") {
    c(input, gene_col, nt_term, antibody_capture)
}

plot_files <- function(path, pattern = "\\.png$") {
    if (!dir.exists(path)) return(character(0))
    list.files(path, pattern = pattern, full.names = TRUE, recursive = TRUE)
}

# ---- real Mixscape + LDA + visualize path on both fixtures ----------------
all_objects <- list()
for (sample_name in c("S1", "S2")) {
    sample_dir <- file.path(work, "mixscape_seurat", sample_name)
    dir.create(file.path(sample_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
    input_path <- file.path("test", "fixtures", "data", paste0(sample_name, ".rds"))
    all_object_path <- file.path(sample_dir, "ALL_object.rds")

    run_rule("scripts/mixscape.R", mixscape_args(input_path, all_object_path))
    all_obj <- readRDS(all_object_path)
    assert(inherits(all_obj, "Seurat"), sample_name, ": ALL_object.rds is not a Seurat object")
    assert(ncol(all_obj) == 100L, sample_name, ": expected 100 fixture cells")
    global_counts <- table(all_obj$mixscape_class.global)
    assert(global_counts[["KO"]] == 50L && global_counts[["NonTargeting"]] == 50L,
           sample_name, ": expected 50 KO / 50 NonTargeting cells, got ",
           paste(names(global_counts), global_counts, collapse = " "))
    assert(all(all_obj$mixscape_class_p_ko %in% c(0, 1)),
           sample_name, ": posterior probabilities should separate fixture classes as 0/1")
    prtb <- GetAssayData(all_obj, slot = "data", assay = "PRTB")
    assert(nrow(prtb) == 60L && ncol(prtb) == 100L,
           sample_name, ": PRTB assay has unexpected dimensions")
    assert(all(is.finite(prtb)), sample_name, ": PRTB contains non-finite values")
    assert(mean(prtb[, all_obj$mixscape_class.global == "KO"]) >
           mean(prtb[, all_obj$mixscape_class.global == "NonTargeting"]),
           sample_name, ": KO cells should have higher mean PRTB values")
    assert(max(prtb) > 1 && min(prtb) < 0 && min(prtb) > -5,
           sample_name, ": PRTB range outside expected fixture bounds")
    for (rel in c("ALL_metadata.csv", "ALL_object.rds", "ALL_stats.txt",
                  "ALL_PRTB_data.csv", "mixscape_stats.csv")) {
        p <- file.path(sample_dir, rel)
        assert(file.exists(p) && file.info(p)$size > 0,
               sample_name, ": missing/empty declared output ", rel)
    }
    assert(identical(readLines(file.path(sample_dir, "ALL_stats.txt")),
                     c("cells: 100", "features: 60")),
           sample_name, ": ALL_stats.txt should contain only cells:/features: dimension lines")
    metadata <- read.csv(file.path(sample_dir, "ALL_metadata.csv"), check.names = FALSE)
    assert(nrow(metadata) == 100L, sample_name, ": ALL_metadata.csv row count mismatch")
    assert(sum(metadata$mixscape_class.global == "KO") == 50L &&
           sum(metadata$mixscape_class.global == "NonTargeting") == 50L,
           sample_name, ": ALL_metadata.csv class counts mismatch")
    # mixscape_stats.csv exports raw per-guide cell counts, not proportions;
    # only the stats bar plots convert counts to percentages via prop.table().
    stats <- read.csv(file.path(sample_dir, "mixscape_stats.csv"), check.names = FALSE)
    assert(identical(stats$gRNA, c("NonTargeting", "STAT1-1", "STAT1-2", "STAT1-3")),
           sample_name, ": mixscape_stats.csv gRNA rows changed: ",
           paste(stats$gRNA, collapse = ","))
    nt_row <- stats[stats$gRNA == "NonTargeting", ]
    assert(nt_row$KO == 0L && nt_row$NonTargeting == 50L,
           sample_name, ": non-targeting stats row changed")
    for (guide in names(expected_guide_counts[[sample_name]])) {
        row <- stats[stats$gRNA == guide, ]
        assert(nrow(row) == 1L &&
               row$KO == expected_guide_counts[[sample_name]][[guide]] &&
               row$NonTargeting == 0L,
               sample_name, ": guide ", guide, " KO/NT counts changed")
    }
    assert(sum(stats$KO) == 50L && sum(stats$NonTargeting) == 50L,
           sample_name, ": mixscape_stats.csv must contain raw cell counts (not proportions)")
    stat_plots <- plot_files(file.path(sample_dir, "plots", "stats"))
    assert(length(stat_plots) == 1L && grepl("STAT1.*\\.png$", basename(stat_plots)),
           sample_name, ": expected STAT1 stats plot, got ",
           paste(basename(stat_plots), collapse = ","))
    assert(all(file.info(stat_plots)$size > 0), sample_name, ": stats plot is empty")
    all_objects[[sample_name]] <- all_obj

    run_rule("scripts/lda.R", lda_args(all_object_path))
    filtered <- readRDS(file.path(sample_dir, "FILTERED_object.rds"))
    assert(inherits(filtered, "Seurat"),
           sample_name, ": FILTERED_object.rds is not a Seurat object")
    assert(ncol(filtered) == 100L, sample_name, ": FILTERED_object.rds has wrong cell count")
    assert(setequal(unique(as.character(filtered$mixscape_class)),
                    c("NonTargeting", "STAT1 KO")),
           sample_name, ": filtered mixscape classes changed")
    assert("lda" %in% Reductions(filtered),
           sample_name, ": FILTERED_object.rds has no lda reduction")
    emb <- Embeddings(filtered, "lda")
    assert(nrow(emb) == 100L && ncol(emb) == 1L,
           sample_name, ": expected 100x1 LDA embedding, got ",
           paste(dim(emb), collapse = "x"))
    assert(all(is.finite(emb)), sample_name, ": lda embedding has non-finite values")
    ko_mask <- filtered$mixscape_class.global == "KO"
    nt_mask <- filtered$mixscape_class.global == "NonTargeting"
    assert(sum(ko_mask) == 50L && sum(nt_mask) == 50L,
           sample_name, ": filtered KO/NT counts changed")
    assert(all(emb[ko_mask, 1] > 0) && all(emb[nt_mask, 1] < 0),
           sample_name, ": LDA failed to separate KO and NonTargeting cells")
    assert(mean(emb[ko_mask, 1]) > 5 && mean(emb[nt_mask, 1]) < -5,
           sample_name, ": LDA class means outside expected separation")

    for (rel in c("FILTERED_metadata.csv", "LDA_data.csv",
                  "FILTERED_PRTB_data.csv", "FILTERED_SCT_data.csv")) {
        path <- file.path(sample_dir, rel)
        assert(file.exists(path), sample_name, ": missing ", rel)
        d <- read.csv(path, check.names = FALSE)
        assert(nrow(d) > 0, sample_name, ": ", rel, " is empty")
    }
    stats_file <- file.path(sample_dir, "FILTERED_stats.txt")
    assert(file.exists(stats_file) && file.info(stats_file)$size > 0,
           sample_name, ": missing/empty FILTERED_stats.txt")
    assert(identical(readLines(stats_file), c("cells: 100", "features: 60")),
           sample_name, ": FILTERED_stats.txt should contain only cells:/features: dimension lines")
    filtered_meta <- read.csv(file.path(sample_dir, "FILTERED_metadata.csv"), check.names = FALSE)
    assert(nrow(filtered_meta) == ncol(filtered), sample_name, ": metadata row count mismatch")
    assert(identical(colnames(filtered_meta)[-1], colnames(filtered[[]])),
           sample_name, ": FILTERED_metadata.csv columns differ from Seurat metadata")
    assert(!any(grepl("^(LDA|UMAP|lda|umap)[_.]?", colnames(filtered_meta))),
           sample_name, ": FILTERED_metadata.csv unexpectedly contains LDA/UMAP coordinates")
    assert(!"ldaumap" %in% Reductions(filtered),
           sample_name, ": 1-D LDA fixture should not have an ldaumap reduction")
    assert(setequal(Reductions(filtered), c("pca", "lda")),
           sample_name, ": unexpected reductions in FILTERED_object.rds: ",
           paste(Reductions(filtered), collapse = ","))
    lda_csv <- read.csv(file.path(sample_dir, "LDA_data.csv"), check.names = FALSE, row.names = 1)
    assert(nrow(lda_csv) == ncol(filtered), sample_name, ": LDA_data row count mismatch")
    assert(identical(colnames(lda_csv), colnames(emb)),
           sample_name, ": LDA_data.csv columns are not the LDA coordinates")
    assert(identical(rownames(lda_csv), rownames(emb)),
           sample_name, ": LDA_data cell order differs from embedding")
    assert(max(abs(as.matrix(lda_csv)[, 1] - emb[, 1])) < 1e-6,
           sample_name, ": LDA_data.csv values differ from LDA embedding")
    prtb_csv <- read.csv(file.path(sample_dir, "FILTERED_PRTB_data.csv"), check.names = FALSE)
    sct_csv <- read.csv(file.path(sample_dir, "FILTERED_SCT_data.csv"), check.names = FALSE)
    assert(nrow(prtb_csv) == 60L && ncol(prtb_csv) == 101L,
           sample_name, ": FILTERED_PRTB_data.csv dimensions changed")
    assert(nrow(sct_csv) == 60L && ncol(sct_csv) == 101L,
           sample_name, ": FILTERED_SCT_data.csv dimensions changed")
    # Single-perturbation fixtures have 1 LDA dim: lda.R writes an LDA 1-score
    # class violin under plots/LDA_UMAP.png rather than a UMAP projection.
    plot_path <- file.path(sample_dir, "plots", "LDA_UMAP.png")
    assert(file.exists(plot_path) && file.info(plot_path)$size > 0,
           sample_name, ": LDA_UMAP.png missing or empty")

    run_rule("scripts/visualize.R", visualize_args(all_object_path))
    prtb_dir <- file.path(sample_dir, "plots", "PerturbScore")
    post_dir <- file.path(sample_dir, "plots", "PosteriorProbability")
    assert(dir.exists(prtb_dir) && dir.exists(post_dir),
           sample_name, ": visualize output directories missing")
    post_plots <- plot_files(post_dir)
    assert(length(post_plots) >= 1L &&
           any(grepl("STAT1.*\\.png$", basename(post_plots))),
           sample_name, ": posterior-probability plot missing")
    assert(all(file.info(post_plots)$size > 0),
           sample_name, ": posterior-probability plot is empty")
    assert(file.exists(plot_path),
           sample_name, ": visualize cleanup removed LDA_UMAP.png sibling")
    cat("real Mixscape/LDA/visualize path OK:", sample_name,
        "cells:", ncol(filtered), "lda dims:", paste(dim(emb), collapse = "x"),
        "KO:", sum(ko_mask), "NT:", sum(nt_mask), "\n")
}

# ---- fail-closed: no perturbed cells ---------------------------------------
no_ko_dir <- file.path(work, "fail-no-ko")
dir.create(file.path(no_ko_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
no_ko <- all_objects[["S1"]]
no_ko$mixscape_class.global <- rep("NonTargeting", ncol(no_ko))
no_ko_path <- file.path(no_ko_dir, "ALL_object.rds")
saveRDS(no_ko, no_ko_path)
seed_stale_lda_outputs(no_ko_dir)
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
seed_stale_lda_outputs(no_de_dir)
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
seed_stale_lda_outputs(prep_error_dir)
run_rule("scripts/lda.R", lda_args(prep_error_path),
         expect_success = FALSE, expect_pattern = "PRTB")
for (rel in declared_lda_outputs) {
    assert(!file.exists(file.path(prep_error_dir, rel)),
           "PrepLDA error left stale/empty output ", rel)
}
cat("fail-closed OK: PrepLDA error\n")

# ---- fail-closed mixscape rerun clears all stale rule outputs --------------
mix_fail_dir <- file.path(work, "mixscape-fail")
dir.create(file.path(mix_fail_dir, "plots", "stats"), recursive = TRUE,
           showWarnings = FALSE)
for (rel in declared_mixscape_outputs[declared_mixscape_outputs != "plots/stats"]) {
    writeLines("stale", file.path(mix_fail_dir, rel))
}
writeLines("stale", file.path(mix_fail_dir, "plots", "stats", "STALE.png"))
mix_fail_args <- mixscape_args("test/fixtures/data/S1.rds",
                               file.path(mix_fail_dir, "ALL_object.rds"))
mix_fail_args[3] <- "MISSING_ASSAY"
run_rule("scripts/mixscape.R", mix_fail_args, expect_success = FALSE,
         expect_pattern = "MISSING_ASSAY")
for (rel in declared_mixscape_outputs) {
    assert(!file.exists(file.path(mix_fail_dir, rel)),
           "mixscape failure left stale/placeholder output ", rel)
}
cat("mixscape stale cleanup OK: failure injection\n")

# ---- mixscape changed-gene-set rerun removes old per-gene plots ------------
mix_rerun_dir <- file.path(work, "mixscape_seurat", "S1")
mix_rerun_out <- file.path(mix_rerun_dir, "ALL_object.rds")
assert(file.exists(file.path(mix_rerun_dir, "plots", "stats", "STAT1.png")),
       "mixscape baseline did not produce STAT1.png")
stat2_input <- readRDS("test/fixtures/data/S1.rds")
stat2_input$gRNAcall <- sub("^STAT1-", "STAT2-", stat2_input$gRNAcall)
stat2_input$KOcall <- ifelse(stat2_input$gRNAcall == "NonTargeting",
                             "NonTargeting", "STAT2")
stat2_input_path <- file.path(work, "S1_STAT2.rds")
saveRDS(stat2_input, stat2_input_path)
run_rule("scripts/mixscape.R", mixscape_args(stat2_input_path, mix_rerun_out))
assert(!file.exists(file.path(mix_rerun_dir, "plots", "stats", "STAT1.png")),
       "mixscape changed-gene rerun left stale STAT1.png")
assert(file.exists(file.path(mix_rerun_dir, "plots", "stats", "STAT2.png")),
       "mixscape changed-gene rerun did not produce STAT2.png")
stat2_stats <- read.csv(file.path(mix_rerun_dir, "mixscape_stats.csv"),
                        check.names = FALSE)
assert(all(c("STAT2-1", "STAT2-2", "STAT2-3") %in% stat2_stats$gRNA) &&
       !any(grepl("^STAT1-", stat2_stats$gRNA)),
       "mixscape changed-gene rerun left stale guide stats")
cat("mixscape stale cleanup OK: changed gene set\n")

# ---- visualize stale cleanup, failure injection and changed gene set -------
viz_fail_dir <- file.path(work, "visualize-fail")
for (d in c("PerturbScore", "PosteriorProbability", "AB_expression")) {
    dir.create(file.path(viz_fail_dir, "plots", d), recursive = TRUE,
               showWarnings = FALSE)
    writeLines("stale", file.path(viz_fail_dir, "plots", d, "STALE.png"))
}
writeLines("not an rds", file.path(viz_fail_dir, "ALL_object.rds"))
run_rule("scripts/visualize.R",
         visualize_args(file.path(viz_fail_dir, "ALL_object.rds")),
         expect_success = FALSE)
for (d in c("PerturbScore", "PosteriorProbability")) {
    p <- file.path(viz_fail_dir, "plots", d)
    assert(!file.exists(p),
           "visualize failure left stale/placeholder output in ", d)
}
assert(!dir.exists(file.path(viz_fail_dir, "plots", "AB_expression")),
       "visualize failure left stale AB_expression directory")
cat("visualize stale cleanup OK: failure injection\n")

viz_rerun_dir <- file.path(work, "visualize-rerun")
dir.create(viz_rerun_dir, recursive = TRUE, showWarnings = FALSE)
viz_rerun_path <- file.path(viz_rerun_dir, "ALL_object.rds")
viz_obj <- all_objects[["S1"]]
viz_obj$mixscape_class.global <- as.character(viz_obj$mixscape_class.global)
viz_obj$mixscape_class <- as.character(viz_obj$mixscape_class)
viz_obj$batch <- rep(c("b1", "b2"), length.out = ncol(viz_obj))
# Give STAT1 both KO and NP cells (and a matching RunMixscape tool entry for
# STAT2) so the PlotPerturbScore branch executes before and after the
# changed-gene rerun instead of being skipped as a homogeneous KO class.
np_cells <- which(viz_obj$KOcall == "STAT1")[1:5]
viz_obj$mixscape_class.global[np_cells] <- "NP"
viz_obj$mixscape_class[np_cells] <- "STAT1 NP"
viz_obj$mixscape_class_p_ko[np_cells] <- 0.05
viz_tools <- slot(viz_obj, name = "tools")
viz_runmix <- viz_tools[["RunMixscape"]]
viz_runmix[["STAT2"]] <- lapply(viz_runmix[["STAT1"]], function(df) {
    df$KOcall[df$KOcall == "STAT1"] <- "STAT2"
    df
})
viz_tools[["RunMixscape"]] <- viz_runmix
slot(viz_obj, name = "tools") <- viz_tools
saveRDS(viz_obj, viz_rerun_path)
run_rule("scripts/visualize.R", visualize_args(viz_rerun_path))
post_dir <- file.path(viz_rerun_dir, "plots", "PosteriorProbability")
prtb_dir <- file.path(viz_rerun_dir, "plots", "PerturbScore")
assert(any(grepl("^STAT1.*\\.png$", basename(plot_files(post_dir)))),
       "visualize rerun baseline did not produce STAT1 posterior plot")
prtb_plots <- plot_files(prtb_dir)
assert(length(prtb_plots) >= 1L &&
       any(grepl("^STAT1.*\\.png$", basename(prtb_plots))) &&
       all(file.info(prtb_plots)$size > 0),
       "visualize rerun baseline did not produce non-empty STAT1 perturbation plot")
writeLines("stale", file.path(post_dir, "STALE.png"))
writeLines("stale", file.path(prtb_dir, "STALE.png"))
dir.create(file.path(viz_rerun_dir, "plots", "AB_expression"), recursive = TRUE)
writeLines("stale", file.path(viz_rerun_dir, "plots", "AB_expression", "STALE.png"))

viz_obj2 <- viz_obj
viz_obj2$KOcall[viz_obj2$KOcall == "STAT1"] <- "STAT2"
viz_obj2$mixscape_class <- sub("^STAT1 ", "STAT2 ", viz_obj2$mixscape_class)
saveRDS(viz_obj2, viz_rerun_path)
run_rule("scripts/visualize.R",
         visualize_args(viz_rerun_path, cps_split = "batch",
                        mixscape_split = "batch"))
assert(length(plot_files(post_dir, "STAT1.*\\.png$")) == 0L,
       "visualize changed-gene rerun left stale STAT1 posterior plot")
assert(length(plot_files(prtb_dir, "STAT1.*\\.png$")) == 0L,
       "visualize changed-gene rerun left stale STAT1 perturbation plot")
assert(!file.exists(file.path(post_dir, "STALE.png")) &&
       !file.exists(file.path(prtb_dir, "STALE.png")),
       "visualize rerun left stale STALE.png files")
assert(!dir.exists(file.path(viz_rerun_dir, "plots", "AB_expression")),
       "visualize rerun did not remove stale antibody expression dir")
post_plots2 <- plot_files(post_dir)
assert(any(grepl("^STAT2.*\\.png$", basename(post_plots2))),
       "visualize changed-gene rerun did not produce STAT2 posterior plot")
assert(any(grepl("^STAT2_batch\\.png$", basename(post_plots2))),
       "visualize split_by loop did not produce STAT2_batch.png")
prtb_plots2 <- plot_files(prtb_dir)
assert(any(grepl("^STAT2.*\\.png$", basename(prtb_plots2))) &&
       any(grepl("^STAT2_batch\\.png$", basename(prtb_plots2))) &&
       all(file.info(prtb_plots2)$size > 0),
       "visualize changed-gene rerun did not produce non-empty STAT2 perturbation plots")
cat("visualize PlotPerturbScore/stale cleanup OK: changed gene/split config\n")

# ---- real optional antibody branch (gated visualize_antibody script) -------
ab_dir <- file.path(work, "antibody")
dir.create(ab_dir, recursive = TRUE, showWarnings = FALSE)
ab_obj <- all_objects[["S1"]]
set.seed(1)
ab_counts <- Matrix::Matrix(
    rpois(2 * ncol(ab_obj), lambda = 5),
    nrow = 2, sparse = TRUE,
    dimnames = list(c("CD3", "CD4"), colnames(ab_obj))
)
ab_obj[["AB"]] <- CreateAssayObject(counts = ab_counts)
ab_obj_path <- file.path(ab_dir, "ALL_object.rds")
saveRDS(ab_obj, ab_obj_path)
run_rule("scripts/visualize_antibody.R", visualize_antibody_args(ab_obj_path))
ab_plot_dir <- file.path(ab_dir, "plots", "AB_expression")
ab_plots <- plot_files(ab_plot_dir)
assert(length(ab_plots) == 2L &&
       setequal(basename(ab_plots), c("CD3.png", "CD4.png")) &&
       all(file.info(ab_plots)$size > 0),
       "visualize_antibody did not produce expected CD3/CD4 plots")

writeLines("stale", file.path(ab_plot_dir, "STALE.png"))
old_capture_dir <- file.path(ab_dir, "plots", "OLD_expression")
dir.create(old_capture_dir, recursive = TRUE, showWarnings = FALSE)
writeLines("old", file.path(old_capture_dir, "OLD.png"))
run_rule("scripts/visualize_antibody.R", visualize_antibody_args(ab_obj_path))
assert(!file.exists(file.path(ab_plot_dir, "STALE.png")) &&
       length(plot_files(ab_plot_dir)) == 2L,
       "visualize_antibody rerun did not clear stale plots")
assert(!dir.exists(old_capture_dir),
       "visualize_antibody rerun did not remove stale previous-capture dir")

# Switching capture configuration removes the old expression dir; disabling
# removes all stale expression dirs while preserving unrelated plot outputs.
cd3_dir <- file.path(ab_dir, "plots", "CD3_expression")
dir.create(cd3_dir, recursive = TRUE, showWarnings = FALSE)
writeLines("keep", file.path(cd3_dir, "ACTIVE.png"))
run_rule("scripts/visualize.R",
         visualize_args(ab_obj_path, antibody_capture = "CD3"))
assert(!dir.exists(ab_plot_dir),
       "visualize did not remove stale AB_expression after capture change")
assert(file.exists(file.path(cd3_dir, "ACTIVE.png")),
       "visualize removed the active capture expression directory")
assert(dir.exists(file.path(ab_dir, "plots", "PerturbScore")) &&
       dir.exists(file.path(ab_dir, "plots", "PosteriorProbability")),
       "visualize did not refresh main plot directories")
run_rule("scripts/visualize.R", visualize_args(ab_obj_path, antibody_capture = ""))
assert(!dir.exists(cd3_dir),
       "visualize did not remove expression dir when capture disabled")
cat("antibody branch OK: plots, rerun cleanup, stale capture cleanup\n")

# ---- fail-closed: missing antibody assay clears stale output ----------------
ab_fail_dir <- file.path(work, "antibody-fail")
dir.create(file.path(ab_fail_dir, "plots", "AB_expression"), recursive = TRUE,
           showWarnings = FALSE)
ab_fail_path <- file.path(ab_fail_dir, "ALL_object.rds")
saveRDS(all_objects[["S1"]], ab_fail_path)
writeLines("stale", file.path(ab_fail_dir, "plots", "AB_expression", "OLD.png"))
run_rule("scripts/visualize_antibody.R",
         visualize_antibody_args(ab_fail_path),
         expect_success = FALSE, expect_pattern = "not present")
assert(!dir.exists(file.path(ab_fail_dir, "plots", "AB_expression")),
       "missing antibody assay left stale/placeholder plots")
cat("fail-closed OK: missing antibody assay\n")

cat("mixscape fixture integration test PASS\n")
