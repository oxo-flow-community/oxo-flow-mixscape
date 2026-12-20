#!/usr/bin/env Rscript
# Focused regression test for the rule-scoped cleanup helpers in
# scripts/utils.R. Runs without Seurat; test/test_mixscape_fixture.R exercises
# the same helpers through the real mixscape/visualize scripts.
args_all <- commandArgs(FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "test/test_cleanup.R"
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
old_wd <- setwd(root)
on.exit(setwd(old_wd), add = TRUE)
suppressPackageStartupMessages(library("ggplot2"))
source("scripts/utils.R")

fail <- function(...) stop(paste0(...), call. = FALSE)
assert <- function(cond, ...) if (!isTRUE(cond)) fail(...)

work <- tempfile("mixscape-cleanup-")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

# ---- clear_output_files removes only requested stale files ---------------
sample_dir <- file.path(work, "sample")
dir.create(sample_dir, recursive = TRUE)
stale_files <- file.path(sample_dir, c("ALL_object.rds", "ALL_stats.txt"))
for (p in stale_files) writeLines("stale", p)
keep <- file.path(sample_dir, "keep.txt")
writeLines("keep", keep)
clear_output_files(stale_files, label = "mixscape outputs")
assert(!any(file.exists(stale_files)), "clear_output_files left a stale file")
assert(file.exists(keep), "clear_output_files removed an unrelated file")

# A non-empty directory at a declared file path must fail closed.
blocked <- file.path(sample_dir, "blocked.csv")
dir.create(blocked)
writeLines("x", file.path(blocked, "child"))
err <- tryCatch({
    clear_output_files(blocked)
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("could not remove stale", err),
       "clear_output_files did not fail closed on a directory output path")
assert(dir.exists(blocked), "clear_output_files removed a directory unexpectedly")

# ---- clear_output_directory clears nested stale plots, preserves siblings -
plots_dir <- file.path(work, "plots")
stats_dir <- file.path(plots_dir, "stats")
dir.create(stats_dir, recursive = TRUE)
writeLines("old", file.path(stats_dir, "STAT1_.png"))
dir.create(file.path(stats_dir, "nested"))
writeLines("old", file.path(stats_dir, "nested", "OLD.png"))
sibling <- file.path(plots_dir, "LDA_UMAP.png")
writeLines("lda", sibling)
clear_output_directory(stats_dir, label = "mixscape stats plot directory")
assert(!dir.exists(stats_dir), "clear_output_directory did not remove directory")
assert(file.exists(sibling), "clear_output_directory touched a sibling plot")
ensure_output_directory(stats_dir, label = "mixscape stats plot directory")
assert(dir.exists(stats_dir), "ensure_output_directory did not create directory")
assert(length(list.files(stats_dir, all.files = TRUE, no.. = TRUE)) == 0L,
       "ensure_output_directory created non-empty directory")

for (unsafe in c("", "/", ".", getwd())) {
    err <- tryCatch({
        clear_output_directory(unsafe)
        NULL
    }, error = function(e) conditionMessage(e))
    assert(!is.null(err), "clear_output_directory accepted unsafe path: ", unsafe)
}

# ---- stale antibody expression dirs follow the configured capture --------
for (d in c("PerturbScore", "PosteriorProbability", "AB_expression",
            "CD3_expression", "other")) {
    dir.create(file.path(plots_dir, d), recursive = TRUE, showWarnings = FALSE)
    writeLines("plot", file.path(plots_dir, d, "plot.png"))
}
expression_file <- file.path(plots_dir, "file_expression")
writeLines("not a directory", expression_file)

removed <- remove_stale_antibody_plot_dirs(plots_dir, "AB")
assert(identical(basename(removed), "CD3_expression"),
       "remove_stale_antibody_plot_dirs removed %r instead of CD3_expression",
       paste(basename(removed), collapse = ","))
assert(dir.exists(file.path(plots_dir, "AB_expression")),
       "active antibody plot dir was removed")
assert(!dir.exists(file.path(plots_dir, "CD3_expression")),
       "stale non-active antibody plot dir survived")
assert(file.exists(file.path(plots_dir, "PerturbScore", "plot.png")),
       "non-antibody plot directory was touched")
assert(file.exists(expression_file),
       "plain file ending in _expression was treated as a directory")

removed <- remove_stale_antibody_plot_dirs(plots_dir, "")
assert(identical(basename(removed), "AB_expression"),
       "empty capture should remove remaining expression dirs, got %r",
       paste(basename(removed), collapse = ","))
assert(!dir.exists(file.path(plots_dir, "AB_expression")),
       "expression dir survived when capture was disabled")
assert(file.exists(expression_file),
       "plain file ending in _expression was removed when capture disabled")

cat("cleanup helper tests PASS\n")
