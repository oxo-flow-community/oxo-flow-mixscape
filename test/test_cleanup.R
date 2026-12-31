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

# ---- shape-safe clearing: symlinks and dangling symlinks ------------------
sym_target <- file.path(sample_dir, "symlink_target.txt")
writeLines("target", sym_target)
sym_file <- file.path(sample_dir, "stale_link.csv")
dangling_file <- file.path(sample_dir, "dangling_link.csv")
file.symlink(sym_target, sym_file)
file.symlink(file.path(sample_dir, "no_such_target"), dangling_file)
assert(is_symlink_path(sym_file) && is_symlink_path(dangling_file),
       "is_symlink_path did not detect symlinks")
assert(!is_symlink_path(sym_target) && !is_symlink_path(file.path(sample_dir, "missing")),
       "is_symlink_path false positive on regular/missing path")
clear_output_files(c(sym_file, dangling_file), label = "symlink outputs")
assert(!file.exists(sym_file) && !is_symlink_path(sym_file),
       "clear_output_files did not unlink stale symlink")
assert(!is_symlink_path(dangling_file),
       "clear_output_files did not unlink dangling symlink")
assert(file.exists(sym_target) && identical(readLines(sym_target), "target"),
       "clear_output_files followed a symlink and removed its target")

# clear_output_directory: symlink is unlinked without touching its target; a
# plain file at the directory path is removed.
dir_target <- file.path(work, "dir_target")
dir.create(dir_target)
writeLines("keep", file.path(dir_target, "keep.txt"))
dir_link <- file.path(work, "plots_link")
file.symlink(dir_target, dir_link)
clear_output_directory(dir_link, label = "symlinked plot directory")
assert(!is_symlink_path(dir_link), "clear_output_directory left symlink")
assert(file.exists(file.path(dir_target, "keep.txt")),
       "clear_output_directory followed symlink target")
file_at_dir <- file.path(work, "plots_file")
writeLines("stale", file_at_dir)
clear_output_directory(file_at_dir, label = "file-shaped plot directory")
assert(!file.exists(file_at_dir), "clear_output_directory left stale file")

# ---- ensure_output_directory refuses symlinks and files -------------------
ensure_target <- file.path(work, "ensure_target")
dir.create(ensure_target)
ensure_link <- file.path(work, "ensure_link")
file.symlink(ensure_target, ensure_link)
err <- tryCatch({
    ensure_output_directory(ensure_link, label = "symlinked outdir")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("refusing to write through symlinked", err),
       "ensure_output_directory accepted symlink")
ensure_file <- file.path(work, "ensure_file")
writeLines("file", ensure_file)
err <- tryCatch({
    ensure_output_directory(ensure_file, label = "file-blocked outdir")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("a file already exists there", err),
       "ensure_output_directory accepted a file in the way")

# ---- input/output ownership guard -----------------------------------------
guard_out <- file.path(work, "guard_out")
dir.create(guard_out)
guard_in <- file.path(guard_out, "input.csv")
writeLines("input", guard_in)
guard_input_dir <- file.path(work, "guard_input_dir")
dir.create(guard_input_dir)
safe_input <- file.path(work, "safe_input.csv")
writeLines("safe", safe_input)
assert_inputs_outside_outputs(safe_input,
       file.path(work, "guard_safe_out.csv"), label = "guard test")
err <- tryCatch({
    assert_inputs_outside_outputs(guard_in, guard_in, label = "guard test")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("refusing to clear outputs", err),
       "ownership guard accepted input==output")
err <- tryCatch({
    assert_inputs_outside_outputs(guard_in, guard_out, label = "guard test")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("refusing to clear outputs", err),
       "ownership guard accepted input inside output")
err <- tryCatch({
    assert_inputs_outside_outputs(guard_input_dir,
        file.path(guard_input_dir, "out.csv"), label = "guard test")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("lies inside input directory", err),
       "ownership guard accepted output inside input directory")
guard_link <- file.path(work, "guard_link.csv")
file.symlink(guard_in, guard_link)
err <- tryCatch({
    assert_inputs_outside_outputs(guard_link, guard_in, label = "guard test")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("refusing to clear outputs", err),
       "ownership guard did not resolve symlinked input")
err <- tryCatch({
    assert_inputs_outside_outputs("", safe_input, label = "guard test")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("non-empty paths", err),
       "ownership guard accepted empty input path")

# canonical_rule_path resolves an existing symlinked ancestor even when the
# final component does not exist yet, and collapses lexical '.'/'..'.
canon_target <- file.path(work, "canon_real")
dir.create(canon_target)
canon_link <- file.path(work, "canon_link")
file.symlink(canon_target, canon_link)
canon_expected <- file.path(normalizePath(canon_target, winslash = "/",
                                         mustWork = FALSE), "new.txt")
canon_child <- canonical_rule_path(file.path(canon_link, "new.txt"))
assert(identical(canon_child, canon_expected),
       "canonical_rule_path did not resolve symlinked ancestor for missing child: ",
       canon_child, " vs ", canon_expected)
canon_dotdot <- canonical_rule_path(file.path(canon_link, "sub", "..", "new.txt"))
assert(identical(canon_dotdot, canon_expected),
       "canonical_rule_path did not collapse '..' in missing path: ", canon_dotdot)

# canonical_rule_path fails closed on symlink loops with the same bounded
# 40-hop error contract as scripts/guard_shell.sh's mx_canonical_path.
loop_a <- file.path(work, "canon_loop_a")
loop_b <- file.path(work, "canon_loop_b")
file.symlink(loop_b, loop_a)
file.symlink(loop_a, loop_b)
err <- tryCatch({
    canonical_rule_path(loop_a)
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlink loop or more than 40 hops", err),
       "canonical_rule_path did not reject symlink loop: ", err)

# Symlinked immediate parent directories are refused by directory clearing,
# directory creation and antibody stale-dir cleanup (defense-in-depth parity
# with the shell helper's parent-directory symlink checks).
parent_real <- file.path(work, "parent_real")
dir.create(parent_real)
writeLines("keep", file.path(parent_real, "keep.txt"))
parent_link <- file.path(work, "parent_link")
file.symlink(parent_real, parent_link)
assert_parent_not_symlink(file.path(parent_real, "child"), label = "safe parent")
err <- tryCatch({
    assert_parent_not_symlink(file.path(parent_link, "child"),
                              label = "symlinked parent")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlinked parent directory", err),
       "assert_parent_not_symlink accepted symlinked parent: ", err)
err <- tryCatch({
    clear_output_directory(file.path(parent_link, "child"),
                           label = "symlinked parent dir")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlinked parent directory", err),
       "clear_output_directory accepted symlinked parent: ", err)
assert(file.exists(file.path(parent_real, "keep.txt")),
       "clear_output_directory through symlinked parent modified target")
err <- tryCatch({
    ensure_output_directory(file.path(parent_link, "newchild"),
                            label = "symlinked parent dir")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlinked parent directory", err),
       "ensure_output_directory accepted symlinked parent: ", err)
assert(!dir.exists(file.path(parent_real, "newchild")),
       "ensure_output_directory created through symlinked parent")
plots_real <- file.path(work, "plots_real")
dir.create(file.path(plots_real, "AB_expression"), recursive = TRUE)
writeLines("stale", file.path(plots_real, "AB_expression", "OLD.png"))
plots_link <- file.path(work, "plots_link")
file.symlink(plots_real, plots_link)
err <- tryCatch({
    remove_stale_antibody_plot_dirs(plots_link, "AB")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlinked plots directory", err),
       "remove_stale_antibody_plot_dirs accepted symlinked plots dir: ", err)
assert(file.exists(file.path(plots_real, "AB_expression", "OLD.png")),
       "remove_stale_antibody_plot_dirs followed symlinked plots dir")
err <- tryCatch({
    remove_stale_antibody_plot_dirs(file.path(parent_link, "plots"), "AB")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("symlinked parent directory", err),
       "remove_stale_antibody_plot_dirs accepted symlinked parent: ", err)

# ---- output validation helpers --------------------------------------------
valid_file <- file.path(work, "valid.txt")
writeLines("x", valid_file)
empty_file <- file.path(work, "empty.txt")
file.create(empty_file)
valid_dir <- file.path(work, "valid_dir")
dir.create(valid_dir)
file_for_dir <- file.path(work, "file_for_dir")
writeLines("x", file_for_dir)
link_to_file <- file.path(work, "link_to_file")
file.symlink(valid_file, link_to_file)
link_to_dir <- file.path(work, "link_to_dir")
file.symlink(valid_dir, link_to_dir)

validate_output_files(valid_file, label = "test outputs")
err <- tryCatch({
    validate_output_files(empty_file, label = "test outputs")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("is empty", err),
       "validate_output_files accepted an empty file")
validate_output_files(empty_file, label = "test outputs",
                      allow_empty = TRUE)
for (bad in c(file.path(work, "missing.txt"), link_to_file, valid_dir)) {
    err <- tryCatch({
        validate_output_files(bad, label = "test outputs")
        NULL
    }, error = function(e) conditionMessage(e))
    assert(!is.null(err) && grepl("missing or not a regular file", err),
           "validate_output_files accepted bad path: ", bad)
}
err <- tryCatch({
    validate_output_files("", label = "test outputs")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("non-empty paths", err),
       "validate_output_files accepted empty path")

validate_output_directories(valid_dir, label = "test dirs")
for (bad in c(file.path(work, "missing_dir"), link_to_dir, file_for_dir)) {
    err <- tryCatch({
        validate_output_directories(bad, label = "test dirs")
        NULL
    }, error = function(e) conditionMessage(e))
    assert(!is.null(err) && grepl("missing or not a directory", err),
           "validate_output_directories accepted bad path: ", bad)
}
err <- tryCatch({
    validate_output_directories("", label = "test dirs")
    NULL
}, error = function(e) conditionMessage(e))
assert(!is.null(err) && grepl("non-empty paths", err),
       "validate_output_directories accepted empty path")

# ---- non-empty 2-D matrix assertion ---------------------------------------
assert_nonempty_matrix(matrix(1:4, nrow = 2, ncol = 2), label = "embedding")
for (bad in list(matrix(numeric(0), nrow = 0, ncol = 2),
                 matrix(numeric(0), nrow = 2, ncol = 0),
                 1:4)) {
    err <- tryCatch({
        assert_nonempty_matrix(bad, label = "embedding")
        NULL
    }, error = function(e) conditionMessage(e))
    assert(!is.null(err) && grepl("produced an empty embedding", err),
           "assert_nonempty_matrix accepted empty/non-matrix input")
}

cat("cleanup helper tests PASS\n")
