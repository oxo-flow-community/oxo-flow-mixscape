### Utility Functions
library("data.table")

# Canonicalize a path even when its final component does not exist yet.
# normalizePath(mustWork = FALSE) does not resolve symlinked ancestors (for
# example /var -> /private/var on macOS) unless the full path exists, which
# would let a not-yet-created output dodge the input/output ownership guard.
# Resolve symlinks with an explicit 40-hop bound (matching
# scripts/guard_shell.sh's mx_canonical_path) so a loop fails closed with a
# clear error, then append the remaining lexical components (collapsing '.'
# and '..').
canonical_rule_path <- function(path, hops = 0L) {
    if (length(path) != 1L || is.na(path) || !nzchar(path)) return(path)
    if (hops > 40L) {
        stop(sprintf("cannot resolve path '%s' (symlink loop or more than 40 hops)", path))
    }
    path <- path.expand(path)
    if (identical(path, "/")) return("/")
    if (is_symlink_path(path)) {
        target <- Sys.readlink(path)
        if (is.na(target) || !nzchar(target)) {
            stop(sprintf("cannot read symlink target for '%s'", path))
        }
        if (!grepl("^/", target)) {
            target <- file.path(dirname(path), target)
        }
        return(canonical_rule_path(target, hops + 1L))
    }
    if (file.exists(path) || dir.exists(path)) {
        return(sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE)))
    }
    components <- character(0)
    probe <- path
    while (!(file.exists(probe) || dir.exists(probe) || is_symlink_path(probe))) {
        parent <- dirname(probe)
        if (identical(parent, probe)) break
        components <- c(basename(probe), components)
        probe <- parent
    }
    base <- canonical_rule_path(probe, hops + 1L)
    for (component in components) {
        if (component == "" || component == ".") next
        if (component == "..") {
            if (base != "/") base <- dirname(base)
            next
        }
        base <- if (base == "/") paste0("/", component) else paste0(base, "/", component)
    }
    base
}

# Refuse to clear or create through a symlinked immediate parent directory
# (for example a symlinked plots_dir above plots/PerturbScore). System-level
# symlinks such as /var or /tmp above the parent are resolved by
# canonical_rule_path; this guards the nearest directory whose replacement
# could redirect rule-scoped deletion/creation outside the result tree.
assert_parent_not_symlink <- function(path, label = "output path") {
    parent <- dirname(path)
    if (is_symlink_path(parent)) {
        stop(sprintf("refusing to use symlinked parent directory for %s '%s'", label, path))
    }
    invisible(parent)
}

# Refuse to clear obviously unsafe paths (root, home, or the current working
# directory). Rule output paths must also be non-empty strings.
assert_safe_output_path <- function(path, label = "output path") {
    if (length(path) != 1L || is.na(path) || !nzchar(path)) {
        stop(sprintf("%s must be a single non-empty path", label))
    }
    normalized <- canonical_rule_path(path)
    forbidden <- unique(c(
        canonical_rule_path("/"),
        canonical_rule_path(path.expand("~")),
        canonical_rule_path(getwd())
    ))
    if (normalized %in% forbidden || path %in% c(".", "..", "~")) {
        stop(sprintf("refusing to clear unsafe %s '%s'", label, path))
    }
    normalized
}

# True when the path itself is a symlink (including a dangling link).
# Sys.readlink returns "" for a non-symlink and NA for a missing path.
is_symlink_path <- function(path) {
    link <- Sys.readlink(path)
    !is.na(link) && nzchar(link)
}

# Fail closed if a rule input equals or lies inside a declared output path, or
# if a declared output lies inside an input directory. Runs before any stale
# output is cleared so a misconfigured input can never be deleted, and uses
# normalized paths so symlinks cannot hide the overlap.
assert_inputs_outside_outputs <- function(input_paths, output_paths,
                                          label = "rule inputs/outputs") {
    input_paths <- as.character(input_paths)
    output_paths <- as.character(output_paths)
    if (anyNA(input_paths) || any(!nzchar(input_paths))) {
        stop(sprintf("%s: inputs must be non-empty paths", label))
    }
    if (anyNA(output_paths) || any(!nzchar(output_paths))) {
        stop(sprintf("%s: outputs must be non-empty paths", label))
    }
    input_can <- vapply(input_paths, canonical_rule_path, character(1))
    output_can <- vapply(output_paths, canonical_rule_path, character(1))
    for (i in seq_along(input_can)) {
        for (j in seq_along(output_can)) {
            if (input_can[[i]] == output_can[[j]] ||
                startsWith(input_can[[i]], paste0(output_can[[j]], "/"))) {
                stop(sprintf(paste0("%s: input '%s' equals or lies inside ",
                                    "declared output path '%s'; refusing to clear outputs"),
                             label, input_paths[[i]], output_paths[[j]]))
            }
            if (dir.exists(input_can[[i]]) &&
                (output_can[[j]] == input_can[[i]] ||
                 startsWith(output_can[[j]], paste0(input_can[[i]], "/")))) {
                stop(sprintf(paste0("%s: declared output path '%s' lies inside ",
                                    "input directory '%s'; refusing to clear outputs"),
                             label, output_paths[[j]], input_paths[[i]]))
            }
        }
    }
    invisible(TRUE)
}

# Remove stale rule-scoped files before recomputation. Only the declared paths
# are touched, shape-safely: symlinks are unlinked without following them,
# regular files are removed, and a directory at a declared file path fails
# closed (a later failure must not leave stale data looking current).
clear_output_files <- function(paths, label = "rule output files") {
    paths <- as.character(paths)
    if (anyNA(paths) || any(!nzchar(paths))) {
        stop(sprintf("%s must be non-empty paths", label))
    }
    for (p in paths) {
        if (is_symlink_path(p)) {
            unlink(p, force = TRUE)
        } else if (dir.exists(p)) {
            stop(sprintf(paste0("could not remove stale %s: '%s' is a directory ",
                                "where a file output is expected"), label, p))
        } else if (file.exists(p)) {
            unlink(p, force = TRUE)
        }
        if (is_symlink_path(p) || file.exists(p) || dir.exists(p)) {
            stop(sprintf("could not remove stale %s: %s", label, p))
        }
    }
    invisible(paths)
}

# Remove a rule-scoped directory output and all stale contents. Shape-safe:
# a symlink is unlinked without following it and a stale regular file at the
# directory path is removed. The caller recreates the directory with
# ensure_output_directory only when it is ready to write, so a failure before
# that point leaves no empty placeholder output.
clear_output_directory <- function(path, label = "output directory") {
    assert_safe_output_path(path, label)
    assert_parent_not_symlink(path, label)
    if (is_symlink_path(path)) {
        unlink(path, force = TRUE)
    } else if (dir.exists(path)) {
        unlink(path, recursive = TRUE, force = TRUE)
    } else if (file.exists(path)) {
        unlink(path, force = TRUE)
    }
    if (is_symlink_path(path) || file.exists(path) || dir.exists(path)) {
        stop(sprintf("could not remove stale %s '%s'", label, path))
    }
    invisible(path)
}

ensure_output_directory <- function(path, label = "output directory") {
    assert_safe_output_path(path, label)
    assert_parent_not_symlink(path, label)
    if (is_symlink_path(path)) {
        stop(sprintf("refusing to write through symlinked %s '%s'", label, path))
    }
    if (file.exists(path) && !dir.exists(path)) {
        stop(sprintf("cannot create %s '%s': a file already exists there", label, path))
    }
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (is_symlink_path(path) || !dir.exists(path)) {
        stop(sprintf("failed to create %s '%s'", label, path))
    }
    invisible(path)
}

# Fail-closed validation of declared file outputs. Missing, symlinked,
# directory-shaped or empty outputs are fatal; allow_empty exists only for
# producers whose tool legitimately emits a zero-byte result.
validate_output_files <- function(paths, label = "rule output files",
                                  allow_empty = FALSE) {
    paths <- as.character(paths)
    if (anyNA(paths) || any(!nzchar(paths))) {
        stop(sprintf("%s must be non-empty paths", label))
    }
    for (p in paths) {
        if (is_symlink_path(p) || !file.exists(p) || dir.exists(p)) {
            stop(sprintf("declared %s missing or not a regular file: '%s'",
                         label, p))
        }
        size <- file.info(p)$size
        if (is.na(size) || (!allow_empty && size <= 0)) {
            stop(sprintf("declared %s is empty: '%s'", label, p))
        }
    }
    invisible(paths)
}

# Validate declared directory outputs. An existing directory is accepted even
# when empty: e.g. visualize writes plots only for genes that pass its
# upstream skip conditions, so an empty plot directory is a legitimate result.
validate_output_directories <- function(paths, label = "rule output directories") {
    paths <- as.character(paths)
    if (anyNA(paths) || any(!nzchar(paths))) {
        stop(sprintf("%s must be non-empty paths", label))
    }
    for (p in paths) {
        if (is_symlink_path(p) || !dir.exists(p)) {
            stop(sprintf("declared %s missing or not a directory: '%s'",
                         label, p))
        }
    }
    invisible(paths)
}

# Fail closed on an empty or non-2-D embedding matrix (extracted so both the
# zero-row and zero-column branches are unit-testable without a Seurat run).
assert_nonempty_matrix <- function(x, label = "embedding") {
    if (length(dim(x)) != 2L || nrow(x) == 0L || ncol(x) == 0L) {
        stop(sprintf("%s produced an empty embedding", label))
    }
    invisible(x)
}

# Antibody-expression plots live in plots/<capture>_expression and are owned
# by the gated visualize_antibody rule. Clear expression-plot directories from
# a previous capture configuration while preserving the active capture (its
# own rule clears it) and all unrelated plot outputs.
remove_stale_antibody_plot_dirs <- function(plots_dir, current_capture) {
    assert_safe_output_path(plots_dir, "plots directory")
    assert_parent_not_symlink(plots_dir, "plots directory")
    if (is_symlink_path(plots_dir)) {
        stop(sprintf("refusing to clean through symlinked plots directory '%s'", plots_dir))
    }
    if (!dir.exists(plots_dir)) {
        return(invisible(character(0)))
    }
    entries <- list.dirs(plots_dir, recursive = FALSE, full.names = TRUE)
    ab_dirs <- entries[grepl("_expression$", basename(entries))]
    if (!length(ab_dirs)) {
        return(invisible(character(0)))
    }
    if (nzchar(current_capture)) {
        active <- canonical_rule_path(file.path(plots_dir, paste0(current_capture, "_expression")))
        ab_dirs <- ab_dirs[
            vapply(ab_dirs, canonical_rule_path, character(1)) != active
        ]
    }
    for (d in ab_dirs) {
        assert_safe_output_path(d, "stale antibody plot directory")
        if (is_symlink_path(d)) {
            unlink(d, force = TRUE)
        } else {
            unlink(d, recursive = TRUE, force = TRUE)
        }
        if (is_symlink_path(d) || file.exists(d)) {
            stop(sprintf("could not remove stale antibody plot directory '%s'", d))
        }
    }
    invisible(ab_dirs)
}

# save Seurat object results
save_seurat_object <- function (seurat_obj, result_dir, prefix){

    # save seurat object
    saveRDS(seurat_obj, file=file.path(result_dir, paste0(prefix,"object.rds")))

    # save metadata
    fwrite(as.data.frame(seurat_obj[[]]), file=file.path(result_dir, paste0(prefix,"metadata.csv")), row.names=TRUE)

    # save stats
    stats <- paste0("cells: ",ncol(seurat_obj),"\nfeatures: ",nrow(seurat_obj))
    write(stats, file=file.path(result_dir, paste0(prefix,"stats.txt")))
}


# extended ggsave
ggsave_new <- function(filename, results_path, plot, width=5, height=5){

    # failsafe for large plots
    width <- min(100, width)
    height <- min(100, height)

    for (format in c('png')){
        ggsave(
          filename = paste0(filename,'.',format),
          plot = plot,
          device = format,
          path = file.path(results_path),
          scale = 1,
          dpi = 300,
            width = width,
            height = height,
          limitsize = FALSE,
            units="in"
        )
    }
}


# custom theme settings
font <- "Arial"
size <- 8

custom_theme <- theme_bw(
        base_size=size,
        base_family = font
    ) %+replace%

    theme(
      #text elements
      plot.title = element_text(             #title
                   family = font,            #set font family
                   size = size,                #set font size
                   face = 'bold',            #bold typeface
                   hjust = 0.5,                #center align
                   vjust = 2),               #raise slightly

      plot.subtitle = element_text(          #subtitle
                   family = font,            #font family
                   size = size),               #font size

      plot.caption = element_text(           #caption
                   family = font,            #font family
                   size = size,                 #font size
                   hjust = 0.5),               #center align

      axis.title = element_text(             #axis titles
                   family = font,            #font family
                   size = size),               #font size

      axis.text = element_text(              #axis text
                   family = font,            #axis famuly
                   size = size),                #font size
    )
