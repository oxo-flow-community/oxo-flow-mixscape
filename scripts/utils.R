### Utility Functions
library("data.table")

# Refuse to clear obviously unsafe paths (root, home, or the current working
# directory). Rule output paths must also be non-empty strings.
assert_safe_output_path <- function(path, label = "output path") {
    if (length(path) != 1L || is.na(path) || !nzchar(path)) {
        stop(sprintf("%s must be a single non-empty path", label))
    }
    normalized <- normalizePath(path, winslash = "/", mustWork = FALSE)
    forbidden <- unique(c(
        normalizePath("/", winslash = "/", mustWork = FALSE),
        normalizePath(path.expand("~"), winslash = "/", mustWork = FALSE),
        normalizePath(getwd(), winslash = "/", mustWork = FALSE)
    ))
    if (normalized %in% forbidden || path %in% c(".", "..", "~")) {
        stop(sprintf("refusing to clear unsafe %s '%s'", label, path))
    }
    normalized
}

# Remove stale rule-scoped files before recomputation. Failure to remove a
# stale file is fatal so a later failure cannot leave it looking current.
clear_output_files <- function(paths, label = "rule output files") {
    paths <- as.character(paths)
    if (anyNA(paths) || any(!nzchar(paths))) {
        stop(sprintf("%s must be non-empty paths", label))
    }
    if (length(paths) > 0L) {
        unlink(paths, force = TRUE)
        remaining <- paths[file.exists(paths)]
        if (length(remaining) > 0L) {
            stop(sprintf("could not remove stale %s: %s",
                         label, paste(remaining, collapse = ", ")))
        }
    }
    invisible(paths)
}

# Remove a rule-scoped directory output and all stale contents. The caller
# recreates it with ensure_output_directory only when it is ready to write, so
# a failure before that point leaves no empty placeholder output.
clear_output_directory <- function(path, label = "output directory") {
    assert_safe_output_path(path, label)
    if (file.exists(path)) {
        unlink(path, recursive = TRUE, force = TRUE)
        if (file.exists(path)) {
            stop(sprintf("could not remove stale %s '%s'", label, path))
        }
    }
    invisible(path)
}

ensure_output_directory <- function(path, label = "output directory") {
    assert_safe_output_path(path, label)
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) {
        stop(sprintf("failed to create %s '%s'", label, path))
    }
    invisible(path)
}

# Antibody-expression plots live in plots/<capture>_expression and are owned
# by the gated visualize_antibody rule. Clear expression-plot directories from
# a previous capture configuration while preserving the active capture (its
# own rule clears it) and all unrelated plot outputs.
remove_stale_antibody_plot_dirs <- function(plots_dir, current_capture) {
    assert_safe_output_path(plots_dir, "plots directory")
    if (!dir.exists(plots_dir)) {
        return(invisible(character(0)))
    }
    entries <- list.dirs(plots_dir, recursive = FALSE, full.names = TRUE)
    ab_dirs <- entries[grepl("_expression$", basename(entries))]
    if (!length(ab_dirs)) {
        return(invisible(character(0)))
    }
    if (nzchar(current_capture)) {
        active <- normalizePath(file.path(plots_dir, paste0(current_capture, "_expression")),
                                winslash = "/", mustWork = FALSE)
        ab_dirs <- ab_dirs[
            normalizePath(ab_dirs, winslash = "/", mustWork = FALSE) != active
        ]
    }
    for (d in ab_dirs) {
        assert_safe_output_path(d, "stale antibody plot directory")
        unlink(d, recursive = TRUE, force = TRUE)
        if (file.exists(d)) {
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
