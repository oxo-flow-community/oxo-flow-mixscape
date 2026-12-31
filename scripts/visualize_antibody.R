#### load libraries & utility function
library("Seurat")
library("ggplot2")

# source utility functions
# source("workflow/scripts/utils.R")
# snakemake@source("./utils.R") # does not work when loaded as module (https://github.com/snakemake/snakemake/issues/2205)
source("scripts/utils.R")

# Ported from the optional antibody-expression block of upstream
# workflow/scripts/visualize.R (epigen/mixscape_seurat v2.0.3). Split into a
# separate gated rule so the conditionally-enabled plot directory is a
# declared output. Positional command-line arguments:
#   1  input ALL_object.rds
#   2  CalcPerturbSig.gene_col
#   3  CalcPerturbSig.nt_term
#   4  Antibody_Capture assay name (non-empty; rule is gated on it)
args <- commandArgs(TRUE)
if (length(args) != 4) {
    stop("expected 4 positional arguments: <ALL_object.rds> <gene_col> ",
         "<nt_term> <antibody_capture>; got ", length(args))
}
mixscape_object_path <- args[1]
gene_col <- args[2]
nt_term <- args[3]
antibody_capture_flag <- args[4]
if (!nzchar(antibody_capture_flag)) {
    stop("antibody_capture must be non-empty for visualize_antibody.R")
}
if (grepl("[/\\\\]", antibody_capture_flag)) {
    stop("antibody_capture must be a single assay name without path separators")
}

sample_dir <- dirname(mixscape_object_path)
assert_safe_output_path(sample_dir, "sample result directory")

# outputs (same directory name as the upstream conditional block)
plots_dir <- file.path(sample_dir, "plots")
assert_safe_output_path(plots_dir, "plots directory")
ab_expr_plot_path <- file.path(plots_dir, paste0(antibody_capture_flag, "_expression"))

# Fail closed on reruns: clear stale antibody-expression plots before
# recomputing so a failed rerun cannot leave old PNGs in the declared output.
# Refuse a misconfigured input that lies inside a declared output before
# clearing anything. Also remove expression-plot directories from a previous
# capture config.
assert_inputs_outside_outputs(
    mixscape_object_path,
    ab_expr_plot_path,
    label = "visualize_antibody inputs/outputs"
)
remove_stale_antibody_plot_dirs(plots_dir, antibody_capture_flag)
clear_output_directory(ab_expr_plot_path,
                       label = "antibody expression plot directory")

### load mixscape data
data <- readRDS(file = file.path(mixscape_object_path))
if (!(antibody_capture_flag %in% Assays(data))) {
    stop(sprintf("antibody_capture assay '%s' is not present in '%s' (assays: %s)",
                 antibody_capture_flag, mixscape_object_path,
                 paste(Assays(data), collapse = ", ")))
}
ensure_output_directory(ab_expr_plot_path,
                        label = "antibody expression plot directory")

width <- 5
height <- 3

# check if data is normalized, if not normalize the data
if (all(GetAssayData(object = data, slot = "counts", assay = antibody_capture_flag) ==
        GetAssayData(object = data, slot = "data", assay = antibody_capture_flag))) {
    data <- NormalizeData(data, normalization.method = "CLR", margin = 2,
                          assay = antibody_capture_flag)
}

# plot surface protein expression measurements split by mixscape class
DefaultAssay(object = data) <- antibody_capture_flag
Idents(object = data) <- gene_col
Idents(object = data) <- factor(
    x = Idents(data),
    levels = unique(c(nt_term, sort(levels(data))))
)

features <- rownames(GetAssayData(data, slot = "data", assay = antibody_capture_flag))

width <- 0.5 * length(unique(unlist(data[[gene_col]])))

for (feature in features) {
    tmp_violin_plot <- VlnPlot(object = data,
        features = feature,
        cols = c("coral3", "grey79", "grey39"),
        pt.size = 0,
        idents = NULL,
        sort = FALSE,
        assay = antibody_capture_flag,
        group.by = NULL,
        split.by = "mixscape_class.global",
        adjust = 1,
        y.max = NULL,
        same.y.lims = FALSE,
        log = FALSE,
        ncol = NULL,
        slot = "data",
        split.plot = FALSE,
        stack = FALSE,
        combine = FALSE,
        fill.by = "feature",
        flip = FALSE
    )[[1]] + theme(axis.text = element_text(size = 8),
                   legend.text = element_text(size = 8),
                   axis.title.y = element_text(size = 8),
                   axis.title.x = element_blank())

    ggsave_new(filename = feature,
               results_path = ab_expr_plot_path,
               plot = tmp_violin_plot,
               width = width,
               height = height)
}

# Fail closed if the declared plot directory is missing. It is created only
# after the assay is confirmed present, so a failed rerun leaves no placeholder.
validate_output_directories(ab_expr_plot_path,
                            label = "antibody expression plot directory")
