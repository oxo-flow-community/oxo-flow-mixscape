#### load libraries & utility function
library("Seurat")
library("ggplot2")
library("patchwork")

# source utility functions
# source("workflow/scripts/utils.R")
# snakemake@source("./utils.R") # does not work when loaded as module (https://github.com/snakemake/snakemake/issues/2205)
source("scripts/utils.R")

# Ported from upstream workflow/scripts/visualize.R (epigen/mixscape_seurat
# v2.0.3). The upstream script reads snakemake@input/output/config; this port
# receives the same values as positional command-line arguments in a fixed
# order:
#   1  input ALL_object.rds
#   2  CalcPerturbSig.gene_col
#   3  CalcPerturbSig.nt_term
#   4  RunMixscape.prtb_type
#   5  CalcPerturbSig.split_by_col
#   6  RunMixscape.split_by_col
#   7  Antibody_Capture ("" disables antibody plots; used for stale-dir cleanup)
args <- commandArgs(TRUE)
if (length(args) != 7) {
    stop("expected 7 positional arguments: <ALL_object.rds> <gene_col> ",
         "<nt_term> <prtb_type> <cps_split_by_col> <mixscape_split_by_col> ",
         "<antibody_capture>; got ", length(args))
}
mixscape_object_path <- args[1]
sample_dir <- dirname(mixscape_object_path)
assert_safe_output_path(sample_dir, "sample result directory")

# parameters
calcPerturbSig_params <- list(
    gene_col = args[2],
    nt_term = args[3],
    split_by_col = args[5]
)
runMixscape_params <- list(
    prtb_type = args[4],
    split_by_col = args[6]
)
antibody_capture_flag <- args[7]

# outputs (same names as upstream; derived from the sample result dir)
plots_dir <- file.path(sample_dir, "plots")
assert_safe_output_path(plots_dir, "plots directory")
prtb_score_plot_path <- file.path(plots_dir, "PerturbScore")
post_prob_plot_path <- file.path(plots_dir, "PosteriorProbability")

# Clear stale plot directories before recomputing. A failed rerun or a
# changed gene/split configuration must not leave old per-gene PNGs behind.
# Refuse a misconfigured input that lies inside a declared output before
# clearing anything. Optional antibody-expression directories are owned by the
# gated visualize_antibody rule; remove directories from a previous capture
# config.
assert_inputs_outside_outputs(
    mixscape_object_path,
    c(prtb_score_plot_path, post_prob_plot_path),
    label = "visualize inputs/outputs"
)
clear_output_directory(prtb_score_plot_path, label = "PerturbScore plot directory")
clear_output_directory(post_prob_plot_path, label = "PosteriorProbability plot directory")
remove_stale_antibody_plot_dirs(plots_dir, antibody_capture_flag)

### load mixscape data
data <- readRDS(file = file.path(mixscape_object_path))
Idents(data) <- "mixscape_class"
ensure_output_directory(prtb_score_plot_path, label = "PerturbScore plot directory")
ensure_output_directory(post_prob_plot_path, label = "PosteriorProbability plot directory")

### Visualize Mixscape analysis results

# plot specifications
width <- 5
height <- 3

# Explore the perturbation scores of cells.
for (split_by in c("default", calcPerturbSig_params[["split_by_col"]], runMixscape_params[["split_by_col"]])){
    if (split_by==''){
        next
    }

    if (split_by=="default"){
        split_by <- NULL
    }

    perturb_scores <- list()

    for (gene in unique(unlist((data[[calcPerturbSig_params[["gene_col"]]]])))){

        # skip the gene if NT, only KO or NP cells exist, or one group (KO,NP) have only one cell
        if (gene==calcPerturbSig_params[["nt_term"]] | length(unique(data$mixscape_class.global[data[[calcPerturbSig_params[["gene_col"]]]]==gene]))==1 | sum(table(data$mixscape_class.global[data[[calcPerturbSig_params[["gene_col"]]]]==gene])==1)>0){
            next
        }

        # plot perturbation scores for each target gene
        tmp_perturb_scores <- PlotPerturbScore(
          object = data,
          target.gene.class = calcPerturbSig_params[["gene_col"]],
          target.gene.ident = gene,
          mixscape.class = "mixscape_class",
          col = "orange2",
          split.by = split_by,
          before.mixscape = FALSE,
          prtb.type = runMixscape_params[["prtb_type"]]
        ) + custom_theme + theme(legend.title = element_blank())

        ggsave_new(filename = paste0(gene,"_",split_by),
               results_path=prtb_score_plot_path,
               plot=tmp_perturb_scores,
               width=width,
               height=height)
    }
}


# Inspect the posterior probability values in NP and KO cells.
for (split_by in c("default", calcPerturbSig_params[["split_by_col"]], runMixscape_params[["split_by_col"]])){
    if (split_by==''){
        next
    }

    if (split_by=="default"){
        split_by <- NULL
    }
    post_probs <- list()

    for (gene in unique(unlist((data[[calcPerturbSig_params[["gene_col"]]]])))){

        if (gene==calcPerturbSig_params[["nt_term"]]){
            next
        }

        # posterior probability values for each target gene
        tmp_p <- VlnPlot(
            object = data,
            features = "mixscape_class_p_ko",
            idents = c(calcPerturbSig_params[["nt_term"]], unique(data[["mixscape_class"]][data[[calcPerturbSig_params[["gene_col"]]]]==gene])),
            split.by=split_by
        ) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          axis.text = element_text(size = 8),
          legend.text = element_text(size=8),
          plot.title = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank())

        if (is.null(split_by)){
            tmp_p <- tmp_p + NoLegend()
        }else{
            tmp_p <- tmp_p
        }

        ggsave_new(filename = paste0(gene,"_",split_by),
               results_path=post_prob_plot_path,
               plot=tmp_p,
               width=width,
               height=height)

    }
}

# Fail closed if the declared plot directories are missing; they may be
# legitimately empty when every gene is skipped by the upstream conditions.
validate_output_directories(c(prtb_score_plot_path, post_prob_plot_path),
                            label = "visualize plot directories")
