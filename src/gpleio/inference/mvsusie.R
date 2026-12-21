suppressWarnings(
    suppressPackageStartupMessages({
        library(optparse)
        library(dplyr)
        library(tidyr)
        library(mvsusieR)
    })
)


# Nearest positive semidefinite correlation matrix: clip eigenvalues at `eps`,
# then rescale so the diagonal is 1 again.
make_psd <- function(R, eps = 1e-6) {
    e <- eigen(R, symmetric = TRUE)
    n_neg <- sum(e$values < eps)
    if (n_neg == 0) {
        return(R)
    }
    message(
        "R is not positive semidefinite (min eigenvalue ", signif(min(e$values), 3),
        "); clipping ", n_neg, " eigenvalue(s) to ", eps
    )
    R2 <- e$vectors %*% (pmax(e$values, eps) * t(e$vectors))
    d <- sqrt(diag(R2))
    R2 <- R2 / outer(d, d)
    R2 <- (R2 + t(R2)) / 2
    dimnames(R2) <- dimnames(R)
    R2
}


optlist <- list(
    # GWAS sample sizes
    make_option(
        "--gwas-ns",
        type = "character",
        help = "Comma-separated list of GWAS sample sizes, order-matched to the column ordering of the Z-statistics file"
    ),
    # Z-statistics (long format)
    make_option(
        "--z-file",
        type = "character",
        default = NULL,
        help = "[required] Path to Z-statistics file (long-format; gene-Z pairs)"
    ),
    make_option(
        "--z-file-gene-col",
        type = "character",
        default = "gene",
        help = "Gene name column in the Z-statistics file (default='gene')"
    ),
    make_option(
        "--z-file-trait-col",
        type = "character",
        default = "trait",
        help = "Trait name column in the Z-statistics file (default='trait)"
    ),
    make_option(
        "--z-file-z-col",
        type = "character",
        default = "z",
        help = "Z-statistic name column in the Z-statistics file (default='z')"
    ),
    # gene-gene corrs (long format)
    make_option(
        "--gene-gene-corrs-file",
        type = "character",
        default = NULL,
        help = "[required] Path to the gene-gene correlations file (long-format; gene-gene pairs)"
    ),
    make_option(
        "--gene-gene-corrs-gene-i-col",
        type = "character",
        default = "gene_i",
        help = "Name of the column of gene i names (default='gene_i')"
    ),
    make_option(
        "--gene-gene-corrs-gene-j-col",
        type = "character",
        default = "gene_j",
        help = "Name of the column of gene j names (default='gene_j')"
    ),
    make_option(
        "--gene-gene-corrs-ld-col",
        type = "character",
        default = "r",
        help = "Name of the column of LD correlations (default='r')"
    ),
    # params
    make_option(
        "--ld-lambda",
        type = "numeric",
        default = 0.9,
        help = "Shrinkage factor on gene-gene correlation matrix"
    ),
    make_option(
        "--L-prop",
        type = "numeric",
        default = 0.1,
        help = "Prior proportion of causal genes on a given chromosome"
    ),
    # output
    make_option(
        "--output-path",
        type = "character",
        default = NULL,
        help = "[required] Full .csv path to the output file"
    )
)

# parse args
parser <- OptionParser(
    usage = "Rscript %prog --z-file <path> --gene-gene-corrs-file <path> --output-path <path> [options]",
    option_list = optlist,
    description = "Fit mvSuSiE to gene-level Z-statistics"
)
opt <- parse_args(parser, convert_hyphens_to_underscores = TRUE)
# dashes become underscores: --z-file -> opt$z_file

# optparse has no `required` flag, so check required options manually
required <- c("z_file", "gene_gene_corrs_file", "output_path")
missing_opts <- required[vapply(required, function(x) is.null(opt[[x]]), logical(1))]
if (length(missing_opts) > 0) {
    print_help(parser)
    stop(
        "Missing required option(s): ",
        paste0("--", gsub("_", "-", missing_opts), collapse = ", "),
        call. = FALSE
    )
}
for (f in c(opt$z_file, opt$gene_gene_corrs_file)) {
    if (!file.exists(f)) stop("File not found: ", f, call. = FALSE)
}

###
# debug
# opt <- list(
#     z_file = "/private/tmp/gpleio/fdVk5iPwp0/chr1_z.csv",
#     z_file_gene_col = "gene",
#     z_file_trait_col="trait",
#     z_file_z_col = "z",
#     gene_gene_corrs_file="/private/tmp/gpleio/fdVk5iPwp0/chr1_r.csv",
#     gene_gene_corrs_gene_i_col = "gene_i",
#     gene_gene_corrs_gene_j_col = "gene_j",
#     gene_gene_corrs_ld_col = "r",
#     output_path = "/tmp/gpleio/fdVk5iPwp0/susie_chrom1.csv",
#     ld_lambda=0.9,
#     L_prop=0.1,
#     gwas_ns="382472,6306"
# )
###


# load and reformat long-format data
z <- read.csv(opt$z_file) |>
    as_tibble() |>
    select(
        gene = !!sym(opt$z_file_gene_col),
        trait = !!sym(opt$z_file_trait_col),
        z = !!sym(opt$z_file_z_col)
    ) |>
    pivot_wider(
        id_cols = gene,
        names_from = trait,
        values_from = z
    ) |>
    drop_na()

rdf <- read.csv(opt$gene_gene_corrs_file) |>
    as_tibble() |>
    select(
        genei = !!sym(opt$gene_gene_corrs_gene_i_col),
        genej = !!sym(opt$gene_gene_corrs_gene_j_col),
        r = !!sym(opt$gene_gene_corrs_ld_col)
    ) |>
    pivot_wider(
        id_cols = genei,
        names_from = genej,
        values_from = r
    )

Rmat <- rdf |>
    select(-genei) |>
    as.matrix()
rownames(Rmat) <- rdf$genei

# subset to genes in both, in the same order (indexing by name also puts
# Rmat's columns in row order, which pivot_wider doesn't guarantee)
genes <- Reduce(intersect, list(z$gene, rownames(Rmat), colnames(Rmat)))
message(length(genes), " genes in both the Z-statistics and correlations")

Rmat <- Rmat[genes, genes]
Rmat[is.na(Rmat)] <- 0
R <- Rmat + t(Rmat) - diag(nrow(Rmat))
# gent stores correlations only for genes within ~0.5 Mb; with the rest set to 0,
# R is not positive semidefinite, so project it to the nearest one first
R <- opt$ld_lambda * R + (1 - opt$ld_lambda) * diag(nrow(R))
R <- make_psd(R)

Z <- z[match(genes, z$gene), ] |>
    select(-gene) |>
    as.matrix()
rownames(Z) <- genes

N <- as.numeric(unlist(strsplit(opt$gwas_ns, ",")))

# run mvsusie?
# fit <- mvsusie_rss(
#     Z = Z,
#     R = R,
#     N = N,
#     L = round(nrow(Z) * opt$L_prop)
# )

# run susie separately on each trait
fit_df <- tibble()
for (i in seq_len(ncol(Z))) {
    fit <- susie_rss(
        z = Z[, i],
        R = R,
        n = N[i],
        max_iter = 100,
        # 0.9, not 0.95: an effect that puts e.g. 93% on one gene otherwise has to
        # pad its set with uncorrelated genes, and the purity filter
        # (min_abs_corr = 0.5) then drops the whole set
        coverage = 0.9
    )
    # store (gene, pip, cs) as a dataframe
    # fit$sets$cs is a named list (e.g. L1, L3) of gene indices in each credible
    # set; genes in no credible set get NA (if sets overlap, the first one is kept)
    # GenT z-scores are one-sided (association can only raise them), so a credible
    # set whose effect is negative isn't a real signal: the fit uses it to cancel
    # signal R says should spill over from a correlated gene (e.g. FOXJ3 vs RIMKLA)
    effect_mean <- rowSums(fit$alpha * fit$mu) # posterior mean effect of each single effect
    cs_keep <- names(fit$sets$cs)[effect_mean[as.integer(sub("L", "", names(fit$sets$cs)))] > 0]
    cs <- rep(NA_character_, nrow(Z))
    for (cs_name in rev(cs_keep)) {
        cs[fit$sets$cs[[cs_name]]] <- cs_name
    }
    fit_df <- rbind(
        fit_df,
        tibble(
            trait = colnames(Z)[i],
            z = Z[, i],
            gene = rownames(Z),
            pip = unname(fit$pip),
            beta = unname(susie_get_posterior_mean(fit)),
            cs = cs
        )
    )
}

# save
write.csv(
    fit_df,
    opt$output_path,
    row.names = FALSE,
    quote = FALSE
)
cat("saved", opt$output_path, "\n", sep = "")
