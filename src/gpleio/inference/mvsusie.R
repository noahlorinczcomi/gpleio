suppressWarnings(
    suppressPackageStartupMessages({
        library(optparse)
        library(dplyr)
        library(tidyr)
        library(mvsusieR)
    })
)


optlist <- list(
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
#     output_path = "/tmp/gpleio/fdVk5iPwp0/susie_chrom1.csv"
# )

###


# load and reformat long-format data
z <- read.csv(opt$z_file) %>%
    as_tibble() %>%
    select(
        gene = !!sym(opt$z_file_gene_col),
        trait = !!sym(opt$z_file_trait_col),
        z = !!sym(opt$z_file_z_col)
    ) %>%
    pivot_wider(
        id_cols = gene,
        names_from = trait,
        values_from = z
    ) %>%
    drop_na()

rdf <- read.csv(opt$gene_gene_corrs_file) %>%
    as_tibble() %>%
    select(
        genei = !!sym(opt$gene_gene_corrs_gene_i_col),
        genej = !!sym(opt$gene_gene_corrs_gene_j_col),
        r = !!sym(opt$gene_gene_corrs_ld_col)
    ) %>%
    pivot_wider(
        id_cols = genei,
        names_from = genej,
        values_from = r
    )



# re-format to wide


# run mvsusie


# clean results


# save
