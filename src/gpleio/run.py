import argparse
import random
import string
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from rich.progress import track
from scipy.stats import norm

from gpleio.data.gent_corrs import load_corrs
from gpleio.utils.data import (
    GENE_CHROM_COL,
    GENE_NAME_COL,
    NULL_MEAN_COL,
    NULL_VARIANCE_COL,
    PVALUE_COL,
    STATISTIC_COL,
    TRAIT_COL,
    add_chr_prefix,
    gene_positions,
    load_config,
    load_gbt,
)
from gpleio.utils.logging import get_logger, logger

_DEFAULT_GG_CORRS = "src/gpleio/data/eur_gene_ld.parquet"
Z_STATISTIC_COL = "z"
GENE_I_COL = "gene_i"
GENE_J_COL = "gene_j"
LD_CORR_COL = "r"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Gene-level pleiotropy analysis")
    parser.add_argument("--config", type=str, required=True, help="Path to the config YAML file")
    parser.add_argument(
        "--chromosomes",
        nargs="+",
        default=[str(i) for i in range(1, 23)],
        help="Chromosomes to analyze, e.g. 1 2 X or chr1 chr2 (default is 1-22)",
    )
    parser.add_argument(
        "--debug", action="store_true", default=False, help="If set, will just debug, not run"
    )
    return parser.parse_args()


def nowtime() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def random_string(k: int = 10):
    return "".join(random.choices(string.ascii_letters + string.digits, k=k))


def main(args: argparse.Namespace) -> None:
    config = load_config(args.config)
    get_logger(log_file=config["output"].get("log"))  # also log to file, if configured
    logger.info(f"Starting gPleio at {nowtime()}")

    # load gene-based test results for all traits
    gbt_cfg = config["gene_test_results"]
    # each trait: {file: <path>, n: <GWAS sample size>}
    gbt_paths = {trait: v["file"] for trait, v in gbt_cfg["files"].items()}
    gwas_ns = {trait: v["n"] for trait, v in gbt_cfg["files"].items()}
    _traits = ", ".join(f"{k} ({v}, n={gwas_ns[k]})" for k, v in gbt_paths.items())
    logger.info(f"Loading gene-based test results for {len(gbt_paths)} traits: {_traits}")
    gbt = load_gbt(
        paths=gbt_paths,
        gene_col=gbt_cfg["gene_col"],
        null_mean_col=gbt_cfg["null_mean_col"],
        null_variance_col=gbt_cfg["null_variance_col"],
        statistic_col=gbt_cfg["statistic_col"],
        pvalue_col=gbt_cfg.get("pvalue_col"),
    )
    logger.info(f"Loaded gene-based results with {len(gbt)} total rows")

    # drop duplicates
    _n_start = len(gbt)
    gbt[GENE_NAME_COL] = gbt[GENE_NAME_COL].str.upper()
    gbt = gbt.drop_duplicates(subset=[TRAIT_COL, GENE_NAME_COL], keep="first")
    _n_end = len(gbt)
    logger.info(f"{_n_start - _n_end} duplicated trait-gene rows dropped (first occurrence kept)")

    # attach gene positions
    _genome = config["params"]["use_genome"]
    _biotypes = config["params"]["use_gene_biotypes"]
    if not _biotypes:
        _biotypes = ["protein_coding"]
    logger.info(f"Loading positions for {', '.join(_biotypes)} in the {_genome} assembly")
    gpos = gene_positions(genome=_genome, biotypes=_biotypes)
    gpos[GENE_NAME_COL] = gpos[GENE_NAME_COL].str.upper()
    gpos = gpos.drop_duplicates(subset=GENE_NAME_COL, keep="first")
    logger.info(f"Loaded gene positions for {len(gpos)} genes")
    logger.info("Merging with gene-based test results to assign positions")
    gbt = pd.merge(gbt.copy(), gpos, how="left", on=GENE_NAME_COL).dropna()
    logger.info(
        f"{_n_end - len(gbt)} trait-gene rows dropped because they lack positional data "
        f"in GenomeKit {_genome}"
    )

    # transform for gaussian statistics
    if config["params"]["use_copula"]:
        logger.info("Transforming gene-based test p-values using a Gaussian copula")
        # z = Phi^{-1}(1 - p): one-sided, so small p -> large positive z.
        # Clip p away from 0 and 1 so z stays finite (isf(0) = inf, isf(1) = -inf).
        _eps = np.finfo(float).tiny
        _p = gbt[PVALUE_COL].astype(float)
        _n_clip = int(((_p < _eps) | (_p > 1 - 1e-16)).sum())
        if _n_clip > 0:
            logger.warning(f"{_n_clip} p-values were clipped to (0, 1) before the copula transform")
        gbt[Z_STATISTIC_COL] = norm.isf(_p.clip(lower=_eps, upper=1 - 1e-16))
    else:
        logger.info("Transforming gene-based test statistics using asymptotics")
        gbt[Z_STATISTIC_COL] = (gbt[STATISTIC_COL] - gbt[NULL_MEAN_COL]) / np.sqrt(
            gbt[NULL_VARIANCE_COL]
        )

    # load all gene-gene correlations
    gg_cfg = config["gene_gene_corrs"]
    _gg_col_map = {
        gg_cfg["chrom_col"]: GENE_CHROM_COL,
        gg_cfg["gene_i_col"]: GENE_I_COL,
        gg_cfg["gene_j_col"]: GENE_J_COL,
        gg_cfg["ld_col"]: LD_CORR_COL,
    }
    gg_path = gg_cfg.get("file")
    if not gg_path:
        logger.warning(
            "No path provided for gene-gene correlations; "
            f"using default packaged correlations: {_DEFAULT_GG_CORRS}"
        )
        gg_path = _DEFAULT_GG_CORRS
    logger.info(f"Loading gene-gene correlations from {gg_path}")
    gg_corrs = (
        load_corrs(path=gg_path).rename(columns=_gg_col_map).loc[:, list(_gg_col_map.values())]
    )
    gg_corrs[GENE_CHROM_COL] = add_chr_prefix(gg_corrs[GENE_CHROM_COL])

    # subset gg_corrs and gbt to just overlapping genes
    gg_corrs_genes = set(gg_corrs[GENE_I_COL]) | set(gg_corrs[GENE_J_COL])
    gbt_genes = set(gbt[GENE_NAME_COL])

    logger.info(f"{len(gbt_genes)} genes in the gene-based test results")
    logger.info(f"{len(gg_corrs_genes)} genes in the gene-gene correlation matrix")
    use_genes = gg_corrs_genes & gbt_genes
    logger.info(f"Proceeding with the {len(use_genes)} genes that overlap")

    gbt = gbt.copy().loc[gbt[GENE_NAME_COL].isin(use_genes), :]
    gg_corrs = gg_corrs.loc[
        gg_corrs[GENE_I_COL].isin(use_genes) & gg_corrs[GENE_J_COL].isin(use_genes), :
    ].copy()

    # make temp dir for passing data b/w python and R if on local
    tdir = f"{config['output']['tmp_dir'].rstrip('/')}/{random_string()}"
    if not tdir.startswith("gs://"):
        Path(tdir).mkdir(parents=True, exist_ok=True)

    # one fine-mapping run per chromosome
    def _chrom_key(x):
        return (0, int(x[3:]), "") if x[3:].isdigit() else (1, 0, x)

    wanted = set(add_chr_prefix(pd.Series(args.chromosomes)))
    available = set(gbt[GENE_CHROM_COL].unique())
    _missing = wanted - available
    if _missing:
        _missing_str = ", ".join(sorted(_missing, key=_chrom_key))
        logger.warning(f"No genes on requested chromosome(s) {_missing_str}; skipping them")

    rdf = []
    chroms = sorted(wanted & available, key=_chrom_key)
    for chrom in track(chroms, description="Processing chromsomes"):
        logger.info(f"Processing chromosome {chrom} at {nowtime()}")

        # write Z-statistic df in long format
        gbt_chr = gbt.loc[gbt[GENE_CHROM_COL] == chrom]
        logger.info(
            f"{gbt_chr[GENE_NAME_COL].nunique()} genes ({len(gbt_chr)} trait-gene rows) on {chrom}"
        )
        if len(gbt_chr) == 0:
            continue

        _z_pathi = f"{tdir}/{chrom}_z.csv"
        gbt_chr.to_csv(_z_pathi, index=False)

        # gene-gene corrs
        gg_chr = gg_corrs[gg_corrs[GENE_CHROM_COL] == chrom]
        _gg_pathi = f"{tdir}/{chrom}_r.csv"
        gg_chr.to_csv(_gg_pathi, index=False)

        # run mvSuSiE
        output_path = f"{tdir}/{chrom}_mvsusie.csv"
        cmd = [
            "pixi",
            "run",
            "mvsusie",
            # Z-stats
            "--z-file",
            _z_pathi,
            "--z-file-gene-col",
            GENE_NAME_COL,
            "--z-file-trait-col",
            TRAIT_COL,
            "--z-file-z-col",
            Z_STATISTIC_COL,
            # gene-gene corrs
            "--gene-gene-corrs-file",
            _gg_pathi,
            "--gene-gene-corrs-gene-i-col",
            GENE_I_COL,
            "--gene-gene-corrs-gene-j-col",
            GENE_J_COL,
            "--gene-gene-corrs-ld-col",
            LD_CORR_COL,
            # sample sizes, in the order traits first appear in the Z file, which is
            # the order mvsusie.R's pivot_wider gives the columns of Z
            "--gwas-ns",
            ",".join(str(gwas_ns[t]) for t in gbt_chr[TRAIT_COL].unique()),
            # output
            "--output-path",
            output_path,
        ]

        logger.info(f"Running {' '.join(cmd)}")
        subprocess.run(cmd, check=True)
        rdf.append(pd.read_csv(output_path))

    alldf = pd.concat(rdf, ignore_index=False)
    logger.info(f"{len(alldf)} rows in the fine-mapped dataframe")
    alldf.to_csv(config["output"]["results"], index=False)
    logger.info(f"saved {config['output']['results']}")


if __name__ == "__main__":
    args = parse_args()
    main(args)
