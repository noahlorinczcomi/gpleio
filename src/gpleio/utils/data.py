import os
import yaml
import pandas as pd
import genome_kit as gk
from typing import Optional


GENE_NAME_COL = "gene"
GENE_ID_COL = "gene_id"
GENE_CHROM_COL = "chrom"
GENE_START_COL = "start"
GENE_END_COL = "end"

NULL_MEAN_COL = "null_mean"
NULL_VARIANCE_COL = "null_variance"
STATISTIC_COL = "statistic"
PVALUE_COL = "pvalue"
TRAIT_COL = "trait"


def load_config(config_path: str) -> dict:
    with open(config_path, 'r') as file:
        config = yaml.safe_load(file)
    return config


def gene_positions(
    genome: str,
    biotypes: list[str] = ["protein_coding"]
) -> pd.DataFrame:
    """
    Load gene positions in a specific genome assembly.
    """
    if not biotypes:
        raise ValueError("biotypes must be a non-empty list of strings")
    
    df = pd.DataFrame(
        {
            GENE_NAME_COL: i.name,
            GENE_ID_COL: i.id,
            GENE_CHROM_COL: i.chrom,
            GENE_START_COL: i.start,
            GENE_END_COL: i.end,
        }
        for i in gk.Genome(genome).genes
        if i.type in biotypes
    )
    
    if len(df) == 0:
        raise ValueError(f"No genes found for genome '{genome}' with biotypes {biotypes}")

    return df


def load_gbt(
    paths: dict[str, str],
    gene_col: str = "gene",
    null_mean_col: str = "null_mean",
    null_variance_col: str = "null_variance",
    statistic_col: str = "statistic",
    pvalue_col: Optional[str] = "pvalue"
) -> pd.DataFrame:
    """Load gene-based test results for each trait and stack them in long format.

    `paths` maps trait name -> file path; the trait name goes in the TRAIT_COL column.
    """
    _col_map = {
        gene_col: GENE_NAME_COL,
        null_mean_col: NULL_MEAN_COL,
        null_variance_col: NULL_VARIANCE_COL,
        statistic_col: STATISTIC_COL,
    }
    if pvalue_col is not None:
        _col_map[pvalue_col] = PVALUE_COL

    def _loader(path: str):
        path = os.path.expanduser(path)
        if path.endswith(".parquet"):
            return pd.read_parquet(path)
        elif path.endswith(".csv"):
            return pd.read_csv(path)
        elif path.endswith(".tsv"):
            return pd.read_csv(path, sep="\t")
        else:
            return pd.read_csv(path, engine="python", sep=None)

    frames = []
    for name, path in paths.items():
        df = _loader(path)
        missing = [c for c in _col_map if c not in df.columns]
        if missing:
            raise KeyError(f"{path} (trait {name!r}) is missing column(s): {missing}")
        df = df.loc[:, list(_col_map)].rename(columns=_col_map)
        df[TRAIT_COL] = name
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def add_chr_prefix(series: pd.Series) -> pd.Series:
    return series.astype(str).map(lambda x: x if x.startswith("chr") else f"chr{x}")

