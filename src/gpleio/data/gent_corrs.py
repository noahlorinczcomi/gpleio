"""Gene-gene correlations of GenT statistics, from gent.

The data are stored as a long table (see scripts/convert_gent_ld.py) with one
row per stored entry of each chromosome's symmetric correlation matrix (upper
triangle and diagonal): chrom, i, j (0-based gene positions), gene_i, gene_j
and r. Pairs that are not stored have correlation 0.
"""

from collections.abc import Sequence
from importlib.resources import as_file, files
from os import PathLike

import numpy as np
import pandas as pd

#: The packaged European-ancestry correlations, used when no path is given.
EUR_GENE_LD = "eur_gene_ld.parquet"


def load_corrs(path: str | PathLike | None = None) -> pd.DataFrame:
    """Load a gene-gene correlation table.

    Parameters
    ----------
    path
        Parquet file written by ``scripts/convert_gent_ld.py``. If omitted,
        the European-ancestry correlations packaged with gPleio are loaded.

    Returns
    -------
    pandas.DataFrame
        The full table, with columns ``chrom``, ``i``, ``j``, ``gene_i``,
        ``gene_j`` and ``r``.
    """
    if path is None:
        with as_file(files(__package__).joinpath(EUR_GENE_LD)) as packaged:
            return pd.read_parquet(packaged)
    return pd.read_parquet(path)


def gent_corr_matrix(corrs: pd.DataFrame, chrom: int | str,
                     genes: Sequence[str]) -> pd.DataFrame:
    """Correlation matrix among chosen genes on one chromosome.

    Parameters
    ----------
    corrs
        Output of :func:`load_corrs`.
    chrom
        Chromosome, as ``21`` or ``"chr21"``.
    genes
        Gene names, all on ``chrom``. The matrix's rows and columns follow
        this order.

    Returns
    -------
    pandas.DataFrame
        Symmetric ``len(genes) x len(genes)`` matrix with unit diagonal,
        indexed by gene on both axes. Pairs not stored in ``corrs`` are 0.

    Raises
    ------
    ValueError
        If ``genes`` has duplicates.
    KeyError
        If the chromosome isn't in ``corrs``, or any gene isn't on it.
    """
    genes = list(genes)
    dup = pd.Index(genes)[pd.Index(genes).duplicated()].unique().tolist()
    if dup:
        raise ValueError(f"duplicate genes: {dup}")

    k = int(str(chrom).removeprefix("chr"))
    c = corrs[corrs["chrom"] == k]
    if c.empty:
        raise KeyError(f"chromosome {chrom!r} not found")

    # each gene's position on the chromosome, from its diagonal entry
    diag = c[c["i"] == c["j"]]
    pos = pd.Series(diag["i"].to_numpy(), index=diag["gene_i"].to_numpy())
    missing = [g for g in genes if g not in pos.index]
    if missing:
        raise KeyError(f"{len(missing)} gene(s) not on chromosome {k}: {missing}")

    # map chromosome positions to positions in the requested order
    want = pd.Series(np.arange(len(genes)), index=pos[genes].to_numpy())
    keep = c["i"].isin(want.index) & c["j"].isin(want.index)
    a = want[c.loc[keep, "i"]].to_numpy()
    b = want[c.loc[keep, "j"]].to_numpy()

    R = np.zeros((len(genes), len(genes)))
    R[a, b] = c.loc[keep, "r"].to_numpy()
    R[b, a] = R[a, b]
    return pd.DataFrame(R, index=genes, columns=genes)
