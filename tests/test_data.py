"""Checks the packaged gene-gene correlation data."""

from importlib.resources import files

import numpy as np
import pandas as pd


def load_eur():
    with files("gpleio").joinpath("data/eur_gene_ld.parquet").open("rb") as f:
        return pd.read_parquet(f)


def test_eur_gene_ld_structure():
    df = load_eur()
    assert list(df.columns) == ["chrom", "i", "j", "gene_i", "gene_j", "r"]
    assert sorted(df["chrom"].unique()) == list(range(1, 23))
    assert (df["i"] <= df["j"]).all()  # upper triangle only
    assert df["gene_i"].str.cat(df["gene_j"]).notna().all()
    diag = df[df["i"] == df["j"]]
    assert np.allclose(diag["r"], 1)
    # every gene has its diagonal entry, and names are unique within each chromosome
    for _, d in diag.groupby("chrom"):
        assert sorted(d["i"]) == list(range(len(d)))
        assert d["gene_i"].is_unique
    assert len(diag) == 17384
    assert df["r"].between(0, 1).all()


def test_eur_gene_ld_rebuilds_symmetric_matrix():
    df = load_eur()
    c = df[df["chrom"] == 21]
    n = c["j"].max() + 1
    R = np.zeros((n, n))
    R[c["i"], c["j"]] = c["r"]
    R[c["j"], c["i"]] = c["r"]
    genes = c[c["i"] == c["j"]].sort_values("i")["gene_i"].tolist()
    assert R.shape == (202, 202) and genes[:3] == ["IGHV1OR21-1", "TPTE", "POTED"]
    assert np.allclose(R, R.T) and np.allclose(np.diag(R), 1)
