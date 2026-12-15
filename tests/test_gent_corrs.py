"""Tests for gpleio.data.gent_corrs."""

import numpy as np
import pandas as pd
import pytest

from gpleio.data.gent_corrs import gent_corr_matrix, load_corrs


@pytest.fixture(scope="module")
def corrs():
    return load_corrs()


def test_load_corrs_default_and_path_agree(corrs, tmp_path):
    assert list(corrs.columns) == ["chrom", "i", "j", "gene_i", "gene_j", "r"]
    assert len(corrs) == 160434
    path = tmp_path / "copy.parquet"
    corrs.to_parquet(path)
    pd.testing.assert_frame_equal(load_corrs(path), corrs)


def test_matrix_follows_requested_order(corrs):
    genes = ["OR4F29", "OR4F5", "SAMD11"]
    R = gent_corr_matrix(corrs, 1, genes)
    assert list(R.index) == genes and list(R.columns) == genes
    assert np.allclose(np.diag(R), 1)
    assert np.allclose(R, R.T)
    stored = corrs.query("chrom == 1 and gene_i == 'OR4F5' and gene_j == 'OR4F29'")["r"].item()
    assert R.loc["OR4F5", "OR4F29"] == R.loc["OR4F29", "OR4F5"] == stored


def test_matches_full_chromosome_matrix(corrs):
    c = corrs[corrs["chrom"] == 21]
    n = c["j"].max() + 1
    full = np.zeros((n, n))
    full[c["i"], c["j"]] = c["r"]
    full[c["j"], c["i"]] = c["r"]
    names = c[c["i"] == c["j"]].sort_values("i")["gene_i"].to_numpy()
    idx = np.random.default_rng(0).permutation(n)[:40]
    R = gent_corr_matrix(corrs, "chr21", names[idx])
    np.testing.assert_array_equal(R.to_numpy(), full[np.ix_(idx, idx)])


def test_unstored_pairs_are_zero(corrs):
    # first and last gene on chromosome 1 are far apart; no entry is stored
    c = corrs[(corrs["chrom"] == 1) & (corrs["i"] == corrs["j"])].sort_values("i")
    first, last = c["gene_i"].iloc[0], c["gene_i"].iloc[-1]
    assert gent_corr_matrix(corrs, 1, [first, last]).loc[first, last] == 0


def test_errors(corrs):
    with pytest.raises(KeyError, match="not on chromosome 2"):
        gent_corr_matrix(corrs, 2, ["OR4F5"])  # chromosome 1 gene
    with pytest.raises(KeyError, match="chromosome 23"):
        gent_corr_matrix(corrs, 23, ["OR4F5"])
    with pytest.raises(ValueError, match="duplicate"):
        gent_corr_matrix(corrs, 1, ["OR4F5", "OR4F5"])
