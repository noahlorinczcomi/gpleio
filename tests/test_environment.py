"""Checks that the package and its R dependencies are installed correctly."""

import shutil
import subprocess
import tomllib
from pathlib import Path

import gpleio

ROOT = Path(__file__).resolve().parents[1]


def test_version_matches_pyproject():
    # release-please bumps both; they must never drift apart
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    assert gpleio.__version__ == project["version"]


def test_r_packages_load():
    rscript = shutil.which("Rscript")
    assert rscript, "Rscript not found; run inside the pixi environment"
    out = subprocess.run(
        [
            rscript,
            "-e",
            'for (p in c("susieR", "mvsusieR")) cat(p, as.character(packageVersion(p)), "\\n")',
        ],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    versions = dict(line.split() for line in out.strip().splitlines())
    assert set(versions) == {"susieR", "mvsusieR"}


def test_mvsusie_rss_recovers_shared_gene():
    # 20 genes, 3 traits; gene 5 affects traits 1 and 2 only
    script = r"""
    suppressPackageStartupMessages(library(mvsusieR))
    set.seed(1)
    G <- 20; K <- 3
    R <- 0.6^abs(outer(1:G, 1:G, "-"))
    b <- matrix(0, G, K); b[5, ] <- c(5, 4, 0)
    Z <- R %*% b + t(chol(R)) %*% matrix(rnorm(G * K), G, K)
    fit <- suppressMessages(suppressWarnings(mvsusie_rss(
      Z, R, N = 1e5, prior_variance = create_mixture_prior(R = K),
      residual_variance = diag(K), L = 5, verbose = FALSE)))
    cat(which.max(fit$pip), max(fit$pip), fit$single_effect_lfsr[1, ], "\n")
    """
    out = subprocess.run(
        ["Rscript", "-e", script], capture_output=True, text=True, check=True
    ).stdout.split()
    top, pip, lfsr = int(out[0]), float(out[1]), [float(x) for x in out[2:5]]
    assert top == 5 and pip > 0.95
    assert lfsr[0] < 0.05 and lfsr[1] < 0.05 and lfsr[2] > 0.5


def test_citation_version_matches_pyproject():
    # release-please bumps CITATION.cff's version along with pyproject.toml
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    lines = (ROOT / "CITATION.cff").read_text().splitlines()
    cff_version = next(x.split(":", 1)[1].strip() for x in lines if x.startswith("version:"))
    assert cff_version.strip("'\"") == project["version"]
