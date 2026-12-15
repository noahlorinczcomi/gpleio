"""Convert a gent gene-gene correlation object (.rda) to a Parquet file.

gent (https://github.com/noahlorinczcomi/gent) ships, for each ancestry, a list
of 22 sparse symmetric matrices (Matrix::dsCMatrix, upper triangle stored), one
per autosome, of correlations between genes' GenT statistics. This writes them
as one long table with a row per stored entry (upper triangle and diagonal):

    chrom   int8     chromosome, 1-22
    i, j    int32    0-based positions of the two genes within the chromosome,
                     in gent's order (i <= j)
    gene_i  string   gene symbol at position i
    gene_j  string   gene symbol at position j
    r       float64  correlation; entries not stored are 0

Usage (inside the pixi environment, which has R and Matrix):

    pixi run python scripts/convert_gent_ld.py \
        ~/Documents/github/gent/data/EURGenTStatLD.rda \
        src/gpleio/data/eur_gene_ld.parquet
"""

import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

# Writes positions and gene names as CSV, and the correlations as raw little-endian
# doubles in the same order, so values transfer bit-for-bit with no decimal parsing.
R_EXPORT = r"""
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(Matrix))
e <- new.env(); obj <- load(args[1], envir = e)
stopifnot(length(obj) == 1)
x <- e[[obj]]
stopifnot(identical(names(x), paste0("chr", 1:22)))
out <- file(args[2], "w"); vals <- file(args[3], "wb")
writeLines("chrom,i,j,gene_i,gene_j", out)
for (k in 1:22) {
  m <- x[[k]]
  stopifnot(is(m, "dsCMatrix"), m@uplo == "U", identical(rownames(m), colnames(m)))
  s <- summary(m)  # stored (upper-triangle) entries, 1-based
  g <- rownames(m)
  writeLines(sprintf("%d,%d,%d,%s,%s", k, s$i - 1L, s$j - 1L, g[s$i], g[s$j]), out)
  writeBin(as.double(s$x), vals, endian = "little")
}
close(out); close(vals)
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("rda", type=Path, help="gent .rda file, e.g. EURGenTStatLD.rda")
    parser.add_argument("out", type=Path, help="output .parquet file")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory() as tmp:
        csv, bin_ = Path(tmp) / "entries.csv", Path(tmp) / "r.bin"
        subprocess.run(
            ["Rscript", "-e", R_EXPORT, str(args.rda.expanduser()), str(csv), str(bin_)], check=True
        )
        df = pd.read_csv(
            csv,
            dtype={
                "chrom": "int8",
                "i": "int32",
                "j": "int32",
                "gene_i": "string",
                "gene_j": "string",
            },
        )
        r = np.fromfile(bin_, dtype="<f8")
        if len(r) != len(df):
            raise RuntimeError(f"{len(df)} entries but {len(r)} correlations")
        df["r"] = r

    df = df.sort_values(["chrom", "i", "j"], ignore_index=True)
    table = pa.Table.from_pandas(df, preserve_index=False)
    table = table.replace_schema_metadata(
        {
            **(table.schema.metadata or {}),
            b"source": args.rda.name.encode(),
            b"description": (
                b"gent gene-gene correlations of GenT statistics; upper triangle incl. diagonal"
            ),
        }
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(table, args.out, compression="zstd", use_dictionary=["gene_i", "gene_j"])
    print(f"wrote {len(df)} entries for {df['chrom'].nunique()} chromosomes to {args.out}")


if __name__ == "__main__":
    main()
