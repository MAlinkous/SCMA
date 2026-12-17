"""Filter genera across one SCMA dataset using the k-mer exclusion list and barcode-level UMI counts.

  python scma_decon.py -o /path/to/SCMA -b cells.txt --mode cell

Use the same dataset prefix as kmer_filter.py. Each Result/<sample>/ directory must contain one 10x matrix.
For cell mode, supply one complete cell ID per line, e.g. Sample1_AAACCCAAGGAGAGTA-1, without a header or quotes.
The sample prefix must match the directory name exactly. Plain text and gzip (.gz) are supported.
SCMA_Decon/ receives a genus-level TSV and a filtered AnnData file containing barcodes positive for retained genera.
"""

import argparse
import gzip
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.optimize import minimize_scalar
from scipy.special import zeta

# Minimum positive barcodes, pi1, pi2 and Zipf exponent.
DEFAULTS = {"cell": (50, 0.78, 0.91, 2.60), "all": (100, 0.80, 0.93, 2.88)}
RULES = ("any", "two", "all", "pi1", "pi2", "alpha")

def read_cells(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as handle:
        return {line.strip() for line in handle if line.strip()}

def read_scma(root, kmer_file, barcode_file=None):
    folders = sorted(p for p in (root / "Result").iterdir() if p.is_dir() and not p.name.startswith("."))
    if not folders:
        raise ValueError(f"No sample folders found in {root / 'Result'}")
    with kmer_file.open(encoding="utf-8-sig") as handle:
        excluded = {line.split("\t", 1)[0].strip() for line in handle if line.strip()}
    cells = read_cells(barcode_file) if barcode_file else None
    parts = []
    for folder in folders:
        sample = folder.name
        x = sc.read_10x_mtx(folder, var_names="gene_symbols", make_unique=False, gex_only=False)
        x = x[:, ~x.var_names.isin(excluded)].copy()
        x.obs["Sample"] = sample
        x.obs["Barcode"] = x.obs_names
        x.obs_names = sample + "_" + x.obs_names
        if cells is not None:
            x.obs["cell_associated"] = x.obs_names.isin(cells)
        parts.append(x)
    return ad.concat(parts, join="outer", fill_value=0)

def fit_zipf(x):
    """Compute pi1, pi2 and the bounded discrete Zipf MLE from positive UMI counts."""
    if not len(x):
        return np.nan, np.nan, np.nan
    pi1, pi2 = np.mean(x == 1), np.mean(x <= 2)
    if pi1 == 1:
        return pi1, pi2, np.nan
    sum_log = np.log(x.astype(np.float64, copy=False)).sum()

    def negloglik(a):
        return a * sum_log + len(x) * np.log(zeta(a))

    fit = minimize_scalar(negloglik, bounds=(1.001, 20), method="bounded", options={"xatol": 1e-8})
    if not fit.success:
        raise RuntimeError(f"Zipf fit failed: {fit.message}")
    return pi1, pi2, fit.x

def decon(data, mode, rule="two", min_barcodes=None, pi1=None, pi2=None, alpha=None):
    params = (min_barcodes, pi1, pi2, alpha)
    minimum, t1, t2, ta = [d if v is None else v for v, d in zip(params, DEFAULTS[mode])]
    if minimum < 1 or not (0 <= t1 <= 1 and 0 <= t2 <= 1 and np.isfinite(ta) and ta > 1):
        raise ValueError("Require min_barcodes >= 1, pi1 and pi2 in [0, 1], and alpha > 1.")
    if mode == "cell" and "cell_associated" not in data.obs:
        raise ValueError("Cell-associated mode requires --barcodes.")
    subset = data[data.obs["cell_associated"].to_numpy(), :] if mode == "cell" else data
    if mode == "cell" and not subset.n_obs:
        raise ValueError("No matching cell-associated barcodes. Check sample prefixes and barcode suffixes.")
    matrix = subset.X.tocsc()
    records = []
    for j in range(matrix.shape[1]):
        x = matrix.data[matrix.indptr[j]:matrix.indptr[j + 1]]
        records.append((len(x), *fit_zipf(x)))
    stats = pd.DataFrame(records, index=data.var_names.copy(), columns=["n", "pi1", "pi2", "a_hat"])
    stats.index.name = "GenusName"
    passed = pd.DataFrame({"pi1": stats.pi1 <= t1, "pi2": stats.pi2 <= t2, "alpha": stats.a_hat <= ta})
    stats["N_pass"] = passed.sum(axis=1)
    minimum_pass = {"any": 1, "two": 2, "all": 3}
    decision = stats.N_pass >= minimum_pass[rule] if rule in minimum_pass else passed[rule]
    stats["Filter_pass"] = (stats.n >= minimum) & decision

    selected = stats.Filter_pass.to_numpy()
    keep = np.asarray(matrix[:, selected].sum(axis=1)).ravel() > 0
    result = subset[keep, selected].copy()
    result.var = stats.loc[stats.Filter_pass].copy()
    result.uns["SCMA_Decon"] = dict(mode=mode, rule=rule, min_barcodes=minimum, pi1=t1, pi2=t2, alpha=ta)
    return result, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-o", "--outPath", type=Path, required=True, help="SCMA directory containing Result/ and KmerFilter/")
    parser.add_argument("-d", "--dataset", default="SCMA", help="Dataset name")
    parser.add_argument("-b", "--barcodes", type=Path, help="One sample-prefixed cell ID per line (.txt or .gz). Required in cell mode.")
    parser.add_argument("-k", "--kmer-file", type=Path, help="Genus exclusion list (default: KmerFilter/<dataset>.filtered_genera.txt)")
    parser.add_argument("--mode", choices=DEFAULTS, default="cell", help="Use only matched cell barcodes (cell, default) or all SCMA barcodes (all)")
    parser.add_argument("--min-barcodes", type=int, help="Minimum genus-positive barcodes (cell: 50, all: 100)")
    parser.add_argument("--pi1", type=float, help="Upper bound for P(X = 1) (cell: 0.78, all: 0.80)")
    parser.add_argument("--pi2", type=float, help="Upper bound for P(X <= 2) (cell: 0.91, all: 0.93)")
    parser.add_argument("--alpha", type=float, help="Upper bound for the Zipf exponent (cell: 2.60, all: 2.88)")
    parser.add_argument("--rule", choices=RULES, default="two", help="Require any, at least two (default), all three, or one specified criterion")
    args = parser.parse_args()
    mode = args.mode
    if mode == "cell" and not args.barcodes:
        parser.error("--mode cell requires --barcodes")
    kmer_file = args.kmer_file or args.outPath / "KmerFilter" / f"{args.dataset}.filtered_genera.txt"
    try:
        data = read_scma(args.outPath, kmer_file, args.barcodes)
        result, stats = decon(data, mode, args.rule, args.min_barcodes, args.pi1, args.pi2, args.alpha)
    except (FileNotFoundError, ValueError) as error:
        parser.error(str(error))
    folder = args.outPath / "SCMA_Decon"
    folder.mkdir(exist_ok=True)
    prefix = folder / f"{args.dataset}.{mode}"
    stats.to_csv(f"{prefix}.stats.tsv", sep="\t", na_rep="NA")
    result.write_h5ad(f"{prefix}.filtered.h5ad", compression="gzip")
    print(f"{prefix}: {result.n_obs} positive barcodes, {result.n_vars}/{data.n_vars} genera retained")

if __name__ == "__main__":
    main()
