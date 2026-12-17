"""Filter microbial genera across one SCMA dataset using Kraken 2 reports.

  python kmer_filter.py -o /path/to/SCMA -s samples.txt

Provide a text file with one unique sample per row in the Sample column.
For each genus with >50 reads in at least two samples, select up to three samples with the highest read counts.
Calculate MUK and MTUKR from the distinct minimizer counts and total-to-distinct minimizer ratios.
Write the genus summary and the list of excluded genera and their taxonomic IDs to KmerFilter/.
"""

import argparse
from pathlib import Path
import pandas as pd

COLUMNS = ["Sample", "ReadNum", "AllKmerNum", "UniqueKmerNum", "UniqueRatio", "GenusTaxid", "GenusName", "Domain"]
EXCLUDED = {"Gammaretrovirus", "Betaretrovirus"}

def read_reports(out_path, sample_file):
    samples = pd.read_csv(sample_file, sep="\t", dtype=str)
    rows = []
    for sample in samples["Sample"].str.strip():
        path = out_path / sample / "Kraken2" / f"{sample}.kraken2.second.report.txt"
        domain = None
        with path.open(encoding="utf-8-sig") as handle:
            for line in handle:
                _, reads, _, total, unique, rank, taxid, name = (x.strip() for x in line.split("\t"))
                if rank == "D":
                    domain = name
                elif rank == "G":
                    rows.append([sample, int(reads), int(total), int(unique), None, taxid, name, domain])
    data = pd.DataFrame(rows, columns=COLUMNS)
    data["UniqueRatio"] = data["AllKmerNum"] / data["UniqueKmerNum"]
    return data

def summarize(data):
    eligible = data[data["ReadNum"] > 50]
    eligible = eligible[eligible.groupby("GenusName").transform("size") >= 2]
    top = eligible.sort_values("ReadNum", ascending=False, kind="mergesort").groupby("GenusName").head(3)
    summary = top.groupby("GenusName", as_index=False).agg(
        GenusTaxid=("GenusTaxid", "first"), Domain=("Domain", "first"),
        ReadNum_mean=("ReadNum", "mean"), AllKmerNum_mean=("AllKmerNum", "mean"),
        MUK=("UniqueKmerNum", "mean"), MTUKR=("UniqueRatio", "mean")
    )

    viral = summary["Domain"] == "Viruses"
    muk = summary["MUK"]
    g1 = (viral & (muk > 100)) | (~viral & (muk > 1000))
    g2 = ~viral & (muk > 200) & (muk <= 1000) & (summary["MTUKR"] < 20) & (summary["ReadNum_mean"] < 1000)
    summary["Filter_pass"] = (g1 | g2) & ~summary["GenusName"].isin(EXCLUDED)

    retained = summary.loc[summary["Filter_pass"], "GenusName"]
    excluded = data.loc[~data["GenusName"].isin(retained), ["GenusName", "GenusTaxid"]].drop_duplicates().sort_values("GenusName")

    return summary, excluded

def kmer_filter(args):
    out_path = Path(args["outPath"])
    dataset = args.get("dataset") or "SCMA"
    data = read_reports(out_path, args["samples"])
    summary, excluded = summarize(data)

    folder = out_path / "KmerFilter"
    folder.mkdir(parents=True, exist_ok=True)

    summary.to_csv(folder / f"{dataset}.ReadKmer.summary.top3.txt", sep="\t", index=False)
    excluded.to_csv(folder / f"{dataset}.filtered_genera.txt", sep="\t", index=False, header=False)

    return excluded

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Dataset-level microbial k-mer filtering")
    parser.add_argument("-o", "--outPath", required=True, help="SCMA output directory")
    parser.add_argument("-s", "--samples", required=True, help="file with a Sample column")
    parser.add_argument("-d", "--dataset", default="SCMA", help="Dataset name")
    kmer_filter(vars(parser.parse_args()))