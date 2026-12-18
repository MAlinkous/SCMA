# SCMA

**Single-Cell Microbial Analysis (SCMA)** identifies genus-level microbial RNA signals in human 10x Genomics single-cell RNA sequencing data. It generates a sparse count matrix for each sample, then filters genera across the dataset using sequence diversity and barcode-level UMI distributions.

## 1. Install SCMA and verify the environment

We recommend [Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html).
If your Bash session is not initialized for Micromamba, run `eval "$(micromamba shell hook --shell bash)"` before activation.

From the SCMA project root directory, create and activate the environment defined in [environment.yml](environment.yml).

```bash
micromamba create -n scma -f environment.yml --channel-priority strict -y
micromamba activate scma
```

Alternatively, you can use [Conda](https://docs.conda.io/), although dependency resolution may take considerably longer, particularly with older Conda versions using the classic solver.

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate scma
```

### Verify the installation

```bash
bash check_install.sh
```

The [installation check](check_install.sh) starts each required tool, imports the Python dependencies and SCMA modules, and runs all three SCMA commands with `--help`.
It requires no sequencing data or reference indexes. A successful check ends with `SCMA installation check passed.`
If a check fails, resolve the reported error and rerun the command.

| Step                                   | Software provided by the environment |
| -------------------------------------- | ------------------------------------ |
| Host alignment                         | STAR                                 |
| Read quality control                   | Cutadapt, BBDuk, fastp and PRINSEQ++ |
| Taxonomic classification               | Kraken 2                             |
| Counting, filtering and AnnData export | SciPy, Scanpy and AnnData            |

## 2. Configure references and library settings

Copy [parameters.example.txt](parameters.example.txt) and edit the copy for your system.

```bash
cp -i parameters.example.txt run_parameters.txt
```

| Parameter                     | Value to supply                                                                                                                    |
| ----------------------------- | ---------------------------------------------------------------------------------------------------------------------------------- |
| `runThreadN`                  | Set the thread count. The study used 40.                                                                                           |
| `genomeDir`                   | Absolute path to a STAR index for the human genome. The study used GRCh38.p13.                                                     |
| `DB_human`                    | Kraken 2 index for host screening                                                                                                  |
| `DB_all`                      | Kraken 2 classification index for microbial taxonomic classification                                                               |
| `kraken2_path`                | Keep `kraken2` when using the Conda environment, or supply the full executable path.                                               |
| `barcode_len`, `umi_len`      | Match the 10x chemistry.                                        |
| `sjdbOverhang`                | STAR splice junction overhang.                                                                                                     |
| `min_len`, `confidence_score` | Minimum trimmed read length and confidence score used for Kraken 2 microbial taxonomic classification. Defaults are 50 nt and 0.2. |

Use absolute paths without spaces or shell metacharacters throughout the workflow.

## 3. Prepare the STAR and Kraken 2 indexes

### STAR genome index

**Skip this step if you supply host-depleted reads with `--star 0`.**

When starting from raw FASTQ files, build or reuse a human genome index and set `genomeDir` to its directory in `run_parameters.txt`.
The study used GRCh38.p13. See [Generating genome indexes in the STAR manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf).

### Kraken 2 databases

SCMA uses two separate Kraken 2 databases.

- **`DB_human`** screens out residual human and PhiX reads. The study included GRCh38, highly variable human MHC sequences, curated human transcripts, human breakpoint junctions and PhiX.
- **`DB_all`** classifies the remaining reads. You can use the [standard Kraken 2 database](https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-2-database) for this step.

For this study, we built a [custom Kraken 2 database](https://github.com/DerrickWood/kraken2/wiki/Manual#custom-databases) for `DB_all` using the June 7, 2024 [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) collection.
We selected reference or representative genomes for archaeal, bacterial and fungal species and viral assemblies at scaffold level or higher.
We also included RefSeq plasmids, UniVec_Core and all sequences in `DB_human`. The standard database differs in taxonomic coverage and may yield different results.

## 4. Preprocess each sample

This example processes a 3′ library with the barcode and UMI in R1 and the transcript sequence in R2.

```bash
SCMA_DIR=/absolute/path/to/src
FASTQ=/absolute/path/to/fastqs
OUT=/absolute/path/to/scma_run
PARAMS=/absolute/path/to/run_parameters.txt

python "$SCMA_DIR/SCMA.py" --mode preprocess -p "$PARAMS" -o "$OUT" -n S1 --end 3 --fq1 "$FASTQ/S1_R1.fastq.gz" --fq2 "$FASTQ/S1_R2.fastq.gz"
```

For other library layouts, adjust the options below.

| Library layout | Options | Transcript reads analyzed |
| --- | --- | --- |
| 3′, barcode and UMI in R1 | `--end 3` | R2 |
| 3′, separate barcode FASTQ | `--end 3 --fq0 "$FASTQ/S1_barcode.fastq.gz"` | R2. Supply the UMI FASTQ as `--fq1`. |
| 5′, transcript sequence in both mates | `--end 5 --both 1` | R1 after barcode/UMI removal and R2 |
| 5′, transcript sequence in R2 only | `--end 5 --both 0` | R2. R1 supplies the barcode and UMI. |

Use `--star 0` to skip alignment when the input is already host-depleted.

## 5. Generate per-sample count matrices

Once all preprocessing jobs have finished, run `postprocess` once per dataset.
Pass `sample.txt` to `-s`. The file needs only one column, named `Sample`. List each sample ID used with `-n` in step 4 exactly once, one per row.

**Example `sample.txt`**

```text
Sample
S1
S2
S3
```

```bash
SCMA_DIR=/absolute/path/to/src
OUT=/absolute/path/to/scma_run
SAMPLES="$PWD/sample.txt"

python "$SCMA_DIR/SCMA.py" --mode postprocess -o "$OUT" -s "$SAMPLES"
```

Each nonempty sample produces `features.tsv.gz`, `barcodes.tsv.gz` and `matrix.mtx.gz` under `$OUT/Result/<sample>/`.
These 10x matrices contain genera as rows and barcodes as columns, before dataset-level filtering.

## 6. Filter genera by sequence diversity

```bash
python "$SCMA_DIR/kmer_filter.py" -o "$OUT" -s "$SAMPLES"
```

For each eligible genus, SCMA selects up to three samples with the highest read counts. It calculates MUK as the mean estimated number of distinct minimizers and MTUKR as the mean of the per-sample total-to-distinct minimizer ratios.

| Group | Retention criteria |
| --- | --- |
| Viral genera | MUK > 100 |
| Other genera | MUK > 1,000, or 200 < MUK ≤ 1,000 with MTUKR < 20 and mean read count < 1,000 |
| Explicit exclusions | `Gammaretrovirus` and `Betaretrovirus` are always removed |

The script writes a summary and an exclusion list to `$OUT/KmerFilter/`. SCMA-Decon reads the exclusion list in step 7. 
## 7. Run SCMA-Decon

Choose the barcode population for the analysis. Run each mode separately if you need both outputs.

### Cell-associated barcodes

Save the host cell IDs retained after quality control in `cells.txt`, one per line with no header, quotes or additional columns. Each ID must match `<sample>_<barcode>` exactly.

```text
S1_AAACCCAAGGAGAGTA-1
S1_AAACCCAAGGCTACGT-1
S2_AAACCCAAGGAGAGTA-1
```

<details>
<summary>Export cell IDs from Seurat or Scanpy</summary>

If the host object already uses the sample-prefixed IDs above, export its cell names directly.

```r
# Seurat
writeLines(colnames(host), "cells.txt")
```

```python
# Scanpy
from pathlib import Path
Path("cells.txt").write_text("\n".join(host.obs_names) + "\n", encoding="utf-8")
```

</details>

```bash
python "$SCMA_DIR/scma_decon.py" -o "$OUT" --mode cell -b "$PWD/cells.txt"
```


### All barcodes

Use every barcode in the microbial matrices, including barcodes outside the host cell list. No barcode file is required.

```bash
python "$SCMA_DIR/scma_decon.py" -o "$OUT" --mode all
```

### Adjust the filtering thresholds

SCMA-Decon evaluates each genus across the dataset using only its positive barcodes. The minimum barcode count always applies. By default, at least two of the three distributional criteria must pass.

| Mode | `--min-barcodes` | `--pi1` | `--pi2` | `--alpha` |
| --- | ---: | ---: | ---: | ---: |
| `cell` (default) | 50 | 0.78 | 0.91 | 2.60 |
| `all` | 100 | 0.80 | 0.93 | 2.88 |

- `--pi1` and `--pi2` set upper bounds on the fractions of positive barcodes with exactly one UMI and at most two UMIs, respectively.
- `--alpha` sets the upper bound on the fitted Zipf exponent.
- `--rule` accepts `any`, `two` or `all` for at least one, at least two or all three criteria. Use `pi1`, `pi2` or `alpha` to apply just that criterion.

To specify all cell-associated thresholds explicitly, use the command below in place of the default cell command.

```bash
python "$SCMA_DIR/scma_decon.py" -o "$OUT" --mode cell -b "$PWD/cells.txt" --min-barcodes 50 --pi1 0.78 --pi2 0.91 --alpha 2.60 --rule two
```
## 8. Read the results

| File under `$OUT` | Contents |
| --- | --- |
| `KmerFilter/<dataset>.ReadKmer.summary.top3.txt` | Sequence diversity metrics and `Filter_pass` for eligible genera |
| `KmerFilter/<dataset>.filtered_genera.txt` | Excluded genus names and taxonomic IDs |
| `SCMA_Decon/<dataset>.<mode>.stats.tsv` | Positive barcode count (`n`), `pi1`, `pi2`, `a_hat` |
| `SCMA_Decon/<dataset>.<mode>.filtered.h5ad` | Filtered barcode-by-genus count matrix and annotations |

Open the cell-associated output in Scanpy.

```python
import scanpy as sc

adata = sc.read_h5ad("/absolute/path/to/new_scma_run/SCMA_Decon/cohort1.cell.filtered.h5ad")
counts = adata.X
barcodes = adata.obs
genera = adata.var
settings = adata.uns["SCMA_Decon"]
```
