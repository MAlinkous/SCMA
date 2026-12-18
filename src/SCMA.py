"""Run SCMA preprocessing for one sample or postprocessing for one dataset.

  python SCMA.py --mode preprocess -p parameters.txt -o /path/to/SCMA -n S1 --end 3 --fq1 /data/S1_R1.fastq.gz --fq2 /data/S1_R2.fastq.gz
  python SCMA.py --mode postprocess -o /path/to/SCMA -s samples.tsv

Run preprocess once per sample, then postprocess once for the dataset.
Use absolute FASTQ and output paths because preprocessing changes the working directory.
The first column of the tab-separated sample sheet must match the sample directory names.
Postprocessing writes 10x matrices to Result/<sample>/. Run kmer_filter.py and scma_decon.py separately.
"""

import argparse
import time
from pathlib import Path

def getargv(argv=None):
    """Parse the command line and preserve the argument names and types used by the SCMA modules."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, argument_default=argparse.SUPPRESS)
    parser.add_argument("--mode", choices=("preprocess", "postprocess"), required=True, help="Select the sample or dataset processing stage")
    parser.add_argument("-o", "--outPath", required=True, help="SCMA output directory shared by all samples in this dataset")

    pre = parser.add_argument_group("preprocess")
    pre.add_argument("-p", "--paraFile", help="SCMA parameter file")
    pre.add_argument("-n", "--sampleName", help="Sample name used for the output directory and file prefix")
    pre.add_argument("--end", type=int, choices=(3, 5), help="10x gene expression library type (3' or 5')")
    pre.add_argument("--fq0", help="Separate barcode FASTQ for 3' libraries with the UMI in --fq1")
    pre.add_argument("--fq1", help="Read 1 FASTQ containing the barcode and UMI, or the UMI when --fq0 is supplied")
    pre.add_argument("--fq2", help="Read 2 FASTQ containing transcript sequences")
    pre.add_argument("--star", type=int, choices=(0, 1), help="Run STAR before QC (1, default) or skip STAR (0)")
    pre.add_argument("--both", type=int, choices=(0, 1), help="For 5' libraries, analyze both mates (1, default) or only R2 (0) for microbial sequences")
    pre.add_argument("--clear", type=int, choices=(0, 1), help="Intermediate file cleanup after extraction (default: 1, remove selected intermediate files)")

    post = parser.add_argument_group("postprocess")
    post.add_argument("-s", "--samples", help="Tab-separated file with a header and sample names in the first column")

    # Only preprocessing receives these defaults. Downstream functions expect a dictionary with string paths.
    args = vars(parser.parse_args(argv))
    if args["mode"] == "preprocess":
        required = {"paraFile": "-p", "sampleName": "-n", "end": "--end", "fq1": "--fq1", "fq2": "--fq2"}
        args = {"star": 1, "clear": 1, "fq0": False, "both": 1, **args}
    else:
        required = {"samples": "-s"}

    missing = [option for key, option in required.items() if key not in args]
    if missing:
        parser.error(f"--mode {args['mode']} requires {', '.join(missing)}")
    return args

def main(argv=None):
    args = getargv(argv)

    if args["mode"] == "preprocess":
        # Load only the modules needed for this stage.
        from readParaFile import readParaFile
        from starRun import starRun
        from qc import qc
        from kraken2 import runKraken2
        from extractMicrobialReads import extractMicrobialReads

        (Path(args["outPath"]) / args["sampleName"]).mkdir(parents=True, exist_ok=True)
        paraDir = readParaFile(args["paraFile"])

        # 1. Optionally align reads to the host genome.
        if args["star"] == 1:
            starRun(args, paraDir)

        # 2. Extract barcodes and UMIs and perform read quality control.
        qc(args, paraDir)

        # 3. Screen for residual host and PhiX reads, then classify candidate microbial reads.
        runKraken2(args, paraDir)

        # 4. Extract microbial reads and their barcode and UMI records.
        extractMicrobialReads(args, paraDir)

    else:
        from genus_count import genus_count
        from write_results import writeMatrix

        # 5. Count microbial UMIs by barcode and genus for each sample.
        print("Running taxa_count ......\n" + time.strftime("%Y-%m-%d %H:%M:%S"))
        genus_count(args)

        # 6. Write one sparse 10x feature-barcode matrix per sample.
        print("Writing results ......\n" + time.strftime("%Y-%m-%d %H:%M:%S"))
        writeMatrix(args)

if __name__ == "__main__":
    print("START at " + time.strftime("%Y-%m-%d %H:%M:%S"))
    main()
    print("END at " + time.strftime("%Y-%m-%d %H:%M:%S"))
