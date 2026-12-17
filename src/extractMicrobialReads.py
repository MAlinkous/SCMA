import gzip
import re
import os
import pandas as pd
from kreport2mpa import kreport2mpa
import sys
import time

def kreport2std(kraken2_second_report, kraken2_second_report_std):
    kreport = pd.read_csv(kraken2_second_report, sep = '\t',  header = None, dtype = str)
    kreportStd = kreport.drop(kreport.columns[[3,4]], axis = 1)
    kreportStd.to_csv(kraken2_second_report_std, sep='\t', index=False, header=None)

def extractOut(args):
    outPath = os.path.join(args["outPath"], args["sampleName"])
    kraken2_second_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.report.txt"
    kraken2_mpa_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.report.mpa.txt"
    kraken2_second_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.output.txt"
    kraken2_micro_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.microbiome.output.txt"

    micro_list = []
    with open(kraken2_mpa_report, 'r') as fi_kraken2_mpa_report:
        fi_kraken2_mpa_report_lines = fi_kraken2_mpa_report.readlines()
        for index,line in enumerate(fi_kraken2_mpa_report_lines):
            if re.search('k__Bacteria|k__Fungi|k__Viruses|k__Archaea', line):
                micro_list.append(index + 2)

    kreport = pd.read_csv(kraken2_second_report, sep='\t', header=None, dtype=str)
    taxids = kreport.iloc[:,6].tolist()
    taxid_list = [taxids[i] for i in micro_list]
    fo_kraken2_micro_out = open(kraken2_micro_out, "w")
    fi_kraken2_second_out = open(kraken2_second_out, "r")
    pattern_list = [r"\(taxid " + i + r"\)" for i in taxid_list]
    pattern = "|".join(pattern_list)

    for line in fi_kraken2_second_out:
        if re.search(pattern, line.strip().split("\t")[-3]):
            fo_kraken2_micro_out.write(line)
    fi_kraken2_second_out.close()
    fo_kraken2_micro_out.close()

def extractReads(args):
    outPath = os.path.join(args["outPath"], args["sampleName"])
    kraken2_second_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.report.txt"
    kraken2_mpa_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.report.mpa.txt"
    kraken2_classified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".second.classified.fa"
    kraken2_micro_reads = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".microbiome.fa"

    micro_list = []
    with open(kraken2_mpa_report, 'r') as fi_kraken2_mpa_report:
        fi_kraken2_mpa_report_lines = fi_kraken2_mpa_report.readlines()
        for index, line in enumerate(fi_kraken2_mpa_report_lines):
            if re.search('k__Bacteria|k__Fungi|k__Viruses|k__Archaea', line):
                micro_list.append(index + 2)

    kreport = pd.read_csv(kraken2_second_report, sep='\t', header=None, dtype=str)
    taxids = kreport.iloc[:, 6].tolist()
    taxid_list = [taxids[i] for i in micro_list]
    fo_kraken2_micro_reads = open(kraken2_micro_reads, "w")
    fi_kraken2_classified_out = open(kraken2_classified_out, "r")
    pattern_list = [r"taxid\|" + i + r"\n" for i in taxid_list]
    pattern = "|".join(pattern_list)

    for line in fi_kraken2_classified_out:
        if re.search(pattern, line):
            line2 = fi_kraken2_classified_out.readline()
            fo_kraken2_micro_reads.write(">" + line[1:] + line2)

    fi_kraken2_classified_out.close()
    fo_kraken2_micro_reads.close()

def getBarcodeKmerMicro(args):
    outPath = os.path.join(args["outPath"], args["sampleName"])

    bu_file = os.path.join(outPath, "QC") + "/" + args["sampleName"] + ".barcodeUMI.txt"
    bu_file_micro = os.path.join(outPath, "QC") + "/" + args["sampleName"] + ".barcodeUMI.microbiome.txt"
    kraken2_micro_reads = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".microbiome.fa"

    fi_kraken2_micro_reads = open(kraken2_micro_reads)
    fi_bu_file = open(bu_file)
    fo_bu_file_micro = open(bu_file_micro, "w")

    micro_buDir = {}
    for line in fi_bu_file:
        lines = line.strip().split("\t")
        micro_buDir[lines[0]] = line

    for line in fi_kraken2_micro_reads:
        if line.startswith(">"):
            fo_bu_file_micro.write(micro_buDir[line.strip().split(" ")[0][1:]])
    fi_kraken2_micro_reads.close()
    fi_bu_file.close()
    fo_bu_file_micro.close()

def extractMicrobialReads(args, paraDir):
    outPath = os.path.join(args["outPath"], args["sampleName"])

    kraken2_second_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.report.txt"
    kraken2_second_report_std = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.report.std.txt"
    kraken2_mpa_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.report.mpa.txt"

    kreport2std(kraken2_second_report, kraken2_second_report_std)
    kreport2mpa(kraken2_second_report_std, kraken2_mpa_report)
    extractOut(args)
    extractReads(args)
    getBarcodeKmerMicro(args)

    if args["clear"] == 1:
        command_clear1 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fastq"
        command_clear2 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fa"
        command_clear3 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*trim*"
        command_clear4 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + ".barcodeUMI.txt"

        command_clear6 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + "*first*"

        os.system(command_clear1)
        os.system(command_clear2)
        os.system(command_clear3)
        os.system(command_clear4)
        os.system(command_clear6)

    if args["clear"] == 2:
        command_clear1 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fastq"
        command_clear2 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fa"
        command_clear3 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*trim*"
        command_clear4 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + ".barcodeUMI.txt"
        command_clear5 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fq"

        command_clear6 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + "*first*"
        command_clear8 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".second.classified.fa"

        os.system(command_clear1 + " && " + command_clear2 + " && " + command_clear3 + " && " + command_clear4 + " && " + command_clear5 + " && " + command_clear6 + " && " + command_clear8)

    if args["clear"] == 3:
        command_clear1 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fastq"
        command_clear2 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fa"
        command_clear3 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*trim*"
        command_clear4 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + ".barcodeUMI.txt"
        command_clear5 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "QC") + "/" + args["sampleName"] + "*fq"

        command_clear6 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".first.classified.fa"
        command_clear7 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".first.unclassified.fa"
        #command_clear8 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.output.txt"
        command_clear9 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".first.unclassifiedNonHumanReads.fa"
        command_clear10 = "rm -rf " + os.path.join(args["outPath"], args["sampleName"], "Kraken2") + "/" + args["sampleName"] + ".second.classified.fa"

        os.system(command_clear1 + " && " + command_clear2 + " && " + command_clear3 + " && " + command_clear4 + " && " + command_clear5 + " && " + command_clear6+ " && " + command_clear7 + " && " + command_clear9 + " && " + command_clear10)


