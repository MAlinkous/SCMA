import os
import re

def readParaFile(filename):
    fi = open(filename)
    lines = fi.readlines()
    fi.close()
    paraDir = {}

    for line in lines:
        tag = line.split("=")[0].strip()

        if tag == "runThreadN":
            paraDir["runThreadN"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]

        ###### 1. STAR
        if tag == "genomeDir":
            paraDir["genomeDir"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "outFilterMatchNminOverLread":
            paraDir["outFilterMatchNminOverLread"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "outFilterScoreMinOverLread":
            paraDir["outFilterScoreMinOverLread"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "sjdbOverhang":
            paraDir["sjdbOverhang"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]

        ###### 2. Quality Control
        if tag == "min_len":
            paraDir["min_len"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "cutadapt":
            paraDir["cutadapt"] = re.split(r' *= *', line.strip(), maxsplit=1)[1].strip('"')
        if tag == "bbduk":
            paraDir["bbduk"] = re.split(r' *= *', line.strip(), maxsplit=1)[1].strip('"')
        if tag == "fastp":
            paraDir["fastp"] = re.split(r' *= *', line.strip(), maxsplit=1)[1].strip('"')
        if tag == "printseq":
            paraDir["printseq"] = re.split(r' *= *', line.strip(), maxsplit=1)[1].strip('"')

        ###### 3. Kraken2
        if tag == "kraken2_path":
            paraDir["kraken2_path"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "confidence_score":
            paraDir["confidence_score"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "confidence_score_fusion":
            paraDir["confidence_score_fusion"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "DB_all":
            paraDir["DB_all"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "DB_human":
            paraDir["DB_human"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]

        ###### 4. Barcode & UMI Length
        if tag == "barcode_len":
            paraDir["barcode_len"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]
        if tag == "umi_len":
            paraDir["umi_len"] = re.split(r' *= *', line.strip(), maxsplit=1)[1]

    return paraDir
