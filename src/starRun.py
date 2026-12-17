import os
import re
import time

def starRun(args, paraDir):
    print("1. Running Star ......\t" + time.strftime("%Y-%m-%d %H:%M:%S"))

    outPath = os.path.join(args["outPath"], args["sampleName"])
    if not os.path.exists(os.path.join(outPath, "STAR")):
        os.system("mkdir " + os.path.join(outPath, "STAR"))

    os.chdir(os.path.join(outPath, "STAR"))
    fqStar = args["fq2"] if args["end"] == 3 or args["both"] == 0 else args["fq1"] + " " + args["fq2"]
    STAR_COMMAND = ("STAR --genomeDir " + paraDir["genomeDir"] + " --readFilesIn " + fqStar + " " +
                    "--outFilterMultimapScoreRange 1 --outFilterMultimapNmax 20 --alignIntronMax 500000 --alignSJDBoverhangMin 1 --outFilterMatchNminOverLread " +
                    paraDir["outFilterMatchNminOverLread"] + " --outFilterScoreMinOverLread " + paraDir["outFilterScoreMinOverLread"] +
                    " --outSAMstrandField intronMotif --outSAMattributes NH HI nM AS nM NM XS --outSAMunmapped Within --outSAMtype BAM Unsorted --outSAMheaderHD @HD VN:1.4 --twopassMode Basic --outReadsUnmapped Fastx --readFilesCommand zcat " +
                    "--outFileNamePrefix " + args["sampleName"] + " --runThreadN " + paraDir["runThreadN"] + " --sjdbOverhang " + paraDir["sjdbOverhang"])
    print("STAR_COMMAND:")
    print(STAR_COMMAND + " > STAR_" + args["sampleName"] + ".log")
    os.system(STAR_COMMAND + " > STAR_" + args["sampleName"] + ".log")
    print("STAR completed" + time.strftime("%Y-%m-%d %H:%M:%S"))
