import os
import time
import re

def clearHumanReads(args):
    print("clearHumanReads at " + time.strftime("%Y-%m-%d %H:%M:%S"))
    outPath = os.path.join(args["outPath"], args["sampleName"])
    kraken2_first_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.first.output.txt"
    kraken2_unclassified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.unclassified.fa"
    kraken2_classified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.classified.fa"
    kraken2_unclassifiedHumanReads_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.unclassifiedHumanReads.fa"
    kraken2_unclassifiedNonHumanReads_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.unclassifiedNonHumanReads.fa"
    human_reads_loss = set()
    with open(kraken2_first_out) as fi_kraken2_first_out:
        for line in fi_kraken2_first_out:
            if line.startswith("U") and re.search(r"(\t9606:\d| 9606:\d)", line) or re.search(r"(\t2886930:\d| 2886930:\d)", line):
                human_reads_loss.add(line.strip().split("\t")[1])

    fo_kraken2_unclassifiedHumanReads_out = open(kraken2_unclassifiedHumanReads_out, "w")
    fo_kraken2_unclassifiedNonHumanReads_out = open(kraken2_unclassifiedNonHumanReads_out, "w")
    with open(kraken2_unclassified_out) as fi_kraken2_unclassified_out:
        for line in fi_kraken2_unclassified_out:
            if line.startswith(">") and line.strip().split(" ")[0][1:] in human_reads_loss:
                fo_kraken2_unclassifiedHumanReads_out.write(line)
                fo_kraken2_unclassifiedHumanReads_out.write(fi_kraken2_unclassified_out.readline())
            else:
                fo_kraken2_unclassifiedNonHumanReads_out.write(line)
                fo_kraken2_unclassifiedNonHumanReads_out.write(fi_kraken2_unclassified_out.readline())
    fo_kraken2_unclassifiedHumanReads_out.close()
    fo_kraken2_unclassifiedNonHumanReads_out.close()

    with open(kraken2_unclassifiedHumanReads_out) as fi_kraken2_unclassifiedHumanReads_out:
        HumanReads = fi_kraken2_unclassifiedHumanReads_out.read()
    with open(kraken2_classified_out, "a") as fo_kraken2_classified_out:
        fo_kraken2_classified_out.write(HumanReads)
    print("clearHumanReads at " + time.strftime("%Y-%m-%d %H:%M:%S"))


def runKraken2(args, paraDir):
    outPath = os.path.join(args["outPath"], args["sampleName"])
    print("2. Running Kraken2 ......\t" + time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    if not os.path.exists(os.path.join(outPath, "Kraken2")):
        os.system("mkdir " + os.path.join(outPath, "Kraken2"))

    ### 3.1 First kraken2
    fa = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_clean.fa"
    kraken2_first_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.first.output.txt"
    kraken2_unclassified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.unclassified.fa"
    kraken2_classified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.classified.fa"
    kraken2_first_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.first.report.txt"

    os.chdir(os.path.join(outPath, "Kraken2"))
    KRAKEN2_COMMAND_human = paraDir["kraken2_path"] + " --db " + paraDir["DB_human"] + " --threads " + paraDir["runThreadN"] + " --use-names --report-minimizer-data --output " + kraken2_first_out + " --unclassified-out " + kraken2_unclassified_out + " --classified-out " + kraken2_classified_out + " --report " + kraken2_first_report + " " + fa
    os.system(KRAKEN2_COMMAND_human)
    print("\n" + KRAKEN2_COMMAND_human + "\n")

    clearHumanReads(args)

    ### 3.2 Second kraken2
    fa_unclassified = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".first.unclassifiedNonHumanReads.fa"
    kraken2_second_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.output.txt"
    kraken2_classified_out = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".second.classified.fa"
    kraken2_second_report = os.path.join(outPath, "Kraken2") + "/" + args["sampleName"] + ".kraken2.second.report.txt"

    KRAKEN2_COMMAND_all = paraDir["kraken2_path"] + " --db " + paraDir["DB_all"] + " --threads " + paraDir["runThreadN"] + " --use-names --report-minimizer-data --confidence " + paraDir["confidence_score"] + " --output " + kraken2_second_out + " --classified-out " + kraken2_classified_out + " --report " + kraken2_second_report + " " + fa_unclassified
    os.system(KRAKEN2_COMMAND_all)
    print("\n" + KRAKEN2_COMMAND_all + "\n")

