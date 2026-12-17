import os

def reshapeFQPaired(args):
    outPath = os.path.join(args["outPath"], args["sampleName"])
    fq1 = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_prin1_good_out.fastq")
    fq2 = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_prin2_good_out.fastq")
    fq = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_clean.fa", "w")

    fq1_seqs = {}
    fq2_seqs = {}

    for line in fq1:
        if line.startswith("@"):
            seq_id = line.split(" ")[0][1:]
            fq1_seqs[seq_id] = []
            fq1_seqs[seq_id].append(fq1.readline())
            line_temp = fq1.readline()
            line_temp = fq1.readline()

    for line in fq2:
        if line.startswith("@"):
            seq_id = line.split(" ")[0][1:]
            fq2_seqs[seq_id] = []
            fq2_seqs[seq_id].append(fq2.readline())
            line_temp = fq2.readline()
            line_temp = fq2.readline()

    seq_paired = fq1_seqs.keys() & fq2_seqs.keys()
    seq1_unpaired = fq1_seqs.keys() - fq2_seqs.keys()
    seq2_unpaired = fq2_seqs.keys() - fq1_seqs.keys()

    for s in seq_paired:
        fq.write(">" + s + " 0:N: 00\n" + fq1_seqs[s][0].strip() + "x" + fq2_seqs[s][0].strip() + "\n")

    for s in seq1_unpaired:
        fq.write(">" + s + " 0:N: 00\n" + fq1_seqs[s][0])

    for s in seq2_unpaired:
        fq.write(">" + s + " 0:N: 00\n" + fq2_seqs[s][0])

    fq.close()
    fq1.close()
    fq2.close()

def reshapeFQUnpaired(args):
    outPath = os.path.join(args["outPath"], args["sampleName"])
    fq1 = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_prin1_good_out.fastq")
    fq = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_clean.fa", "w")

    for line in fq1:
        if line.startswith("@"):
            header = line
            seq = fq1.readline()
            line_temp = fq1.readline()
            line_temp = fq1.readline()
            fq.write(">" + header[1:] + seq)
    fq1.close()
    fq.close()
