import os
import time
import gzip
from reshapeFQ import  reshapeFQPaired, reshapeFQUnpaired
def qc(args, paraDir):

    print("2. Running QC ......\t" + time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    outPath = os.path.join(args["outPath"], args["sampleName"])
    if not os.path.exists(os.path.join(outPath, "QC")):
        os.system("mkdir " + os.path.join(outPath, "QC"))

    logfile_qc = os.path.join(outPath, "QC") + "/QC_" + args["sampleName"] + ".log"
    os.chdir(os.path.join(outPath, "QC"))

    ### 2.0 Spliting barcode UMI in seperated file
    print("2.0 Spliting barcode UMI in seperated file")
    barcode_len = int(paraDir["barcode_len"])
    umi_len = int(paraDir["umi_len"])
    fq1_bu = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + ".barcodeUMI.txt", "w")

    if args["end"] == 3:
        if not args["fq0"]:
            fq1 = args["fq1"]

            fi_bu_file = gzip.open(fq1, "rt") if fq1.endswith(".gz") else open(fq1)
            line_num = 0
            for line in fi_bu_file:
                line_num += 1
                if line.startswith("@") and (line_num - 1) % 4 == 0:
                    seq_id = line.split(" ")[0][1:]
                    line2 = fi_bu_file.readline()
                    line_num += 1
                    barcode = line2[: barcode_len]
                    UMI = line2[barcode_len: barcode_len + umi_len]
                    fq1_bu.write(seq_id + "\t" + barcode + "\t" + UMI + "\n")
            fi_bu_file.close()

        else:
            fq0 = args["fq0"]
            fq1 = args["fq1"]

            fi_b_file = gzip.open(fq0, "rt") if fq0.endswith(".gz") else open(fq0)
            fi_u_file = gzip.open(fq1, "rt") if fq1.endswith(".gz") else open(fq1)
            line_num_b = line_num_u = 0
            seq_barcode_dir = {}
            for line in fi_b_file:
                line_num_b += 1
                if line.startswith("@") and (line_num_b - 1) % 4 == 0:
                    seq_id = line.split(" ")[0][1:]
                    line2 = fi_b_file.readline()
                    line_num_b += 1
                    barcode = line2[: barcode_len]
                    seq_barcode_dir[seq_id] = barcode
            for line in fi_u_file:
                line_num_u += 1
                if line.startswith("@") and (line_num_u - 1) % 4 == 0:
                    seq_id = line.split(" ")[0][1:]
                    line2 = fi_u_file.readline()
                    line_num_u += 1
                    UMI = line2[: umi_len]
                    fq1_bu.write(seq_id + "\t" + seq_barcode_dir[seq_id] + "\t" + UMI + "\n")
            fi_b_file.close()
            fi_u_file.close()

    else:
        if args["both"] == 1:
            fq1 = os.path.join(outPath, "STAR") + "/" + args["sampleName"] + "Unmapped.out.mate1" if args["star"] == 1 else args["fq1"]
            fi_bu_file = gzip.open(fq1, "rt") if fq1.endswith(".gz") else open(fq1)
            fq1_unbu = open(os.path.join(outPath, "QC") + "/" + args["sampleName"] + ".unbarcodeUMI.fq", "w")
            for line in fi_bu_file:
                if line.startswith("@"):
                    seq_id = line.split(" ")[0][1:]
                    line2 = fi_bu_file.readline()
                    line3 = fi_bu_file.readline()
                    line4 = fi_bu_file.readline()

                    barcode = line2[: barcode_len]
                    UMI = line2[barcode_len: barcode_len + umi_len]
                    fq1_bu.write(seq_id + "\t" + barcode + "\t" + UMI + "\n")

                    line2_unbu = line2[barcode_len + umi_len:]
                    line4_unbu = line4[barcode_len + umi_len:]
                    fq1_unbu.write(line + line2_unbu + line3 + line4_unbu)
            fq1_unbu.close()
        else:
            fq1 = args["fq1"]
            fi_bu_file = gzip.open(fq1, "rt") if fq1.endswith(".gz") else open(fq1)
            line_num = 0
            for line in fi_bu_file:
                line_num += 1
                if line.startswith("@") and (line_num - 1) % 4 == 0:
                    seq_id = line.split(" ")[0][1:]
                    line2 = fi_bu_file.readline()
                    line_num += 1
                    barcode = line2[: barcode_len]
                    UMI = line2[barcode_len: barcode_len + umi_len]
                    fq1_bu.write(seq_id + "\t" + barcode + "\t" + UMI + "\n")
        fi_bu_file.close()
    fq1_bu.close()

    ### 2.1 cutadapt
    print("2.1 Running cutadapt\t" + time.strftime("%Y-%m-%d %H:%M:%S"))
    if args["end"] == 3:
        fq1_unmapped = os.path.join(outPath, "STAR") + "/" + args["sampleName"] + "Unmapped.out.mate1" if args["star"] == 1 else args["fq2"]
        fq1_cutadapt = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_cutadapt.fastq"
        cutadapt = "cutadapt" + paraDir["cutadapt"] + paraDir["min_len"] + " -j " + paraDir["runThreadN"] + " -o " + fq1_cutadapt + " " + fq1_unmapped
        os.system(cutadapt + " >> " + logfile_qc)
        print("\n" + cutadapt + "\n")

    ### 2.2 bbduk
    print("2.2 Running bbduk\t" + time.strftime("%Y-%m-%d %H:%M:%S"))
    if args["end"] == 3:
        fq1_cutadapt = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_cutadapt.fastq"
        fq1_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk.fastq"
        bbduk = "bbduk.sh in=" + fq1_cutadapt + " out=" + fq1_bbduk + " minlen=" + paraDir["min_len"] + paraDir["bbduk"]
        os.system(bbduk + " >> " + logfile_qc)
        print("\n" + bbduk + "\n")
    else:
        if args["both"] == 1:
            fq1_unmapped = os.path.join(outPath, "QC") + "/" + args["sampleName"] + ".unbarcodeUMI.fq"
            fq2_unmapped = os.path.join(outPath, "STAR") + "/" + args["sampleName"] + "Unmapped.out.mate2" if args["star"] == 1 else args["fq2"]
            fq1_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk1.fastq"
            fq2_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk2.fastq"

            bbduk1 = "bbduk.sh in=" + fq1_unmapped + " out=" + fq1_bbduk + " minlen=" + paraDir["min_len"] + paraDir["bbduk"]
            os.system(bbduk1 + " >> " + logfile_qc)
            print("\n" + bbduk1 + "\n")

            bbduk2 = "bbduk.sh in=" + fq2_unmapped + " out=" + fq2_bbduk + " minlen=" + paraDir["min_len"] + paraDir["bbduk"]
            os.system(bbduk2 + " >> " + logfile_qc)
            print("\n" + bbduk2 + "\n")
        else:
            fq1_unmapped = os.path.join(outPath, "STAR") + "/" + args["sampleName"] + "Unmapped.out.mate1" if args["star"] == 1 else args["fq2"]
            fq1_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk.fastq"
            bbduk1 = "bbduk.sh in=" + fq1_unmapped + " out=" + fq1_bbduk + " minlen=" + paraDir["min_len"] + paraDir["bbduk"]

            os.system(bbduk1 + " >> " + logfile_qc)
            print("\n" + bbduk1 + "\n")
        
    ### 2.3 fastp
    print("Running fastp\t" + time.strftime("%Y-%m-%d %H:%M:%S"))
    print("2.3 Running fastp for sequence preprocessing")
    if args["end"] == 3 or (args["end"] == 5 and args["both"] == 0):
        fq1_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk.fastq"
        fq1_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp.fastq"
        fq1_fastp_json = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp.json"
        fq1_fastp_html = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp.html"
        fastp = ("fastp -i " + fq1_bbduk + " -o " + fq1_fastp + " -j " + fq1_fastp_json + " -h " + fq1_fastp_html + " -l " + paraDir["min_len"] + paraDir["fastp"])
        os.system(fastp + " >> " + logfile_qc)
        print("\n" + fastp + "\n")
    else:
        fq1_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk1.fastq"
        fq2_bbduk = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_bbduk2.fastq"
        fq1_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp1.fastq"
        fq1_fastp_json = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp1.json"
        fq1_fastp_html = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp1.html"
        fq2_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp2.fastq"
        fq2_fastp_json = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp2.json"
        fq2_fastp_html = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp2.html"

        fastp1 = ("fastp -i " + fq1_bbduk + " -o " + fq1_fastp + " -j " + fq1_fastp_json + " -h " + fq1_fastp_html + " -l " + paraDir["min_len"] + paraDir["fastp"])
        fastp2 = ("fastp -i " + fq2_bbduk + " -o " + fq2_fastp + " -j " + fq2_fastp_json + " -h " + fq2_fastp_html + " -l " + paraDir["min_len"] + paraDir["fastp"])

        os.system(fastp1 + " >> " + logfile_qc)
        os.system(fastp2 + " >> " + logfile_qc)
        print("\n" + fastp1 + "\n")
        print("\n" + fastp2 + "\n")

    ### 2.3 printseq_complexicity
    print("Running prinseq++\t" + time.strftime("%Y-%m-%d %H:%M:%S"))
    print("Running prinseq++ for removing low complexicity reads")
    if args["end"] == 3 or (args["end"] == 5 and args["both"] == 0):
        fq1_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp.fastq"
        printseq1 = ("prinseq++ -threads " + paraDir["runThreadN"] + " -VERBOSE 2 -fastq " + fq1_fastp + " -out_name " +
                args["sampleName"] + "_prin1 " + paraDir["printseq"] + " -min_len " + paraDir["min_len"])
        os.system(printseq1 + " >> " + logfile_qc)
        print("\n" + printseq1 + "\n")
    else:
        fq1_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp1.fastq"
        fq2_fastp = os.path.join(outPath, "QC") + "/" + args["sampleName"] + "_fastp2.fastq"
        printseq1 = ("prinseq++ -threads " + paraDir["runThreadN"] + " -VERBOSE 2 -fastq " + fq1_fastp + " -out_name " +
                     args["sampleName"] + "_prin1 " + paraDir["printseq"] + " -min_len " + paraDir["min_len"])
        printseq2 = ("prinseq++ -threads " + paraDir["runThreadN"] + " -VERBOSE 2 -fastq " + fq2_fastp + " -out_name " +
                     args["sampleName"] + "_prin2 " + paraDir["printseq"] + " -min_len " + paraDir["min_len"])
        os.system(printseq1 + " >> " + logfile_qc)
        print("\n" + printseq1 + "\n")
        os.system(printseq2 + " >> " + logfile_qc)
        print("\n" + printseq2 + "\n")

    #############################
    ### 2.4 reshape fatsq files
    #############################
    print("Reshaping fatsq files\t" + time.strftime("%Y-%m-%d %H:%M:%S"))
    print("Reshaping fatsq files")
    os.system('echo "Reshaping fatsq files" >> ' + logfile_qc)
    if args["end"] == 5 and args["both"] == 1:
        reshapeFQPaired(args)
    else:
        reshapeFQUnpaired(args)
    os.system('echo "Done reshaping fatsq files\nQC completed" >> ' + logfile_qc)
    print("QC completed\t" + time.strftime("%Y-%m-%d %H:%M:%S"))












