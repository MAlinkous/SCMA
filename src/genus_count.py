import os
import pandas as pd
import re

def genus_count(args):
    samples = pd.read_csv(args["samples"], sep="\t", dtype=str)
    sample_names = samples.iloc[:, 0].tolist()

    for sample in sample_names:
        outPath = args["outPath"]
        kraken2_micro_reads = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".microbiome.fa"
        kraken2_second_report = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".kraken2.second.report.txt"
        kraken2_mpa_report = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".kraken2.report.mpa.txt"
        res = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".res"

        bu_file_micro = os.path.join(outPath, sample) + "/QC/" + sample + ".barcodeUMI.microbiome.txt"
        BarcodeKmerDir = {}
        with open(bu_file_micro) as fi_bu_file_micro:
            for line in fi_bu_file_micro:
                lines = line.strip("\n").split("\t")
                try:
                    BarcodeKmerDir[lines[0]] = [lines[1], lines[2]]
                except:
                    BarcodeKmerDir[lines[0]] = [lines[1], "NA"]

        mpas = []
        mpa_kindoms = []
        taxa_name_id = {}
        taxa_id_name = {}
        barcode_data = []
        umi_data = []
        taxa_data = []
        g_data = []

        ranks = ["G", "G1", "G2", "G3", "S", "S1", "S2", "S3", "S4"]
        krreport = pd.read_csv(kraken2_second_report, sep = "\t", header = None, dtype = {6: str})
        krreport = krreport[(krreport[1] > 10) & (krreport[4] > 100)]
        taxas = krreport.loc[krreport[5].isin(ranks), 6].unique().tolist()
        taxas_childs = taxas

        fi_kraken2_second_report = open(kraken2_second_report)
        for line in fi_kraken2_second_report:
            lines = line.strip().split("\t")
            taxa_name_id[lines[-1].strip().replace(" ", "_")] = lines[-2]
            taxa_id_name[lines[-2]] = lines[-1].strip()

        fi_kraken2_mpa_report = open(kraken2_mpa_report)
        for line in fi_kraken2_mpa_report:
            mpax = line.strip().split("\t")[0].split("|")
            mpa = [i[3:] for i in mpax]
            kindom = [i[0] for i in mpax]
            mpa_kindom = "_".join([(kindom[j] + taxa_name_id[mpa[j]]) for j in range(len(mpa))])
            mpa = "_".join([taxa_name_id[i] for i in mpa])
            mpa_kindom = "_" + mpa_kindom + "_"
            mpa = "_" + mpa + "_"
            mpas.append(mpa)
            mpa_kindoms.append(mpa_kindom)

        for taxid_x in taxas:
            for m in mpas:
                if re.search(("_" + taxid_x + "_"), m):
                    taxas_childs = list(set(re.search("_(" + taxid_x + "_.*)", m).group(1).split("_")[:-1]) | set(taxas_childs))
            taxas_childs = list(set(taxas_childs) | set([taxid_x]))

        taxas_g = ["NA"] * len(taxas_childs)

        for i,taxid_x in enumerate(taxas_childs):
            for m in mpa_kindoms:
                if re.search("_g", m) and re.search(r"_\w" + taxid_x + "_", m):
                    taxas_g[i] = re.search(r"_g(\d+)_.*", m).group(1)

        fi_kraken2_micro_reads = open(kraken2_micro_reads)
        for line in fi_kraken2_micro_reads:
            if line.startswith(">"):
                read_name = line.strip().split(" ")[0][1:]
                taxid_x = re.search(r"taxid\|(\d+)$", line.strip()).group(1)
                if taxid_x in taxas_childs:
                    barcode = BarcodeKmerDir[read_name][0]
                    umi = BarcodeKmerDir[read_name][1]
                    barcode_data.append(barcode)
                    umi_data.append(umi)
                    taxa_data.append(taxid_x)
                    g_data.append(taxas_g[taxas_childs.index(taxid_x)])

        data = list(zip(barcode_data, umi_data, taxa_data, g_data))
        count_data = pd.DataFrame(data, columns=['barcode', 'UMI', 'taxa', 'genus'])
        count_data = count_data.drop_duplicates()
        count_data = count_data[count_data["genus"] != "NA"]
        count_data_res = count_data.groupby(['barcode', 'genus']).size().reset_index(name='Count')
        count_data_res["taxa_name"] = count_data_res["genus"].apply(lambda x: taxa_id_name[x])
        count_data_res.to_csv(res, sep='\t', index=False)

        fi_kraken2_second_report.close()
        fi_kraken2_mpa_report.close()
        fi_kraken2_micro_reads.close()
