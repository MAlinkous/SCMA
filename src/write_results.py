import os
import pandas as pd
import gzip

def writeMatrix(args):
    samples = pd.read_csv(args["samples"], sep="\t", dtype=str)
    sample_names = samples.iloc[:, 0].tolist()
    genus_all = []
    outPath = args["outPath"]
    os.system("mkdir " + os.path.join(outPath, "Result"))
    if len(os.listdir(os.path.join(outPath, "Result"))) > 0:
        os.system("rm -rf " + os.path.join(outPath, "Result") + "/*")
    for sample in sample_names:
        res = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".res"
        if not os.path.exists(res):
            continue
        res_data = pd.read_csv(res, sep="\t")
        genus_all = list(set(genus_all) | set(res_data["taxa_name"].tolist()))

    genus_data = pd.DataFrame({"genus1": genus_all, "geuns2": genus_all, "type": ["Gene Expression"]*len(genus_all)})
    genus_data_sorted = genus_data.sort_values(by='genus1', ascending=True)
    genus_data_sorted["id"] = list(range(1, len(genus_all) + 1))
    for sample in sample_names:
        res = os.path.join(outPath, sample) + "/Kraken2/" + sample + ".res"
        if not os.path.exists(res):
            continue
        res_data = pd.read_csv(res, sep="\t")
        res_data["barcode"] = [i + "-1" for i in res_data["barcode"]]
        barcode_all = list(set(res_data["barcode"].tolist()))
        barcode_data = pd.DataFrame({"barcode": barcode_all})
        barcode_data_sorted = barcode_data.sort_values(by='barcode', ascending=True)
        barcode_data_sorted["id"] = list(range(1, len(barcode_all) + 1))

        if len(barcode_all) == 0:
            continue

        os.system("mkdir " + os.path.join(outPath, "Result/") + sample)

        features = os.path.join(outPath, "Result/") + sample + "/features.tsv.gz"
        barcodes_file = os.path.join(outPath, "Result/") + sample + "/barcodes.tsv.gz"
        genus_data_sorted.iloc[:, :3].to_csv(features, compression='gzip', index=False, header=False, sep="\t")
        barcode_data_sorted.iloc[:, :1].to_csv(barcodes_file, compression='gzip', index=False, header=False, sep=" ")
        genus_data_sorted_dict = dict(zip(genus_data_sorted['genus1'], genus_data_sorted['id']))
        barcode_data_sorted_dict = dict(zip(barcode_data_sorted['barcode'], barcode_data_sorted['id']))

        matrix = os.path.join(outPath, "Result/") + sample + "/matrix.mtx.gz"
        matrix_gz = gzip.open(matrix, "wt")
        matrix_gz.write('%%MatrixMarket matrix coordinate integer general\n%metadata_json: {"software_version": "SCMA", "format_version": 1.0}\n')
        matrix_gz.write(str(genus_data_sorted.shape[0]) + " " + str(barcode_data_sorted.shape[0]) + " " + str(res_data.shape[0]) + "\n")
        for i in range(res_data.shape[0]):
            x1 = genus_data_sorted_dict[res_data["taxa_name"][i]]
            x2 = barcode_data_sorted_dict[res_data["barcode"][i]]
            x3 = res_data["Count"][i]
            matrix_gz.write(str(x1) + " " + str(x2) + " " + str(x3) + "\n")
        matrix_gz.close()





