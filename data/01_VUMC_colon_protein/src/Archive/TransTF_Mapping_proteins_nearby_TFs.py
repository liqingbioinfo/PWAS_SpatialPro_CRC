import importlib.util
import re
import pandas as pd
import numpy as np
import os
import sqlite3
import json
import bisect
from collections import defaultdict
import tqdm

def merge_intervals(intervals):
    """
    Merge overlapping OR touching intervals.
    Example: [100,200] + [200,300] -> [100,300]
    """
    merged = []
    for s, e in sorted(intervals):
        if not merged or merged[-1][1] < s:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)
    return merged

def save_tf_json(tf_dict, outfile):
    with open(outfile, "w") as f:
        json.dump(dict(tf_dict), f)

def build_tf_peak_dict(peak_files):
    """
    peak_files: list of BED files for ONE TF
    return:
      dict: {chrom: [[start, end], ...]} sorted and merged
    """
    tf_dict = defaultdict(list)
    for bed in peak_files:
        try:
            with open(bed) as f:
                for line in f:
                    if line.startswith(("#", "track", "browser")):
                        continue
                    chrom, start, end = line.strip().split()[:3]
                    tf_dict[chrom].append([int(start), int(end)])
        except FileNotFoundError as e:
            print(f"[WARNING] TF peak file not found: {bed}")
        except Exception as e:
            print(f"[ERROR] Failed to parse file: {bed}")
            print(f"        {type(e).__name__}: {e}")
    for chrom in tf_dict:
        tf_dict[chrom].sort(key=lambda x: x[0])
        tf_dict[chrom] = merge_intervals(tf_dict[chrom])
    return tf_dict

def find_closest_front_peak(peaks, tss):
    """
    peaks: [[start, end], ...] sorted by start
    return:
      index of closest peak
    """
    starts = [p[0] for p in peaks]
    idx = bisect.bisect_left(starts, tss) # nearest peak next to TSS
    if idx == 0:
        return 0
    if idx == len(peaks):
        return len(peaks) - 1
    return idx - 1

    
def query_tf_binding(tf_dict, chrom, tss, flank=20000):
    """
    return [0, 0] or [peak_start, peak_end]
    """
    if chrom not in tf_dict:
        return [0, 0]
    peaks = tf_dict[chrom]
    if not peaks:
        return [0, 0]
    flank_start = tss - flank
    flank_end = tss + flank
    idx = find_closest_front_peak(peaks, tss)
    front_peak_start, front_peak_end = peaks[idx]
    if idx + 1 < len(peaks):
        next_peak_start = peaks[idx + 1][0]
    else:
        next_peak_start = float("inf")
    # 判断是否 flank 区间没有 binding
    if front_peak_end < flank_start and next_peak_start > flank_end:
        return [0, 0]
    return [front_peak_end, next_peak_start]

def get_gene_annotation(gene_annot_file_name):
    # Read the gene annotation file
    gene_df = pd.read_csv(gene_annot_file_name, comment="#", header=None, sep="\t", dtype=str, engine='python')
    # Filter for rows where the third column equals "gene"
    gene_df1 = gene_df[gene_df[2] == "gene"]
    # Extract the gene_id (ENSG) and gene_name using regular expressions
    geneid = gene_df1[8].apply(lambda x: re.search(r"ENSG\d+\.\d+", x).group() if re.search(r"ENSG\d+\.\d+", x) else None)
    transid = gene_df1[8].apply(lambda x: re.search(r"ENST\d+\.\d+", x).group() if re.search(r"ENST\d+\.\d+", x) else None)
    genename = gene_df1[8].apply(lambda x: re.search(r"gene_name (\S+);", x).group(1) if re.search(r"gene_name (\S+);", x) else None)
    genetype =  gene_df1[8].apply(lambda x: re.search(r"gene_type (\S+);", x).group(1) if re.search(r"gene_type (\S+);", x) else None)
    # Create the final dataframe with the required columns
    gene_used = pd.DataFrame({
        "geneid": geneid,
        "transid": transid,
        "genename": genename,
        "gene_type": genetype,
        "chr": gene_df1[0],
        "start": gene_df1[3],
        "end": gene_df1[4],
        "anno": gene_df1[2],
        "direction": gene_df1[6]})
    gene_used["transid"] = gene_used["transid"].str.replace("\"", "")
    gene_used["genename"] = gene_used["genename"].str.replace("\"", "")
    gene_used["gene_type"] = gene_used["gene_type"].str.replace("\"", "")
    return gene_used	

### Session 1: Merge many tracks for one TF into one json file
'''
Input: 
1. TFs tracks 
Output:
1. Json files contains merged regions, one json file per TF
'''
tracks_file = pd.read_csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/TFs_tracks.csv")
output_dir = "/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/"
for TF in set(tracks_file["Factor"]):
    TF_tracks_DCid = list(tracks_file[tracks_file["Factor"] == TF]["DCid"])
    TF_tracks_DCid_full_path = [
        f"/data/sbcs/GuoLab/backup/liq17/ref/Cistrom/202311/human_factor/{ID}_sort_peaks.narrowPeak.bed"
        for ID in TF_tracks_DCid
    ]
    TF_json = build_tf_peak_dict(TF_tracks_DCid_full_path)
    output_path = os.path.join(output_dir, f"{TF}_regions.json")
    with open(output_path, "w") as f:
        json.dump(TF_json, f, indent=4)

    
### Session 2: For each gene, find TFs which have binding region nearby +/-20K of TSS
'''
Input: 
1. Gene location file (gtf)
2. List of candidate TFs and their ChIP seq binding profiles
Output:
1. csv/dict contains : genes and nearby 20KB TFs
'''

flank=20000
gtf26=get_gene_annotation("/data/sbcs/GuoLab/backup/liq17/ref/gencode/gencode.v26.genes.gtf")
#load 9000 proteins name
proteins_9000=pd.read_csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_Log2_323.csv")
#protein ensemble names (some protein name the 9000 files do not have match gene name, use Ensemble to match)
protein_ensemble=pd.read_csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/ProteinName_MapToEnsembl_20250122.tsv", sep="\t")
protein_ensemble=protein_ensemble[~protein_ensemble["genename"].isna()]
protein_ensemble["From"]=protein_ensemble["From"].str.replace("_HUMAN","")
protein_ensemble_df=protein_ensemble[["From","tmp"]]
protein_ensemble_df.rename(columns={"From":"protein_name","tmp":"gene_id"}, inplace=True)
proteins_9000_ensemble = pd.merge(proteins_9000, protein_ensemble_df, left_on="Protein", right_on="protein_name", how="left")[["Protein","gene_id"]].dropna()
#keep genes using 9000 protein Endemble names
gtf26["gene_id"]=gtf26["geneid"].apply(lambda x: x.split(".")[0])
proteins_9000_ensemble_gtf26=pd.merge(proteins_9000_ensemble, gtf26, on="gene_id", how="left")
print(f'Number of proteins with start/end position {proteins_9000_ensemble_gtf26.shape[0]}')
#load candidate TFs names
candidates_TFs=pd.read_csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/TFs_cis1M_pQTLs.csv")
#generate the df file for genes and its nearby 	TFs
results_df = pd.DataFrame()
proteins_9000_ensemble_gtf26=proteins_9000_ensemble_gtf26.dropna(subset=["start"])
proteins_9000_ensemble_gtf26.reset_index(inplace=True, drop=True)
for row_index in range(proteins_9000_ensemble_gtf26.shape[0]):
    gene_name=proteins_9000_ensemble_gtf26.loc[row_index, "genename"]
    chrom=proteins_9000_ensemble_gtf26.loc[row_index, "chr"]
    tss=proteins_9000_ensemble_gtf26.loc[row_index, "start"] if(proteins_9000_ensemble_gtf26.loc[row_index, "direction"]=="+") else proteins_9000_ensemble_gtf26.loc[row_index, "end"]
    tss=int(tss)
    gene_res={"gene_name":gene_name, "Chrome":str(chrom), "TSS":str(tss)}
    for TF in list(set(candidates_TFs["Protein"])):
        with open('/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/'+TF+'_regions.json') as f:
            tf_dict = json.load(f) ##load candidate TFs covered regions
            TF_TSS_cloest_region=query_tf_binding(tf_dict, chrom, tss)
            gene_res[f'{TF}_f_end']=TF_TSS_cloest_region[0]
            gene_res[f'{TF}_n_start']=TF_TSS_cloest_region[1]
    gene_res_df = pd.DataFrame([gene_res])
    results_df=pd.concat([results_df, gene_res_df], ignore_index=True)
    print(f'Finished {row_index}/{proteins_9000_ensemble_gtf26.shape[0]}')
results_df.to_csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/transTF/gene_20kb_TFs.csv", index=False)