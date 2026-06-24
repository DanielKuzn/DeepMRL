# Imports
import os
import argparse
import kipoi
import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.stats.multitest as mt

import pickle
from importlib import reload
import importlib_metadata

def main():
    # 1. Initialize the parser
    parser = argparse.ArgumentParser(description="Run the Kipoi 5UTR variant effect model.")

    # 2. Define the exact arguments you want to accept
    parser.add_argument('-v', '--vcf', required=True, help="Path to the input VCF file (.vcf.gz)")
    parser.add_argument('-b', '--bed', required=True, help="Path to the input BED file")
    parser.add_argument('-f', '--fasta', required=True, help="Path to the reference FASTA file")
    parser.add_argument('-m', '--map', required=True, help="Path to the transcript mapping file")
    parser.add_argument('-o', '--output', required=True, help="Name/path for the output directory")
    parser.add_argument('--num_chr', action='store_true', help="Include this flag if chromosomes are numeric (no 'chr' prefix). Defaults to False.")

    # 3. Parse the arguments from the command line
    args = parser.parse_args()

    print(f"Starting run. Output will be saved to: {args.output}")
    ### Run test
    #os.system('kipoi test "5UTR_Model"')

    ### Load the model
    #The dataloader needs a fasta, bgzip compressed vcf and bed3+ input files, where a specific user-specified column (>3, 1-based) of the bed denotes the strandand a specific user-specified column (>3, 1-based) of the bed denotes the transcript id (or some other id that explains which exons in the bed belong together to form one utr). Additionally, a file can be provided that defines the chromosome order, if it is not alphanumeric (or lexicographic in case there is no chr prefix). The ordering specified in this file must be valid for vcf and bed! All columns of the bed, except the first three, the id and the strand, are ignored. The bed and vcf must both be sorted (by position) and a tabix index must be present (must lie in the same directory and have the same name + .tbi). The num_chr flag indicates whether chromosomes are listed numerically or with a chr prefix.This must be consistent across all input files!
    # Source model
    model = kipoi.get_model("5UTR_Model", source="dir")

    ### Provide the parameters
    dl_kwargs = {
        "intervals_file": args.bed,
        "fasta_file": args.fasta,
        "vcf_file": args.vcf,
        "id_column": 4,
        "num_chr": args.num_chr}

### 1. Initialize the dataloader
    print("Initializing dataloader...")
    dl = model.default_dataloader(**dl_kwargs)

    # Set up empty lists to hold our perfectly aligned data
    mrl_fold_change = []
    shift_1 = []
    shift_2 = []
    
    # Initialize separate lists for every single frame
    pred_ref_fc = []
    pred_ref_shift1 = []
    pred_ref_shift2 = []
    pred_variant_fc = []
    pred_variant_shift1 = []
    pred_variant_shift2 = []
    
    transcript_ids = []
    variants = []

    ### 2. Process everything in a single pass
    print("Running predictions and extracting metadata...")
    for batch in dl.batch_iter(batch_size=64):
        
        # A. Grab the metadata for this specific batch
        transcript_ids.extend(batch['metadata']['id'])
        variants.extend(batch['metadata']['variants'])
        
        # B. Run the model on this exact same batch!
        # model.predict_on_batch returns a list of the 3 score arrays
        preds = model.predict_on_batch(batch['inputs'])
        mrl_fold_change.extend(preds["mrl_fold_change"])
        shift_1.extend(preds["shift_1"])
        shift_2.extend(preds["shift_2"])
        
        # Unpack the 3 frames directly into their respective lists
        pred_ref_fc.extend(preds["pred_ref"][0])
        pred_ref_shift1.extend(preds["pred_ref"][1])
        pred_ref_shift2.extend(preds["pred_ref"][2])
        
        pred_variant_fc.extend(preds["pred_variant"][0])
        pred_variant_shift1.extend(preds["pred_variant"][1])
        pred_variant_shift2.extend(preds["pred_variant"][2])

    ### 3. Convert all the lists into a single Pandas DataFrame
    df = pd.DataFrame({
        "transcript_id": transcript_ids,
        "variants": variants,
        "mrl_fold_change": mrl_fold_change,
        "fc_shift_1": shift_1,
        "fc_shift_2": shift_2,
        "pred_ref_fc": pred_ref_fc,
        "pred_ref_shift1": pred_ref_shift1,
        "pred_ref_shift2": pred_ref_shift2,
        "pred_variant_fc": pred_variant_fc,
        "pred_variant_shift1": pred_variant_shift1,
        "pred_variant_shift2": pred_variant_shift2,
    })

    ### 4. Merge with your gene map
    print("Merging with gene mapping file...")
    df_map = pd.read_csv(args.map, sep="\t")
    df = df.merge(df_map, on="transcript_id")

    ### 5. Calculate Statistics (ONLY if df is not empty)
    if len(df) > 0:
        # Calculate Z-scores
        mean_fc = df['mrl_fold_change'].mean()
        std_fc = df['mrl_fold_change'].std()
        # Handle cases where standard deviation is 0 or NaN (e.g. only 1 variant)
        if pd.isna(std_fc) or std_fc == 0:
            df['z_score_fc'] = 0
        else:
            df['z_score_fc'] = (df['mrl_fold_change'] - mean_fc) / std_fc
        
        mean_shift1 = df['fc_shift_1'].mean()
        std_shift1 = df['fc_shift_1'].std()
        if pd.isna(std_shift1) or std_shift1 == 0:
            df['z_score_shift1'] = 0
        else:
            df['z_score_shift1'] = (df['fc_shift_1'] - mean_shift1) / std_shift1
        
        mean_shift2 = df['fc_shift_2'].mean()
        std_shift2 = df['fc_shift_2'].std()
        if pd.isna(std_shift2) or std_shift2 == 0:
            df['z_score_shift2'] = 0
        else:
            df['z_score_shift2'] = (df['fc_shift_2'] - mean_shift2) / std_shift2

        # Calculate P-values
        df['p_value_fc'] = stats.norm.sf(abs(df['z_score_fc'])) * 2
        df['p_value_shift1'] = stats.norm.sf(abs(df['z_score_shift1'])) * 2
        df['p_value_shift2'] = stats.norm.sf(abs(df['z_score_shift2'])) * 2

        # Calculate Adjusted P-values (FDR)
        _, p_adj_fc, _, _ = mt.multipletests(df['p_value_fc'], alpha=0.05, method='fdr_bh')
        df['p_value_adj_fc'] = p_adj_fc
        
        _, p_adj_shift1, _, _ = mt.multipletests(df['p_value_shift1'], alpha=0.05, method='fdr_bh')
        df['p_value_adj_shift1'] = p_adj_shift1
        
        _, p_adj_shift2, _, _ = mt.multipletests(df['p_value_shift2'], alpha=0.05, method='fdr_bh')
        df['p_value_adj_shift2'] = p_adj_shift2
    else:
        print("WARNING: Dataframe is empty! There is no variants overlapping with 5'UTR. Skipping statistical tests.")

    ### 6. Save the final output
    # Ensure the output directory exists
    os.makedirs(args.output, exist_ok=True)
    
    final_output_path = os.path.join(args.output, f'{args.vcf.split("/")[-1].split(".")[0]}.tsv')
    df.to_csv(final_output_path, sep="\t", index=False)
    
    print(f"Success! Run complete. File saved to: {final_output_path}\n")

if __name__ == "__main__":
    main()
