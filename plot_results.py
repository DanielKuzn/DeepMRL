#!/usr/bin/env python
"""
Visualize the merged results of the 5'UTR MRL analysis.

Creates two plots from the merged kipoi results table:
  - volcano plot:   mrl_fold_change vs. -log10(p_value_fc)
  - Manhattan plot: genomic position of the variant vs. -log10(p_value_fc)

Usage:
    python plot_results.py -i kipoi_results_all.tsv -o ./plots
"""
import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # save plots to files without opening a window
import matplotlib.pyplot as plt

CHROM_ORDER = ["chr{}".format(i) for i in range(1, 23)] + ["chrX", "chrY"]

# Chromosome lengths of GRCh37 (hg19), used to place variants along the genome
GRCH37_LENGTHS = {
    "chr1": 249250621, "chr2": 243199373, "chr3": 198022430, "chr4": 191154276,
    "chr5": 180915260, "chr6": 171115067, "chr7": 159138663, "chr8": 146364022,
    "chr9": 141213431, "chr10": 135534747, "chr11": 135006516, "chr12": 133851895,
    "chr13": 115169878, "chr14": 107349540, "chr15": 102531392, "chr16": 90354753,
    "chr17": 81195210, "chr18": 78077248, "chr19": 59128983, "chr20": 63025520,
    "chr21": 48129895, "chr22": 51304566, "chrX": 155270560, "chrY": 59373566,
}

REQUIRED_COLUMNS = ["variants", "gene_name", "mrl_fold_change", "p_value_fc", "p_value_adj_fc"]


def parse_args():
    parser = argparse.ArgumentParser(description="Plot volcano and Manhattan plots of 5'UTR MRL results.")
    parser.add_argument("-i", "--input", required=True, help="Merged results table (TSV)")
    parser.add_argument("-o", "--output", required=True, help="Output directory for the plots")
    parser.add_argument("--fdr", type=float, default=0.05, help="FDR threshold for highlighting (default: 0.05)")
    parser.add_argument("--top", type=int, default=10, help="Number of top genes to label in the volcano plot (default: 10)")
    return parser.parse_args()


def neg_log10(p):
    """Return -log10(p), avoiding infinity for p = 0."""
    return -np.log10(np.clip(p, 1e-300, 1))


def volcano_plot(df, fdr, top_n, out_path):
    x = df["mrl_fold_change"]
    y = neg_log10(df["p_value_fc"])
    significant = df["p_value_adj_fc"] < fdr

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(x[~significant], y[~significant], s=10, c="lightgrey", label="not significant")
    ax.scatter(x[significant], y[significant], s=14, c="crimson", label="FDR < {}".format(fdr))

    # Label the genes with the lowest p-values (one label per gene).
    # Labels alternate above and below the point to reduce overlaps.
    top = (df.assign(_y=y)
             .sort_values("p_value_fc")
             .drop_duplicates("gene_name")
             .head(top_n))
    for i, (_, row) in enumerate(top.iterrows()):
        offset = (4, 4) if i % 2 == 0 else (4, -10)
        ax.annotate(row["gene_name"], (row["mrl_fold_change"], row["_y"]),
                    fontsize=7, xytext=offset, textcoords="offset points")

    ax.axvline(0, color="black", linewidth=0.5, linestyle="--")
    ax.set_xlabel("log2 fold change of predicted MRL (variant vs. reference)")
    ax.set_ylabel("-log10(p-value)")
    ax.set_title("Effect of 5'UTR variants on translation")
    # Legend below the plot so that it does not cover any points or labels
    ax.legend(frameon=False, fontsize=8, loc="upper center",
              bbox_to_anchor=(0.5, -0.12), ncol=2)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def manhattan_plot(df, fdr, out_path):
    # Take the chromosome and position of the (first) variant in each row
    coords = df["variants"].astype(str).str.extract(r"(chr[0-9XY]+):(\d+):")
    df = df.assign(chrom=coords[0], pos=pd.to_numeric(coords[1], errors="coerce"))
    df = df[df["chrom"].isin(CHROM_ORDER)].copy()

    # Convert (chromosome, position) to one position along the whole genome
    offsets, ticks, total = {}, [], 0
    for chrom in CHROM_ORDER:
        offsets[chrom] = total
        ticks.append(total + GRCH37_LENGTHS[chrom] / 2)
        total += GRCH37_LENGTHS[chrom]
    df["genome_pos"] = df["chrom"].map(offsets) + df["pos"]
    df["y"] = neg_log10(df["p_value_fc"])

    fig, ax = plt.subplots(figsize=(12, 4))
    colors = ["#1f77b4", "#7f7f7f"]
    for i, chrom in enumerate(CHROM_ORDER):
        subset = df[df["chrom"] == chrom]
        if len(subset) > 0:
            ax.scatter(subset["genome_pos"], subset["y"], s=8, c=colors[i % 2])

    significant = df["p_value_adj_fc"] < fdr
    ax.scatter(df.loc[significant, "genome_pos"], df.loc[significant, "y"],
               s=14, c="crimson", label="FDR < {}".format(fdr))

    ax.set_xticks(ticks)
    ax.set_xticklabels([c.replace("chr", "") for c in CHROM_ORDER], fontsize=7)
    ax.set_xlim(0, total)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("-log10(p-value)")
    ax.set_title("Genomic distribution of 5'UTR variant effects")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()

    df = pd.read_csv(args.input, sep="\t")
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise SystemExit("Missing columns in the input table: {}".format(", ".join(missing)))
    df = df.dropna(subset=REQUIRED_COLUMNS)

    os.makedirs(args.output, exist_ok=True)
    volcano_path = os.path.join(args.output, "volcano_plot.png")
    manhattan_path = os.path.join(args.output, "manhattan_plot.png")

    volcano_plot(df, args.fdr, args.top, volcano_path)
    manhattan_plot(df, args.fdr, manhattan_path)

    n_significant = int((df["p_value_adj_fc"] < args.fdr).sum())
    print("Predictions plotted: {}".format(len(df)))
    print("Significant at FDR < {}: {}".format(args.fdr, n_significant))
    print("Saved: {}".format(volcano_path))
    print("Saved: {}".format(manhattan_path))


if __name__ == "__main__":
    main()
