# DeepMRL: predicting the effect of 5'UTR variants on translation

## Overview
This repository contains a pipeline for predicting how somatic mutations in 5' untranslated regions (5'UTRs) affect protein translation. It uses the **Framepool** deep learning model (Karollus et al., 2021), distributed through [Kipoi](https://kipoi.org), which predicts the **mean ribosome load (MRL)** of a 5'UTR sequence, a measure of how efficiently an mRNA is translated into protein.

For every variant located in an annotated 5'UTR, the pipeline:

1. extracts the reference and the mutated 5'UTR sequence from the genome,
2. predicts MRL for both sequences,
3. reports the log2 fold change in MRL, also for shifted reading frames (a strong effect after a frame shift may indicate a newly created upstream start codon),
4. computes z-scores and p-values (with multiple testing correction) for each prediction.

The pipeline takes one VCF file per sample and was tested on somatic mutation data from the ICGC.

## Installation

Clone the repository:

```bash
git clone https://github.com/DanielKuzn/DeepMRL.git
cd DeepMRL
```

All dependencies are managed with [conda](https://docs.conda.io/en/latest/miniconda.html).

### Linux

```bash
conda env create -f env.yaml
conda activate mrl-env
```

### macOS (Apple Silicon)

The original `env.yaml` is an export of a Linux/GPU environment and cannot be installed on macOS. Use the minimal environment defined in `env_macos.yaml` instead. The model requires TensorFlow 1.15, which is only available for Intel processors (x86_64), so the environment runs through Rosetta 2.

```bash
# install Rosetta 2 (only once)
softwareupdate --install-rosetta --agree-to-license

# create an Intel (osx-64) environment
CONDA_SUBDIR=osx-64 conda env create -f env_macos.yaml
conda activate mrl-env-macos
conda config --env --set subdir osx-64
```

The environment automatically sets `ROSETTA_ADVERTISE_AVX=1`. TensorFlow 1.15 requires AVX instructions, which Rosetta 2 exposes only with this flag (macOS 15 or newer). To test the installation:

```bash
python -c "import tensorflow as tf, keras, kipoi, kipoiseq; print('OK')"
```

Tested on a MacBook Air M2 with macOS 26.

### Reference genome

The pipeline requires the GRCh37 (hg19) reference genome. Chromosome names in the FASTA file must match those in the VCF and BED files (with the `chr` prefix), so the Ensembl FASTA needs to be renamed:

```bash
curl -L -O https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
sed 's/^>/>chr/' Homo_sapiens.GRCh37.dna.primary_assembly.fa > Homo_sapiens.GRCh37.dna.primary_assembly.chr.fa
```

## Usage
All roots should be run from the repository root directory with the conda environment activated. 
### 1. The model requires **one VCF file per sample**, sorted, compressed woth 'bgzip' and indexed with 'tabix'. It also does not accept indels written with '-' (as in ICGC data). he script `split_and_fix_vcf_by_info.py` prepares such files from a single VCF containing all samples, where the sample ID id stored in the 'INFO' column. It:
 1. converts indels with `-` to the standard VCF representation by adding the preceding base from the reference genome,
2. splits the variants into separate files by sample ID,
3. sorts, compresses (`bgzip`) and indexes (`tabix`) each file.

```bash
python split_and_fix_vcf_by_info.py <input.vcf> <reference.fa> <output_dir>
```

Example:

```bash
python split_and_fix_vcf_by_info.py all_samples.vcf Homo_sapiens.GRCh37.dna.primary_assembly.chr.fa ./split_vcf

### 2. Running the model

`kipoi_utr.py` runs the prediction for a single sample:

| Argument | Description |
|---|---|
| `-v` | sorted, bgzipped and tabix-indexed VCF file of one sample |
| `-b` | BED file with 5'UTR coordinates (`TestFiles/gencodev19_5utr_sorted.bed`) |
| `-f` | reference genome FASTA (GRCh37, `chr` prefix) |
| `-m` | transcript-to-gene ID mapping (`TestFiles/hg19_idmap.tsv`) |
| `-o` | output directory |

To run all samples in a loop:

```bash
find ./split_vcf -type f -name "*.vcf.gz" | sort | while read file; do
  python kipoi_utr.py -v "$file" \
    -b ./TestFiles/gencodev19_5utr_sorted.bed \
    -f Homo_sapiens.GRCh37.dna.primary_assembly.chr.fa \
    -m ./TestFiles/hg19_idmap.tsv \
    -o ./results 2>> kipoi_warnings.log
    | `--num_chr` | optional flag: use if chromosome names have no `chr` prefix (must be consistent across all input files) |
done
```

TensorFlow deprecation warnings are redirected to `kipoi_warnings.log`. Samples without any variant in a 5'UTR produce an empty output file and the message `Dataframe is empty!`.

### 3. Merging results

To merge the results of all samples into one table with an additional `sampleID` column:

```bash
awk 'FNR==1 { n=split(FILENAME, a, "/"); split(a[n], b, "_"); s=b[1]; if (!h && NF>0) {print "sampleID\t"$0; h=1}; next } {print s"\t"$0}' results/*_sorted.tsv > kipoi_results_all.tsv
```

## Input files

| File | Description |
|---|---|
| input VCF | all variants of all samples in one file; the sample ID is stored in the `INFO` column (see below) |
| reference FASTA | GRCh37 genome with the `chr` prefix in chromosome names (see [Reference genome](#reference-genome)) |
| `TestFiles/gencodev19_5utr_sorted.bed` | 5'UTR coordinates from GENCODE v19 (GRCh37): chromosome, start, end, transcript ID, score, strand; a 5'UTR made of several exons is split into several lines with the same transcript ID |
| `TestFiles/hg19_idmap.tsv` | mapping of Ensembl transcript IDs to gene IDs and gene names |
| `5UTR_Model/model/Framepool_combined_residual.h5` | weights of the trained Framepool model |

Example of the input VCF for `split_and_fix_vcf_by_info.py`:

```
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	1230448	unknown	G	A	30	PASS	DO46416
chr1	1609723	unknown	C	T	30	PASS	DO46416
```

## Output files

`kipoi_utr.py` writes one tab-separated file per sample, `<sample>_sorted.tsv`. Each row corresponds to one **transcript** whose 5'UTR contains at least one variant of the sample. If several variants of the same sample fall into the same 5'UTR, they are inserted into the sequence together and all of them are listed in the `variants` column. Samples without any variant in a 5'UTR produce an empty file.

| Column | Description |
|---|---|
| `transcript_id` | Ensembl transcript ID |
| `variants` | variant(s) inserted into the 5'UTR, as `chr:position:ref>alt` |
| `mrl_fold_change` | log2 fold change of the predicted MRL (variant vs. reference) |
| `fc_shift_1`, `fc_shift_2` | log2 fold change of the predicted MRL after shifting the reading frame by 1 or 2 nucleotides; a strong effect may indicate a new in-frame upstream start codon |
| `pred_ref_fc`, `pred_ref_shift1`, `pred_ref_shift2` | predicted MRL of the reference sequence (original frame, shift 1, shift 2) |
| `pred_variant_fc`, `pred_variant_shift1`, `pred_variant_shift2` | predicted MRL of the variant sequence (original frame, shift 1, shift 2) |
| `gene_id`, `gene_name` | Ensembl gene ID and gene name |
| `z_score_fc`, `z_score_shift1`, `z_score_shift2` | z-score of the corresponding fold change |
| `p_value_fc`, `p_value_shift1`, `p_value_shift2` | two-sided p-value of the z-score (standard normal distribution) |
| `p_value_adj_fc`, `p_value_adj_shift1`, `p_value_adj_shift2` | p-value adjusted for multiple testing (Benjamini-Hochberg FDR) |

> **Note:** z-scores and p-values are computed **within each sample**, relative to all 5'UTR predictions of that sample. They highlight variants with an unusually strong effect compared to the other variants of the same sample and should not be interpreted as absolute significance. If a sample has only one prediction, its z-scores are set to 0.

The merged table (see [Merging results](#3-merging-results)) contains the same columns plus `sampleID` as the first column.

## Example: ICGC T-cell and NK-cell lymphoma

This example shows the full analysis of the ICGC cohort *Blood cancer: T-cell and NK-cell lymphoma* (50 donors).

**1. Download the data** from the [UCSC Xena ICGC hub](https://xenabrowser.net/datapages/?cohort=ICGC%20(donor%20centric)): *somatic mutation → all mutations, non-US projects* and *phenotype → donor phenotype*. Only the non-US dataset contains non-coding variants, including those in 5'UTRs.

```bash
curl -L -o SNV.donor.allMutation-nonUSprojects.gz "https://icgc-xena-hub.s3.us-east-1.amazonaws.com/download/donor%2FSNV.donor.allMutation-nonUSprojects.gz"
curl -L -o donor.all_projects.phenotype.gz "https://icgc-xena-hub.s3.us-east-1.amazonaws.com/download/donor%2Fdonor.all_projects.phenotype.gz"
```

To list the available tumour types and the number of donors:

```bash
gzip -dc donor.all_projects.phenotype.gz | cut -f23 | sed '1d; s/ /_/g' | sort | uniq -c | sort -k1,1n
```

**2. Select the donors** of the chosen tumour type:

```bash
gzip -dc donor.all_projects.phenotype.gz | awk -F'\t' '$23 ~ /T-cell and NK-cell lymphoma/ {print $1}' > tcell_donors.txt
```
**Exclude donors already analysed in PCAWG.** Most PCAWG donors are also part of ICGC (2,788 of 2,834) and their results are already available, so they are removed before running the model. The list of PCAWG donors comes from the [UCSC Xena PCAWG hub](https://xenabrowser.net/datapages/?cohort=PCAWG%20(donor%20centric)) (*phenotype → project code*):

```bash
curl -L -o pcawg_project_code_donor.tsv "https://pcawg-hub.s3.us-east-1.amazonaws.com/download/project_code_donor"
cut -f1 pcawg_project_code_donor.tsv | sed '1d' | sort -u > pcawg_donors.txt
grep -vFxf pcawg_donors.txt tcell_donors.txt > tmp.txt && mv tmp.txt tcell_donors.txt
```

None of the 50 T-cell and NK-cell lymphoma donors are part of PCAWG, so all of them were kept.

**3. Convert the mutations to VCF.** The ICGC table lists each variant once per affected gene, so duplicates are removed. The `chr` prefix is added to match the BED file:

```bash
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > ICGC_Tcell_lymphoma.vcf
gzip -dc SNV.donor.allMutation-nonUSprojects.gz \
  | awk -F'\t' -v OFS='\t' 'NR==FNR {d[$1]=1; next} ($1 in d) {print "chr"$2, $3, "unknown", $5, $6, "30", "PASS", $1}' tcell_donors.txt - \
  | sort -u | sort -k1,1 -k2,2n >> ICGC_Tcell_lymphoma.vcf
```

**4. Run the pipeline** as described in [Usage](#usage), with `ICGC_Tcell_lymphoma.vcf` as the input VCF.

**Results:** the input contained 268,922 variants from 50 donors. 39 donors had at least one variant in an annotated 5'UTR, and the merged table contains 779 transcript-level predictions.
## Visualization

The script `plot_results.py` creates a volcano plot and a Manhattan plot from the merged results table:

```bash
python plot_results.py -i kipoi_results_all.tsv -o ./plots
```

| Argument | Description |
|---|---|
| `-i` | merged results table (see [Merging results](#3-merging-results)) |
| `-o` | output directory for the plots |
| `--fdr` | FDR threshold for highlighting significant predictions (default: 0.05) |
| `--top` | number of top genes labelled in the volcano plot (default: 10) |

Example plots for the ICGC T-cell and NK-cell lymphoma cohort (779 predictions, 20 with FDR < 0.05):

![Volcano plot](images/volcano_plot.png)

![Manhattan plot](images/manhattan_plot.png)

Most variants have a predicted effect close to zero. Because p-values are computed within each sample, a variant with a small fold change can still be highly significant if it stands out among the other variants of the same sample (see the note in [Output files](#output-files)).

## References

1. Karollus A, Avsec Ž, Gagneur J. Predicting mean ribosome load for 5'UTR of any length using deep learning. *PLoS Computational Biology*. 2021;17(5):e1008982. [PubMed: 33970899](https://pubmed.ncbi.nlm.nih.gov/33970899/)
2. Sample PJ, Wang B, Reid DW, et al. Human 5' UTR design and variant effect prediction from a massively parallel translation assay. *Nature Biotechnology*. 2019;37(7):803-809.
3. Avsec Ž, Kreuzhuber R, Israeli J, et al. The Kipoi repository accelerates community exchange and reuse of predictive models for genomics. *Nature Biotechnology*. 2019;37(6):592-600.
4. Goldman MJ, Craft B, Hastie M, et al. Visualizing and interpreting cancer genomics data via the Xena platform. *Nature Biotechnology*. 2020;38(6):675-678.
5. The International Cancer Genome Consortium. International network of cancer genome projects. *Nature*. 2010;464:993-998.