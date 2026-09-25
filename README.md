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

### 1. Input preparation

### 2. Running the model

### 3. Merging results

## Input files

## Output files

## Example: ICGC T-cell and NK-cell lymphoma

## Visualization

## References