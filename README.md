# WYtigger
Identifying autosomal and sex-linked contigs using a machine learning-based classifier

> **Note:** this repository accompanies a master's thesis. The code was revised after the
> thesis was presented: heterozygosity, the female − male differences and the model training
> procedure changed, so the current version is not expected to reproduce the thesis figures
> exactly. The original code is available under the tag `thesis-version`.

![Female / male coverage ratio per contig in chicken](docs/coverage_ratio_chicken.png)

*Coverage ratio between 3 female and 3 male chickens (ZW system) for 1,442 contigs. Females
carry one Z and one W, males two Z: W contigs have higher coverage in females and Z contigs
tend to have lower coverage. TPM is normalized by the autosomal median of each sample.*

## Repository structure

```
Snakefile                 # full pipeline: reads -> features -> dataset -> models
config.yaml               # paths and parameters (edit or copy per dataset)
samples.tsv               # sample sheet: sample, sex (F/M), r1, r2
environment.yaml          # launcher conda environment (Snakemake)
envs/                     # conda environments used by each rule
src/
  calculate_heterozygosity.py   # observed heterozygosity per contig and sample
  gc_content.py                 # GC per contig (assembly FASTA) or per sample (BAM reads)
  clean_classification.R        # contig -> chromosome assignment (human / chicken)
  data_preprocessing.py         # merge features, female - male differences, class labels
  graphs.py                     # per-chromosome plots of the features
  machine_learning_approach.py  # model tuning and evaluation
  coverage_ratio_figure.py      # female / male coverage ratio figure (standalone)
```

## Usage

1. Create and activate the launcher environment (Snakemake only; each rule installs its
   own tools from `envs/` the first time it runs with `--use-conda`):

   ```bash
   conda env create -f environment.yaml
   conda activate wytigger
   ```
2. Edit `config.yaml` (assembly, `system: XY|ZW`, classification files, RepeatMasker
   species, adapters) and `samples.tsv` (one row per sample with its sex and FASTQ files).
   The contig-to-chromosome assignment (`classification`) is the MUMmer output of the
   assembly against the reference genome and is not produced by the pipeline.
3. Run:

```bash
snakemake --use-conda --cores 20                         # whole pipeline
snakemake --use-conda --cores 20 --configfile my.yaml    # another dataset
snakemake -n                                              # dry run
```

Outputs are written to `results/` (`results_dir` in the config):
`dataset/features.csv`, `plots/`, `ml/model_metrics.csv`, `ml/roc_comparison.pdf`.

The scripts in `src/` can also be run on their own; see `--help` or the header of each file.
Python dependencies for running them outside Snakemake are in `requirements.txt`.

# Materials & Methods

## Overview

This study utilized independent datasets from XY and WZ sex chromosome systems and four different machine learning (ML) models to classify contigs that belong to allosomes. Both systems were processed independently to account for their specific characteristics, leading to tailored data processing and modeling strategies.

## 1. Feature Selection

### Features

- **Coverage**: Coverage is used to identify sex-linked contigs by comparing sequencing read coverage between heterogametic and homogametic individuals.
- **Heterozygosity**: This measures the variation in heterozygous positions to differentiate between sex chromosomes and autosomes.
- **GC Content**: GC content differences between sex chromosomes and autosomes are used to identify allosome-linked contigs.

### Tools and Methods

- **Coverage Calculation**: Based on WGS data and compared between males and females.
- **Heterozygosity Measurement**: Variants with quality ≥ 30 were used to calculate the observed heterozygosity per contig (heterozygous genotypes / called genotypes) in each sample.
- **GC Content Calculation**: Custom Python script using PySam library, both for the contig sequence and for the reads of each sample.

## 2. Data Collection and Processing

### Datasets

- **Species**: Homo sapiens (XY system) and Gallus domesticus (WZ system).
- **Data Components**: Contig ID, coverage, heterozygosity, GC content, and classification (1 or 0 for allosome).
- **Sample Quality**: Ensured by FastQC v0.12.1 and trimmed with Trimmomatic 0.39.

### Processing

- **Reference Genomes**: Used for aligning de novo assembly samples.
- **Assembly Quality**: Evaluated with QUAST 5.2.0 and aligned with NUCmer 3.1.
- **Dataset Merging**: Integrated using an in-house R script to associate contigs with chromosomes.

## 3. Alignment and Variant Calling

### Tools

- **RepeatMasker**: Masked annotated repeats.
- **Alignment**: Performed using bwa mem v0.7.17, sorted with samtools sort v1.7, and deduplicated with Picard tools V2.18.0.
- **Variant Calling**: Used bcftools 1.19 with mpileup and call options.

## 4. Feature Extraction

- **Coverage**: Calculated with coverM 0.6.1, normalized as TPM, and assessed differential coverage.
- **Differences**: For every feature, mean(female samples) − mean(male samples).
- **Heterozygosity**: Extracted from VCF files and calculated per contig.
- **GC Content**: Measured using a Python script with PySam library.

## 5. Model Training

### ML Models

- **Models**: Logistic Regression, Support Vector Machine (SVM), Random Forest, K-Nearest Neighbors.
- **Hyperparameters**: Tuned using grid search procedures.

### Training and Evaluation

- **Split**: Stratified 80/20 train/test split.
- **Cross-Validation**: Hyperparameters tuned with 5-fold stratified cross-validation (macro F1) on the training set.
- **Class Imbalance**: Addressed with SMOTE inside the cross-validation pipeline (scaler → SMOTE → model), so oversampling only uses training folds.

## 6. Performance Assessment

### Metrics

- **Evaluation**: AUC, precision, recall, F1 scores, accuracy, confusion matrices.
- **Technique**: Macro average for class balance in imbalanced datasets.
