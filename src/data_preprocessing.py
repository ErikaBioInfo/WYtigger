#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Genomic Data Preprocessing and Merging Script

Merges per-sample coverage (TPM), observed heterozygosity and GC content into one
feature table per contig, computes female - male differences and labels contigs
on sex chromosomes.

For each metric the difference is mean(female samples) - mean(male samples);
missing values are ignored in the means.

Inputs:
- --samples         TSV with columns `sample` and `sex` (F/M).
- --classification  CSV from clean_classification.R (Chromosomes, Contig_ID).
- --coverage        one CoverM `contig --methods tpm` TSV per sample, in the order of
                    the sample sheet (first column contig, second column TPM).
- --heterozygosity  CSV from calculate_heterozygosity.py (Contig_ID + one column per sample).
- --gc-reads        one `gc_content.py reads` CSV per sample, in sample-sheet order.
- --gc-contig       `gc_content.py contig` CSV for the assembly.
- --system          XY or ZW: which chromosomes are labelled as sex-linked (class 1).

Outputs (in --outdir):
- coverage_dif.csv, heterozygosity_dif.csv, gc_dif.csv: per-contig differences.
- features.csv: Chromosomes, Contig_ID, coverage_dif, Heterozygosity_dif, GC_dif, GC, class.

Author: Erika Castaneda

Usage:
    python data_preprocessing.py --samples samples.tsv --classification clean_classified.csv \\
        --coverage cov/S1.tsv cov/S2.tsv ... --heterozygosity heterozygosity.csv \\
        --gc-reads gc/S1.csv gc/S2.csv ... --gc-contig gc_contigs.csv --system XY --outdir results
"""

import argparse
import os

import pandas as pd

SEX_CHROMOSOMES = {"XY": {"X", "Y"}, "ZW": {"Z", "W"}}


def per_sample_table(files, samples, reader):
    """Build a Contig_ID x sample table from one file per sample."""
    if len(files) != len(samples):
        raise ValueError(f"Expected {len(samples)} files (one per sample), got {len(files)}")
    table = None
    for sample, path in zip(samples, files):
        df = reader(path).rename(columns={"value": sample})
        table = df if table is None else table.merge(df, on="Contig_ID", how="outer")
    return table


def read_coverage(path):
    df = pd.read_csv(path, sep="\t")
    df = df.iloc[:, :2]
    df.columns = ["Contig_ID", "value"]
    return df


def read_gc(path):
    df = pd.read_csv(path)
    return df.rename(columns={"GC": "value"})[["Contig_ID", "value"]]


def female_minus_male(table, females, males, name):
    out = table[["Contig_ID"]].copy()
    out[name] = table[females].mean(axis=1) - table[males].mean(axis=1)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--classification", required=True)
    parser.add_argument("--coverage", nargs="+", required=True)
    parser.add_argument("--heterozygosity", required=True)
    parser.add_argument("--gc-reads", nargs="+", required=True)
    parser.add_argument("--gc-contig", required=True)
    parser.add_argument("--system", choices=sorted(SEX_CHROMOSOMES), required=True)
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    sample_sheet = pd.read_csv(args.samples, sep="\t", dtype=str)
    samples = sample_sheet["sample"].tolist()
    sex = sample_sheet["sex"].str.upper()
    females = sample_sheet.loc[sex == "F", "sample"].tolist()
    males = sample_sheet.loc[sex == "M", "sample"].tolist()
    if not females or not males:
        raise ValueError("The sample sheet needs at least one female (F) and one male (M) sample")

    classification = pd.read_csv(args.classification)[["Chromosomes", "Contig_ID"]]
    multi = classification.groupby("Contig_ID")["Chromosomes"].nunique()
    if (multi > 1).any():
        raise ValueError(f"{(multi > 1).sum()} contigs are assigned to more than one chromosome")

    # Coverage (TPM)
    coverage = per_sample_table(args.coverage, samples, read_coverage)
    coverage_dif = female_minus_male(coverage, females, males, "coverage_dif")

    # Observed heterozygosity
    heterozygosity = pd.read_csv(args.heterozygosity)
    missing = [s for s in samples if s not in heterozygosity.columns]
    if missing:
        raise ValueError(f"Samples missing from {args.heterozygosity}: {missing}")
    heterozygosity_dif = female_minus_male(heterozygosity, females, males, "Heterozygosity_dif")

    # GC content of the reads, and of the contig sequence
    gc_reads = per_sample_table(args.gc_reads, samples, read_gc)
    gc_dif = female_minus_male(gc_reads, females, males, "GC_dif")
    gc_contig = pd.read_csv(args.gc_contig)[["Contig_ID", "GC"]]

    coverage_dif.to_csv(os.path.join(args.outdir, "coverage_dif.csv"), index=False)
    heterozygosity_dif.to_csv(os.path.join(args.outdir, "heterozygosity_dif.csv"), index=False)
    gc_dif.to_csv(os.path.join(args.outdir, "gc_dif.csv"), index=False)

    features = (classification
                .merge(coverage_dif, on="Contig_ID", how="left")
                .merge(heterozygosity_dif, on="Contig_ID", how="left")
                .merge(gc_dif, on="Contig_ID", how="left")
                .merge(gc_contig, on="Contig_ID", how="left"))
    n_before = len(features)
    features = features.dropna()

    chrom = features["Chromosomes"].astype(str).str.replace(r"^chr", "", regex=True)
    features["class"] = chrom.isin(SEX_CHROMOSOMES[args.system]).astype(int)

    features.to_csv(os.path.join(args.outdir, "features.csv"), index=False)
    print(f"Contigs classified: {n_before}; with all features: {len(features)}")
    print(f"Class counts:\n{features['class'].value_counts().to_string()}")


if __name__ == "__main__":
    main()
