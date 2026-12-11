#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Calculate observed heterozygosity per contig and per sample from genotype data.

Observed heterozygosity (H_obs) of a contig in a sample is the proportion of its
called genotypes that are heterozygous:

    H_obs = heterozygous genotypes / called genotypes

Input: tab-separated genotypes as produced by

    bcftools query -H -f '%CHROM\\t%POS[\\t%GT]\\n' variants.vcf

i.e. columns CHROM, POS and one GT column per sample. With -H the sample names are
taken from the header line; without it the samples are named Sample_1, Sample_2, ...

Genotype handling:
- unphased (0/1) and phased (0|1) genotypes are both accepted;
- missing genotypes (./., ., .|.) are not counted;
- haploid calls (e.g. "1") are counted as homozygous;
- a genotype is heterozygous when not all of its alleles are equal.

Output: CSV with a `Contig_ID` column and one column per sample holding H_obs.

Author: Erika Castaneda

Usage:
    python calculate_heterozygosity.py genotypes.tsv -o heterozygosity.csv
"""

import argparse
import re

import pandas as pd


def read_genotypes(input_file):
    """Read the bcftools query output into a DataFrame (Contig_ID, Position, samples...)."""
    with open(input_file) as fh:
        first_line = fh.readline().rstrip("\n")

    has_header = first_line.startswith("#")
    df = pd.read_csv(input_file, sep="\t", header=None, dtype=str,
                     skiprows=1 if has_header else 0, comment=None)
    # A trailing tab in the format string produces an empty last column
    df = df.dropna(axis=1, how="all")

    n_samples = df.shape[1] - 2
    if has_header:
        # e.g. "# [1]CHROM\t[2]POS\t[3]SRR123:GT"
        names = [re.sub(r"^#?\s*\[\d+\]", "", c).split(":")[0]
                 for c in first_line.split("\t") if c.strip()]
        samples = names[2:2 + n_samples]
    else:
        samples = [f"Sample_{i}" for i in range(1, n_samples + 1)]

    df.columns = ["Contig_ID", "Position"] + samples
    return df, samples


def genotype_state(gt):
    """Return 1 for heterozygous, 0 for homozygous/haploid, None for missing."""
    if not isinstance(gt, str):
        return None
    alleles = re.split(r"[/|]", gt.strip())
    if not alleles or any(a in ("", ".") for a in alleles):
        return None
    return int(len(set(alleles)) > 1)


def calculate_heterozygosity(input_file, output_file):
    df, samples = read_genotypes(input_file)

    long = df.melt(id_vars=["Contig_ID", "Position"], value_vars=samples,
                   var_name="Sample", value_name="GT")
    long["het"] = long["GT"].map(genotype_state)
    long = long.dropna(subset=["het"])

    result = (long.groupby(["Contig_ID", "Sample"])["het"].mean()
              .unstack("Sample")
              .reindex(columns=samples)
              .reset_index())
    result.columns.name = None
    result.to_csv(output_file, index=False)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Observed heterozygosity per contig and sample.")
    parser.add_argument("input_file", help="bcftools query output: CHROM, POS, one GT column per sample.")
    parser.add_argument("-o", "--output_file", default="heterozygosity.csv", help="Output CSV file.")
    args = parser.parse_args()
    calculate_heterozygosity(args.input_file, args.output_file)
