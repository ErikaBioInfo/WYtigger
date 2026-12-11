#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot female - male differences in coverage, heterozygosity and GC content per chromosome.

For each metric, values are trimmed of extreme outliers, rescaled to [-1, 1] and drawn
per chromosome, with the per-chromosome mean and its 95% confidence interval on top.
Also plots the class balance.

Input:
    features.csv from data_preprocessing.py, with columns
    Chromosomes, coverage_dif, Heterozygosity_dif, GC_dif, class.

Outputs (in --outdir):
    scatter_plot_coverage.pdf, scatter_plot_heterozygosity.pdf, scatter_plot_GC.pdf,
    class_count.pdf

Author: Erika Castaneda

Usage:
    python graphs.py features.csv --outdir results/plots
"""

import argparse
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from scipy.stats import t  # noqa: E402
from sklearn.preprocessing import MinMaxScaler  # noqa: E402

SEX_CHROMOSOMES = ["X", "Y", "Z", "W"]


def read_and_preprocess_data(file_path):
    data = pd.read_csv(file_path)
    # chr1 -> 1, chrX -> X, chrUn -> Un
    data["Chromosomes"] = data["Chromosomes"].astype(str).str.replace(r"^chr", "", regex=True)
    return data


def chromosome_order(chromosomes):
    """Numeric chromosomes first, then sex chromosomes, then everything else."""
    names = set(chromosomes)
    numeric = sorted((c for c in names if re.fullmatch(r"\d+", c)), key=int)
    sex = [c for c in SEX_CHROMOSOMES if c in names]
    other = sorted(names - set(numeric) - set(sex))
    return numeric + sex + other


def confidence_intervals(data, column, confidence=0.95):
    """Mean and confidence interval of `column` per chromosome."""
    rows = []
    for chromosome, group in data.groupby("Chromosomes", observed=True):
        n = len(group)
        mean = group[column].mean()
        if n > 1:
            margin = t.ppf((1 + confidence) / 2, n - 1) * group[column].std() / np.sqrt(n)
        else:
            margin = np.nan
        rows.append((chromosome, mean, mean - margin, mean + margin))
    return pd.DataFrame(rows, columns=["Chromosomes", "Mean", "CI_lower", "CI_upper"])


def plot_normalized_scatter(data, column, output_file, title, ylabel, order):
    # Drop extreme outliers: outside the 1st-99th percentile range widened by 1.5x
    low, high = data[column].quantile([0.01, 0.99])
    spread = high - low
    filtered = data[(data[column] >= low - 1.5 * spread) & (data[column] <= high + 1.5 * spread)].copy()

    scaler = MinMaxScaler(feature_range=(-1, 1))
    filtered["normalized"] = scaler.fit_transform(filtered[[column]]).ravel()

    filtered["Chromosomes"] = pd.Categorical(filtered["Chromosomes"], categories=order, ordered=True)
    x = filtered["Chromosomes"].cat.codes.to_numpy()
    jitter = np.random.default_rng(42).uniform(-0.2, 0.2, size=len(x))

    cmap = sns.diverging_palette(240, 10, as_cmap=True)
    norm = Normalize(-1, 1)

    fig, ax = plt.subplots(figsize=(30, 8))
    ax.scatter(x + jitter, filtered["normalized"], c=cmap(norm(filtered["normalized"])), s=40)

    ci = confidence_intervals(filtered, "normalized")
    ci_x = pd.Categorical(ci["Chromosomes"], categories=order).codes
    ax.errorbar(ci_x, ci["Mean"], yerr=[ci["Mean"] - ci["CI_lower"], ci["CI_upper"] - ci["Mean"]],
                fmt="o", color="black", capsize=6, markersize=8, label="Mean ± 95% CI")

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=45, ha="center", fontsize=20)
    ax.set_xlabel("Chromosomes", fontsize=24)
    ax.set_ylabel(ylabel, fontsize=24)
    ax.set_title(title, fontsize=24)
    ax.legend(fontsize=18)

    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax)
    cbar.set_label("Normalized Value", fontsize=18)
    cbar.ax.tick_params(labelsize=18)

    fig.savefig(output_file, dpi=600, bbox_inches="tight")
    plt.close(fig)


def plot_class_count(data, output_file):
    class_count = data["class"].value_counts().reindex([0, 1], fill_value=0)
    print(f"Class 0: {class_count[0]}")
    print(f"Class 1: {class_count[1]}")
    if class_count[1]:
        print(f"Proportion: {round(class_count[0] / class_count[1], 2)}:1")

    fig, ax = plt.subplots(figsize=(10, 6))
    class_count.plot(kind="bar", title="Count of Each Class", ax=ax)
    ax.set_xlabel("Class")
    ax.set_ylabel("Count")
    fig.savefig(output_file, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot feature differences per chromosome.")
    parser.add_argument("input_file", help="features.csv from data_preprocessing.py")
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    data = read_and_preprocess_data(args.input_file)
    order = chromosome_order(data["Chromosomes"])

    plots = [
        ("coverage_dif", "scatter_plot_coverage.pdf", "Coverage Difference by Chromosome", "Coverage Difference"),
        ("Heterozygosity_dif", "scatter_plot_heterozygosity.pdf", "Heterozygosity Difference by Chromosome",
         "Heterozygosity Difference"),
        ("GC_dif", "scatter_plot_GC.pdf", "GC Content Difference by Chromosome", "GC Difference"),
    ]
    for column, filename, title, ylabel in plots:
        plot_normalized_scatter(data, column, os.path.join(args.outdir, filename), title, ylabel, order)

    plot_class_count(data, os.path.join(args.outdir, "class_count.pdf"))
