#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot the female / male coverage ratio of every contig, grouped by chromosome.

The TPM of each sample is divided by its median over autosomal contigs, averaged
within each sex, and shown as log2(female / male). Autosomes are expected around 0;
Z (or X) and W (or Y) contigs shift according to their copy number in each sex.
Contigs without coverage in one of the sexes have no finite ratio and are left out
(their number is printed).

Author: Erika Castaneda

Usage:
    python coverage_ratio_figure.py --samples samples.tsv --classification clean_classified.csv \\
        --coverage cov/S1.tsv cov/S2.tsv ... --system ZW -o figure.png
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from data_preprocessing import per_sample_table, read_coverage  # noqa: E402
from graphs import chromosome_order  # noqa: E402

INK, MUTED, GRID, AUTOSOME = "#191919", "#666666", "#e7e7e7", "#a3a29c"
SEX_COLORS = {"XY": {"X": "#257de0", "Y": "#f47230"}, "ZW": {"Z": "#257de0", "W": "#f47230"}}


def coverage_ratio(samples_file, classification_file, coverage_files, system):
    """Return one row per contig with its chromosome and log2(female / male)."""
    sheet = pd.read_csv(samples_file, sep="\t", dtype=str)
    samples = sheet["sample"].tolist()
    contigs = pd.read_csv(classification_file, dtype={"Chromosomes": str})[["Chromosomes", "Contig_ID"]]
    contigs["Chromosomes"] = contigs["Chromosomes"].str.replace(r"^chr", "", regex=True)
    data = contigs.merge(per_sample_table(coverage_files, samples, read_coverage), on="Contig_ID")

    autosomal = data["Chromosomes"].str.fullmatch(r"\d+")
    tpm = data[samples] / data.loc[autosomal, samples].median()
    sex = sheet["sex"].str.upper().to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        data["ratio"] = np.log2(tpm.loc[:, sex == "F"].mean(axis=1) / tpm.loc[:, sex == "M"].mean(axis=1))
    finite = np.isfinite(data["ratio"])
    print(f"Contigs plotted: {finite.sum()}; without coverage in one or both sexes: {(~finite).sum()}")
    return data[finite]


def plot_ratio(data, system, output_file):
    colors = SEX_COLORS[system]
    order = chromosome_order(data["Chromosomes"])
    rng = np.random.default_rng(42)

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.axhline(0, color=MUTED, lw=1, zorder=1)
    for x, chromosome in enumerate(order):
        y = data.loc[data["Chromosomes"] == chromosome, "ratio"]
        color = colors.get(chromosome, AUTOSOME)
        ax.scatter(x + rng.uniform(-0.28, 0.28, len(y)), y, s=16, color=color, alpha=0.65, lw=0, zorder=2)
        ax.hlines(y.median(), x - 0.4, x + 0.4, color=INK, lw=2, zorder=3)

    ax.set_xticks(range(len(order)), order, fontsize=9)
    for label in ax.get_xticklabels():
        if label.get_text() in colors:
            label.set_fontweight("bold")
            label.set_fontsize(12)
    ax.set_xlim(-0.8, len(order) - 0.2)
    ax.set_xlabel("Chromosome", color=MUTED)
    ax.set_ylabel("log2 (female / male coverage)", color=MUTED)
    ax.set_title("Female / male coverage ratio per contig", loc="left", color=INK, fontsize=14, pad=26)

    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=f"{name} contigs")
               for name, c in [*colors.items(), ("Other", AUTOSOME)]]
    handles.append(plt.Line2D([], [], color=INK, lw=2, label="Chromosome median"))
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.01, 1.0), ncol=4, frameon=False, fontsize=10)

    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(length=0, colors=MUTED)
    fig.savefig(output_file, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Female / male coverage ratio per contig.")
    parser.add_argument("--samples", required=True)
    parser.add_argument("--classification", required=True)
    parser.add_argument("--coverage", nargs="+", required=True, help="CoverM TSVs, in sample-sheet order.")
    parser.add_argument("--system", choices=sorted(SEX_COLORS), required=True)
    parser.add_argument("-o", "--output_file", required=True)
    args = parser.parse_args()

    ratios = coverage_ratio(args.samples, args.classification, args.coverage, args.system)
    plot_ratio(ratios, args.system, args.output_file)
    print(ratios.groupby("Chromosomes")["ratio"].median().reindex(list(SEX_COLORS[args.system])).round(2).to_string())
