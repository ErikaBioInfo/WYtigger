#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Calculate GC content per contig.

Two modes:

  contig  GC content of each contig sequence in a FASTA file (property of the assembly).
          python gc_content.py contig assembly.fna -o gc_contigs.csv

  reads   GC content of the reads of one sample aligned to each contig (BAM must be
          coordinate-sorted and indexed). Unmapped, secondary and supplementary
          alignments are skipped.
          python gc_content.py reads sample.bam -o gc_sample.csv

GC is computed as (G + C) / (A + C + G + T) * 100, so N's and other ambiguity codes
are ignored. Contigs without A/C/G/T bases (or without reads) get an empty value.

Output: CSV with columns `Contig_ID` and `GC`.

Author: Erika Castaneda
"""

import argparse

import pandas as pd
import pysam


def gc_counts(seq):
    """Return (gc_bases, acgt_bases) for a sequence."""
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    return gc, gc + seq.count("A") + seq.count("T")


def gc_percent(gc, total):
    return round(gc / total * 100, 4) if total else None


def gc_from_fasta(fasta_file):
    rows = []
    with pysam.FastxFile(fasta_file) as fasta:
        for record in fasta:
            gc, total = gc_counts(record.sequence)
            rows.append((record.name, gc_percent(gc, total)))
    return pd.DataFrame(rows, columns=["Contig_ID", "GC"])


def gc_from_bam(bam_file):
    rows = []
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for contig in bam.references:
            gc = total = 0
            for read in bam.fetch(contig):
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                seq = read.query_sequence
                if not seq:
                    continue
                g, t = gc_counts(seq)
                gc += g
                total += t
            rows.append((contig, gc_percent(gc, total)))
    return pd.DataFrame(rows, columns=["Contig_ID", "GC"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="GC content per contig.")
    parser.add_argument("mode", choices=["contig", "reads"],
                        help="'contig': from a FASTA file; 'reads': from an indexed BAM file.")
    parser.add_argument("input_file", help="FASTA (contig mode) or BAM (reads mode).")
    parser.add_argument("-o", "--output_file", required=True, help="Output CSV file.")
    args = parser.parse_args()

    result = gc_from_fasta(args.input_file) if args.mode == "contig" else gc_from_bam(args.input_file)
    result.to_csv(args.output_file, index=False)
