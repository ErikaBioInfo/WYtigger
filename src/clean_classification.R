# Clean contig-to-chromosome classification
# Author: Erika Castañeda
# Date: 10 Dec 2023
#
# Maps the de novo assembly contigs to reference chromosomes (MUMmer 4.0.0beta2 output),
# keeps only contigs that align to exactly one chromosome and plots unique vs. duplicate
# contigs per chromosome.
#
# Usage:
#   Rscript clean_classification.R <species> <classification> <chrom_table> <output_csv> <output_plot>
#
#   species         "human" (GRCh38 / hg38, XY system) or "gallus" (GRCg7b, ZW system)
#   classification  whitespace-separated, no header: chromosome accession (may start with ">"),
#                   contig, start, end
#   chrom_table     human:  names_hg38.txt (columns `names`, `Sequence_name`), e.g. chr6_GL000256v2_alt
#                   gallus: NCBI sequence_report.tsv (columns `RefSeq seq accession`, `Chromosome name`)
#   output_csv      exclusive contigs: Chromosomes, Contig_ID, n_alignments
#   output_plot     barplot of unique vs duplicate contigs (PDF/PNG by extension)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("Usage: Rscript clean_classification.R <species> <classification> <chrom_table> <output_csv> <output_plot>")
}
species       <- args[1]
class_file    <- args[2]
chrom_file    <- args[3]
output_csv    <- args[4]
output_plot   <- args[5]

## Classification results (MUMmer)
df <- read_table(class_file, col_names = FALSE, show_col_types = FALSE) %>%
  select(1:4) %>%
  rename(accession = X1, Contig_ID = X2, Start = X3, End = X4) %>%
  mutate(accession = sub("^>", "", accession))

## Reference chromosome names
if (species == "human") {
  # Haplotype (alt), fix, random and chrUn sequences are collapsed to their
  # chromosome prefix, e.g. chr6_GL000256v2_alt -> chr6
  chrom <- read_table(chrom_file, show_col_types = FALSE) %>%
    transmute(accession = names, Chromosomes = sub("_.*$", "", Sequence_name)) %>%
    filter(!is.na(Chromosomes))
  # X and Y are missing from the alias table
  chrom <- bind_rows(chrom, tibble(accession = c("NC_000023.11", "NC_000024.10"),
                                   Chromosomes = c("chrX", "chrY")))
} else if (species == "gallus") {
  chrom <- read_delim(chrom_file, delim = "\t", escape_double = FALSE,
                      trim_ws = TRUE, show_col_types = FALSE) %>%
    transmute(accession = `RefSeq seq accession`, Chromosomes = `Chromosome name`)
} else {
  stop("species must be 'human' or 'gallus'")
}
chrom <- distinct(chrom, accession, .keep_all = TRUE)

result <- left_join(df, chrom, by = "accession")

unassigned <- filter(result, is.na(Chromosomes))
if (nrow(unassigned) > 0) {
  # Kept as chromosome NA: a contig that also aligns there is not exclusive
  message(nrow(unassigned), " alignments to accessions without a chromosome name: ",
          paste(head(unique(unassigned$accession), 10), collapse = ", "))
}

## Unique vs duplicate contigs
summary_df <- result %>%
  count(Chromosomes, Contig_ID, name = "n_alignments")

exclusive_contigs <- summary_df %>%
  group_by(Contig_ID) %>%
  filter(n() == 1) %>%
  ungroup() %>%
  pull(Contig_ID)

summary_df <- mutate(summary_df, exclusive = Contig_ID %in% exclusive_contigs)

counts <- summary_df %>%
  group_by(Chromosomes, exclusive) %>%
  summarise(num_contigs = sum(n_alignments), .groups = "drop")

p <- ggplot(counts, aes(x = Chromosomes, y = num_contigs,
                        fill = factor(exclusive, levels = c(FALSE, TRUE),
                                      labels = c("Duplicate", "Unique")))) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = num_contigs), position = position_dodge(width = 0.9), vjust = -0.5) +
  scale_fill_manual(values = c(Duplicate = "brown3", Unique = "green4"), name = NULL) +
  labs(title = "Unique vs Duplicate Contigs", x = "Chromosomes", y = "Number of Contigs") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(output_plot, p, width = 14, height = 6)

## Exclusive contigs (aligned to a single, named chromosome)
classified <- summary_df %>%
  filter(exclusive, !is.na(Chromosomes)) %>%
  select(Chromosomes, Contig_ID, n_alignments)
write_csv(classified, output_csv)
