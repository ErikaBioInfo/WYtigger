# WYtigger: identify autosomal and sex-linked contigs with machine learning
#
# Run:
#   snakemake --use-conda --cores 20
#   snakemake --use-conda --cores 20 --configfile my_config.yaml
#
# Pipeline: FastQC + Trimmomatic -> RepeatMasker -> bwa mem -> Picard MarkDuplicates
#   -> CoverM (coverage), bcftools (heterozygosity), pysam (GC content)
#   -> contig classification (R) -> feature table -> plots + ML models

import csv
import os

configfile: "config.yaml"

R = config["results_dir"]
SRC = os.path.join(workflow.basedir, "src")
ASSEMBLY = config["assembly"]
MASKED = f"{R}/assembly/assembly.masked.fna"

with open(config["samples"]) as fh:
    SAMPLE_SHEET = {row["sample"]: row for row in csv.DictReader(fh, delimiter="\t")}
SAMPLES = list(SAMPLE_SHEET)

wildcard_constraints:
    sample="|".join(SAMPLES)


rule all:
    input:
        expand(f"{R}/fastqc/{{sample}}", sample=SAMPLES),
        f"{R}/classification/classification_plot.pdf",
        f"{R}/plots/class_count.pdf",
        f"{R}/ml/model_metrics.csv",


# ---------------------------------------------------------------- read QC
rule quality_check:
    input:
        r1=lambda wc: SAMPLE_SHEET[wc.sample]["r1"],
        r2=lambda wc: SAMPLE_SHEET[wc.sample]["r2"],
    output:
        directory(f"{R}/fastqc/{{sample}}"),
    log:
        f"{R}/logs/fastqc/{{sample}}.log",
    conda:
        "envs/qc.yaml"
    threads: 2
    shell:
        "mkdir -p {output} && fastqc -t {threads} -o {output} {input.r1} {input.r2} > {log} 2>&1"


rule quality_trimming:
    input:
        r1=lambda wc: SAMPLE_SHEET[wc.sample]["r1"],
        r2=lambda wc: SAMPLE_SHEET[wc.sample]["r2"],
    output:
        paired1=f"{R}/trimmed/{{sample}}_1_paired.fastq.gz",
        unpaired1=f"{R}/trimmed/{{sample}}_1_unpaired.fastq.gz",
        paired2=f"{R}/trimmed/{{sample}}_2_paired.fastq.gz",
        unpaired2=f"{R}/trimmed/{{sample}}_2_unpaired.fastq.gz",
    params:
        adapters=config["adapters"],
    log:
        f"{R}/logs/trimmomatic/{{sample}}.log",
    conda:
        "envs/qc.yaml"
    threads: config["threads"]["trimming"]
    shell:
        """
        trimmomatic PE -phred33 -threads {threads} {input.r1} {input.r2} \
            {output.paired1} {output.unpaired1} {output.paired2} {output.unpaired2} \
            ILLUMINACLIP:{params.adapters}:2:30:10 LEADING:3 TRAILING:3 \
            SLIDINGWINDOW:4:15 MINLEN:36 > {log} 2>&1
        """


# ---------------------------------------------------------------- assembly
rule remove_repeats:
    input:
        ASSEMBLY,
    output:
        MASKED,
    params:
        species=config["repeatmasker_species"],
        outdir=f"{R}/assembly/repeatmasker",
    log:
        f"{R}/logs/repeatmasker.log",
    conda:
        "envs/repeatmasker.yaml"
    threads: config["threads"]["repeatmasker"]
    shell:
        """
        mkdir -p {params.outdir}
        RepeatMasker -species {params.species} -pa {threads} -dir {params.outdir} {input} > {log} 2>&1
        # RepeatMasker writes <name>.masked only when it finds repeats
        masked={params.outdir}/$(basename {input}).masked
        if [ -s "$masked" ]; then cp "$masked" {output}; else cp {input} {output}; fi
        """


rule bwa_index:
    input:
        MASKED,
    output:
        multiext(MASKED, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    log:
        f"{R}/logs/bwa_index.log",
    conda:
        "envs/mapping.yaml"
    shell:
        "bwa index {input} > {log} 2>&1"


rule faidx:
    input:
        MASKED,
    output:
        MASKED + ".fai",
    conda:
        "envs/variants.yaml"
    shell:
        "samtools faidx {input}"


# ---------------------------------------------------------------- mapping
rule bwa_mapping:
    input:
        index=rules.bwa_index.output,
        fasta=MASKED,
        r1=rules.quality_trimming.output.paired1,
        r2=rules.quality_trimming.output.paired2,
    output:
        f"{R}/mapped/{{sample}}.bam",
    log:
        f"{R}/logs/bwa_mem/{{sample}}.log",
    conda:
        "envs/mapping.yaml"
    threads: config["threads"]["mapping"]
    shell:
        """
        bwa mem -t {threads} -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}' \
            {input.fasta} {input.r1} {input.r2} 2> {log} \
            | samtools sort -@ {threads} -O bam -o {output} -
        """


rule mark_duplicates:
    input:
        f"{R}/mapped/{{sample}}.bam",
    output:
        bam=f"{R}/deduplicated/{{sample}}.bam",
        metrics=f"{R}/deduplicated/{{sample}}_duplicates_metrics.txt",
    log:
        f"{R}/logs/picard/{{sample}}.log",
    conda:
        "envs/mapping.yaml"
    shell:
        "picard MarkDuplicates I={input} O={output.bam} M={output.metrics} REMOVE_DUPLICATES=true > {log} 2>&1"


rule index_bam:
    input:
        f"{R}/deduplicated/{{sample}}.bam",
    output:
        f"{R}/deduplicated/{{sample}}.bam.bai",
    conda:
        "envs/mapping.yaml"
    shell:
        "samtools index {input}"


# ---------------------------------------------------------------- features
rule coverage_calculation:
    input:
        f"{R}/deduplicated/{{sample}}.bam",
    output:
        f"{R}/coverage/{{sample}}.tsv",
    log:
        f"{R}/logs/coverm/{{sample}}.log",
    conda:
        "envs/coverm.yaml"
    shell:
        "coverm contig --methods tpm --bam-files {input} --output-file {output} > {log} 2>&1"


rule variant_calling:
    input:
        fasta=MASKED,
        fai=MASKED + ".fai",
        bams=expand(f"{R}/deduplicated/{{sample}}.bam", sample=SAMPLES),
        bais=expand(f"{R}/deduplicated/{{sample}}.bam.bai", sample=SAMPLES),
    output:
        variants=f"{R}/variants/variants.vcf.gz",
        filtered=f"{R}/variants/filtered_variants.vcf.gz",
        genotypes=f"{R}/variants/genotypes.tsv",
    params:
        min_qual=config["min_qual"],
    log:
        f"{R}/logs/bcftools.log",
    conda:
        "envs/variants.yaml"
    shell:
        """
        (bcftools mpileup -Ou -f {input.fasta} {input.bams} \
            | bcftools call -mv -Oz -o {output.variants}
        bcftools filter -i 'QUAL >= {params.min_qual}' -Oz -o {output.filtered} {output.variants}
        bcftools query -H -f '%CHROM\\t%POS[\\t%GT]\\n' {output.filtered} > {output.genotypes}) 2> {log}
        """


rule heterozygosity_calculation:
    input:
        f"{R}/variants/genotypes.tsv",
    output:
        f"{R}/heterozygosity/heterozygosity.csv",
    conda:
        "envs/python.yaml"
    shell:
        "python {SRC}/calculate_heterozygosity.py {input} -o {output}"


rule gc_content_reads:
    input:
        bam=f"{R}/deduplicated/{{sample}}.bam",
        bai=f"{R}/deduplicated/{{sample}}.bam.bai",
    output:
        f"{R}/gc_content/{{sample}}.csv",
    conda:
        "envs/python.yaml"
    shell:
        "python {SRC}/gc_content.py reads {input.bam} -o {output}"


rule gc_content_contigs:
    input:
        ASSEMBLY,
    output:
        f"{R}/gc_content/contigs.csv",
    conda:
        "envs/python.yaml"
    shell:
        "python {SRC}/gc_content.py contig {input} -o {output}"


# ---------------------------------------------------------------- labels
rule clean_classification:
    input:
        classification=config["classification"],
        chrom_table=config["chrom_table"],
    output:
        csv=f"{R}/classification/clean_classified.csv",
        plot=f"{R}/classification/classification_plot.pdf",
    params:
        species=config["reference_species"],
    conda:
        "envs/r.yaml"
    shell:
        "Rscript {SRC}/clean_classification.R {params.species} {input.classification} "
        "{input.chrom_table} {output.csv} {output.plot}"


# ---------------------------------------------------------------- dataset + models
rule data_preprocessing:
    input:
        samples=config["samples"],
        classification=f"{R}/classification/clean_classified.csv",
        coverage=expand(f"{R}/coverage/{{sample}}.tsv", sample=SAMPLES),
        heterozygosity=f"{R}/heterozygosity/heterozygosity.csv",
        gc_reads=expand(f"{R}/gc_content/{{sample}}.csv", sample=SAMPLES),
        gc_contig=f"{R}/gc_content/contigs.csv",
    output:
        features=f"{R}/dataset/features.csv",
    params:
        system=config["system"],
        outdir=f"{R}/dataset",
    conda:
        "envs/python.yaml"
    shell:
        """
        python {SRC}/data_preprocessing.py --samples {input.samples} \
            --classification {input.classification} --coverage {input.coverage} \
            --heterozygosity {input.heterozygosity} --gc-reads {input.gc_reads} \
            --gc-contig {input.gc_contig} --system {params.system} --outdir {params.outdir}
        """


rule graphs:
    input:
        f"{R}/dataset/features.csv",
    output:
        f"{R}/plots/scatter_plot_coverage.pdf",
        f"{R}/plots/scatter_plot_heterozygosity.pdf",
        f"{R}/plots/scatter_plot_GC.pdf",
        f"{R}/plots/class_count.pdf",
    params:
        outdir=f"{R}/plots",
    conda:
        "envs/python.yaml"
    shell:
        "python {SRC}/graphs.py {input} --outdir {params.outdir}"


rule machine_learning:
    input:
        f"{R}/dataset/features.csv",
    output:
        metrics=f"{R}/ml/model_metrics.csv",
        roc=f"{R}/ml/roc_comparison.pdf",
    params:
        outdir=f"{R}/ml",
    conda:
        "envs/python.yaml"
    threads: config["threads"]["mapping"]
    shell:
        "python {SRC}/machine_learning_approach.py {input} --outdir {params.outdir} --n-jobs {threads}"
