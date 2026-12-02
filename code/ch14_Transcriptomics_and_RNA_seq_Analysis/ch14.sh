#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 14: Transcriptomics and RNA-seq Analysis
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch14_Transcriptomics_and_RNA_seq_Analysis/ch14.sh

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# conda create -n rnaseq -c conda-forge -c bioconda \
#       fastqc trimmomatic star samtools subread r-base bioconductor-deseq2
# conda activate rnaseq
# mkdir -p rnaseq_demo/{raw,ref,qc_raw,trim,qc_trim,star_index,align,bam_qc,counts,deseq2}

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# fastqc -t 4 -o qc_raw raw/*.fastq.gz

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# for r1 in raw/*_1.fastq.gz; do

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# STAR --runThreadN 4 --runMode genomeGenerate --genomeDir star_index \
#        --genomeFastaFiles ref/Homo_sapiens.GRCh38.dna.chromosome.10.fa \
#        --sjdbGTFfile ref/gencode.v29.annotation_chr10.gtf \
#        --sjdbOverhang 50          # read length - 1
# STAR --runThreadN 4 --genomeDir star_index \
#        --readFilesIn trim/A549_0_1_R1_paired.fq.gz trim/A549_0_1_R2_paired.fq.gz \
#        --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate \
#        --outFileNamePrefix align/A549_0_1_

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# samtools index align/A549_0_1_Aligned.sortedByCoord.out.bam
# samtools flagstat align/A549_0_1_Aligned.sortedByCoord.out.bam

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# featureCounts -T 4 -p --countReadPairs -B -C -s 0 -t exon -g gene_id \
#     -a ref/gencode.v29.annotation_chr10.gtf \
#     -o counts/gene_counts.txt align/*_Aligned.sortedByCoord.out.bam
