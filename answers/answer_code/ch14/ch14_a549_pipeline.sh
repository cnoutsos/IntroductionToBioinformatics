#!/bin/bash
# Chapter 14, Q11: full FASTQ-to-counts pipeline for the A549 dexamethasone chr10 data set
# (CRG Bioinformatics Core RNA-seq training data). Needs ~8 GB RAM for STAR on chr10.
# Install: conda create -n rnaseq -c conda-forge -c bioconda fastqc trimmomatic star samtools subread
set -euo pipefail
mkdir -p rnaseq_demo/{raw,ref,qc_raw,trim,star_index,align,counts} && cd rnaseq_demo
(cd raw && curl -s -O https://public-docs.crg.es/biocore/projects/training/RNAseq_2019/resources.tar \
          && tar -xf resources.tar && mv resources/* . && rmdir resources)
(cd ref && curl -s -O https://public-docs.crg.es/biocore/projects/training/RNAseq_2019/annotations.tar \
          && tar -xf annotations.tar && gunzip -f annotations/*.gz)
fastqc -t 4 -o qc_raw raw/*.fastq.gz
ADAPT=$(dirname $(dirname $(which trimmomatic)))/share/trimmomatic/adapters/TruSeq3-PE.fa
for r1 in raw/*_1.fastq.gz; do
  r2=${r1/_1.fastq.gz/_2.fastq.gz}; b=$(basename "$r1" _1.fastq.gz)
  trimmomatic PE -threads 4 "$r1" "$r2" trim/${b}_R1.fq.gz trim/${b}_R1u.fq.gz \
      trim/${b}_R2.fq.gz trim/${b}_R2u.fq.gz ILLUMINACLIP:$ADAPT:2:30:10 \
      LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
done
STAR --runThreadN 4 --runMode genomeGenerate --genomeDir star_index \
     --genomeFastaFiles ref/annotations/Homo_sapiens.GRCh38.dna.chromosome.10.fa \
     --sjdbGTFfile ref/annotations/gencode.v29.annotation_chr10.gtf --sjdbOverhang 50
for r1 in trim/*_R1.fq.gz; do
  b=$(basename "$r1" _R1.fq.gz)
  STAR --runThreadN 4 --genomeDir star_index --readFilesIn "$r1" "${r1/_R1/_R2}" \
       --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate --outFileNamePrefix align/${b}_
  samtools index align/${b}_Aligned.sortedByCoord.out.bam
done
featureCounts -T 4 -p --countReadPairs -B -C -s 0 -t exon -g gene_id \
  -a ref/annotations/gencode.v29.annotation_chr10.gtf -o counts/gene_counts.txt align/*.bam
echo "Counts written to rnaseq_demo/counts/gene_counts.txt - continue with DESeq2 (Section 14.7)."
