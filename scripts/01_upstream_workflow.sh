#!/bin/bash
# RNA-seq upstream workflow: LNCaP TSA vs DMSO (GEO: GSE82204)
# TSA:  SRR3622811 SRR3622823 SRR3622824
# DMSO: SRR3622825 SRR3622826 SRR3622827
# Single-end, reverse-stranded

SAMPLES="SRR3622811 SRR3622823 SRR3622824 SRR3622825 SRR3622826 SRR3622827"

# 1. Quality control
for f in $SAMPLES; do
  fastqc ${f}.fastq
done

# 2. Trimming - Trimmomatic 0.39, single-end
mkdir -p trimmed
for f in $SAMPLES; do
  echo "Trimming $f..."
  java -jar trimmomatic-0.39.jar SE -threads 4 -phred33 \
    ${f}.fastq trimmed/${f}_trimmed.fastq \
    LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:30
done

# 3. Alignment - HISAT2, GRCh38, sorted BAM with SAMtools
mkdir -p bam
for f in $SAMPLES; do
  echo "Aligning $f..."
  hisat2 -q -x /home/shariq/RNA_seq_course/Bulk_fastq_files_analysis/grch38/genome \
    -U trimmed/${f}_trimmed.fastq -p 4 \
    --summary-file bam/${f}.log | samtools sort -@ 2 -o bam/${f}.bam -
done

# 4. Counting - featureCounts, reverse-stranded (-s 2)
# Strandedness verified by comparing -s 0 / 1 / 2 assignment rates
featureCounts -T 4 -s 2 \
  -a /home/shariq/RNA_seq_course/Bulk_fastq_files_analysis/Homo_sapiens.GRCh38.106.gtf \
  -o counts_stranded.txt \
  bam/SRR3622811.bam bam/SRR3622823.bam bam/SRR3622824.bam \
  bam/SRR3622825.bam bam/SRR3622826.bam bam/SRR3622827.bam