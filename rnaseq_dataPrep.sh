#!/bin/bash

path+=/Users/suhanibhanvadia/Desktop/LeRoch_Lab/tools/hisat2-2.2.1
path+=/Users/suhanibhanvadia/Desktop/LeRoch_Lab/tools/samtools-1.19.2
path+=/Users/suhanibhanvadia/Desktop/LeRoch_Lab/tools/bedtools2/bin
path+=/Users/suhanibhanvadia/Desktop/LeRoch_Lab/tools/bowtie2-2.5.3
path+=/Users/suhanibhanvadia/Desktop/LeRoch_Lab/tools/wigToBigWig

# samtools faidx ht2_index_files/Pfalciparum3D7_index.fa && cut -f1,2 ht2_index_files/Pfalciparum3D7_index.fa.fai > Pfalciparum3D7.genome
# grep '\trRNA\t' Pfalciparum3D7_annotation.gff > RNAseq_Outputs/rRNA.bed
# hisat2-build ht2_index_files/Pfalciparum3D7_index.fa ht2_index_files/Pfalciparum3D7_index

# Get FastQC Report
gunzip $1.fastq.gz $2.fastq.gz
fastqc $1.fastq $2.fastq

# Trim based on quality scores, GC content, adapter content, etc for all files
java -jar /Users/username/Desktop/SampleProject/tools/Trimmomatic-0.39/trimmomatic-0.39.jar PE $1.fastq $2.fastq ${3}_pair1-paired.fq.gz ${3}_pair1-unpaired.fq.gz ${3}_pair2-paired.fq.gz ${3}_pair2-unpaired.fq.gz ILLUMINACLIP:Illumina_adaptors.fasta:2:30:10 HEADCROP:15 CROP:130
gunzip ${3}_pair1-paired.fq.gz ${3}_pair2-paired.fq.gz
fastqc ${3}_pair1-paired.fq ${3}_pair2-paired.fq
rm ${3}_pair1-unpaired.fq.gz ${3}_pair2-unpaired.fq.gz

# Mapping for all files
hisat2 -x ./ht2_index_files/Pfalciparum3D7_index -1 ${3}_pair1-paired.fq -2 ${3}_pair2-paired.fq -S ${3}_paired-aligned.sam
gzip $1.fastq $2.fastq ${3}_pair1-paired.fq ${3}_pair2-paired.fq
# Convert to compressed bam file
samtools view -b ${3}_paired-aligned.sam > ${3}_paired-aligned.bam
rm ${3}_paired-aligned.sam
# Sort bam file
samtools sort -o ${3}_sorted.bam -@ 4 ${3}_paired-aligned.bam
# Remove reads with mapping quality below 40
samtools view -b -q 30 ${3}_sorted.bam > ${3}_quality.bam
# Filter out rRNA genes for all files
bedtools intersect -abam ${3}_quality.bam -b RNAseq_Outputs/rRNA.bed -v > ${3}_filteredrRNA.bam
# Keep only properly paired reads for all files
samtools view -b -f 2 -F 4 ${3}_filteredrRNA.bam > ${3}_properlypaired.bam
# Change BAM files into index files for all files
samtools index ${3}_properlypaired.bam

# Visualize the alignment in IGV (genome browser) for all files
/Applications/IGV_2.19.2/igvtools count -w 1 ${3}_properlypaired.bam ${3}_properlypaired.tdf ht2_index_files/Pfalciparum3D7_index.fa

# Statistics
samtools flagstat ${3}_sorted.bam > ${3}_flagstat_sorted.txt
samtools flagstat ${3}_quality.bam > ${3}_flagstat_quality.txt
samtools flagstat ${3}_filteredrRNA.bam > ${3}_flagstat_filteredrRNA.txt
samtools flagstat ${3}_properlypaired.bam > ${3}_flagstat_properlypaired.txt

awk '$3 == "exon"' Pfalciparum3D7_annotation.gff > RNAseq_Outputs/exon.bed
bedtools multicov -split -bams ${3}_properlypaired.bam -bed RNAseq_Outputs/exon.bed > RNAseq_Outputs/Readcounts.txt # add all bam's
python3 RNAseq_Pipeline/combine_exon_read_numbers.py RNAseq_Outputs/Readcounts.txt RNAseq_Outputs/Genecounts.txt 1 # number of samples
python3 RNAseq_Pipeline/extract_annotations_from_gff.py Pfalciparum3D7_annotation.gff RNAseq_Outputs/annotations.txt