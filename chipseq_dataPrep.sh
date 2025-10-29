#!/bin/bash

# path+=/Users/tools/hisat2-2.2.1
# path+=/Users/tools/samtools-1.19.2
# path+=/Users/tools/bedtools2/bin
# path+=/Users/tools/bowtie2-2.5.3
# path+=/Users/tools/wigToBigWig
# path+=/Users/tools/IGV_2.19.2

# Get FastQC Report
gunzip $1.fastq.gz $2.fastq.gz
fastqc $1.fastq $2.fastq

# Mapping for all files     *** if needed use: bowtie2-build Pfalciparum3D7_Genome.fasta Pfalciparum3D7_index
echo "Map reads to the genome"
bowtie2 -x ./bt2_index_files/Pfalciparum3D7_index -1 $1.fastq -2 $2.fastq -S ${3}_aligned.sam
# bowtie2 -x ./bt2_index_files/Pfalciparum3D7_index -U Sample01.fastq -S Sample01_aligned.sam
gzip $1.fastq $2.fastq

# Convert to compressed bam file
echo "Convert to compressed BAM file" 
samtools view -b ${3}_aligned.sam > ${3}_aligned.bam
rm ${3}_aligned.sam

# Sort bam file
echo "Sort BAM files"
samtools sort -o ${3}_sorted.bam ${3}_aligned.bam

# Remove PCR duplicates
echo “Remove PCR Duplicates”
java -jar /Users/tools/picard.jar MarkDuplicates I=${3}_sorted.bam O=${3}_PCRmarked.bam M=${3}_PCRmarked-metrics.txt REMOVE_DUPLICATES=true

# Remove reads with low mapping quality
echo “Remove reads with low mapping quality”
samtools view -b -q 10 ${3}_PCRmarked.bam > ${3}_quality.bam

# Remove unpaired reads
echo “Keep only properly paired reads”
samtools view -b -f 2 -F 4 ${3}_quality.bam > ${3}_properlypaired.bam

# Convert to bed file
echo “Convert BAM to BED file”
bedtools bamtobed -i ${3}_properlypaired.bam > ${3}_properlypaired.bed

# Convert to tdf file
/Applications/IGV_2.19.2/igvtools count -w 1 ${3}_properlypaired.bam ${3}_properlypaired.tdf bt2_index_files/Pfalciparum3D7_Genome.fasta

# Statistics
samtools flagstat ${3}_sorted.bam > ${3}_flagstat_sorted.txt
samtools flagstat ${3}_PCRmarked.bam > ${3}_flagstat_PCRmarked.txt
samtools flagstat ${3}_quality.bam > ${3}_flagstat_quality.txt
samtools flagstat ${3}_properlypaired.bam > ${3}_flagstat_properlypaired.txt



# # Peak calling with MACS2
# macs3 callpeak \
#   -t Project01/Sample01/${1}/${1}_properlypaired.bam \
#   -c Project01/Sample02/${2}_properlypaired.bam \
#   -f BAMPE \
#   -g 2.3e7 \
#   -n ${1}_callpeak \
#   --outdir Project01/macs/ \
#   -q 0.01

# # LOOK AT MMR-NORMALIZED FIRST -------------------------------
# echo Get read count per nucleotide in the genome
# bedtools genomecov -d -i ${3}_properlypaired.bed -g Pfalciparum3D7_Genome.genome > ${3}_Readcounts.txt

# echo Normalize read counts
# python3 /Users/scripts/MMR_normalize_by_nucleotide.py ${3}_Readcounts.txt ${3}_Normalizedcounts.txt $4

#     # echo Convert to WIG with custom Python script
#     # python3 /Users/scripts/make_wig_from_nucleotide_coverage.py Sample01_Normalizedcounts.txt Sample01_Normalizedcounts.wig
#     # echo Convert WIG to TDF
#     # /Applications/IGV_2.19.2/igvtools toTDF Sample01_Normalizedcounts.wig Sample01_Normalizedcounts.tdf bt2_index_files/Pfalciparum3D7_Genome.fasta

# echo Convert to bedGraph
# awk '{print $1, $2-1, $2, $3}' OFS="\t" ${3}_Normalizedcounts.txt > ${3}_Normalizedcounts.bedgraph
# sort -k1,1 -k2,2n ${3}_Normalizedcounts.bedgraph > ${3}_Normalizedcounts_sorted.bedgraph
# /Users/tools/bedGraphToBigWig ${3}_Normalizedcounts_sorted.bedgraph \
#     bt2_index_files/Pfalciparum3D7_Genome.fasta.fai \
#     ${3}_Normalizedcounts.bw

## MERGING ---------------------------------------------------
# # Get correlation coef to merge
# # bedtools genomecov -d -i Sample01/Sample01_properlypaired.bed -g Pfalciparum3D7_Genome.genome > Sample01/Sample01_properlypaired.bedgraph
# # bedtools genomecov -d -i Sample02/Sample02_properlypaired.bed -g Pfalciparum3D7_Genome.genome > Sample02/Sample02_properlypaired.bedgraph

# wigToBigWig Sample01/Sample01_Normalizedcounts.wig Pfalciparum3D7_Genome.genome Sample01/Sample01_Normalizedcounts.bw
# wigToBigWig Sample02/Sample02_Normalizedcounts.wig Pfalciparum3D7_Genome.genome Sample02/Sample02_Normalizedcounts.bw

# multiBigwigSummary bins -b Sample01/Sample01_Normalizedcounts.bw Sample02/Sample02_Normalizedcounts.bw -o Samples_correlation.npz
# plotCorrelation -in Samples_correlation.npz --corMethod pearson --whatToPlot scatterplot -o Samples_correlation_scatterplot.pdf --outFileCorMatrix Samples_correlation_matrix.tsv

# samtools merge -f Sample01/merged_Sample01.bam Sample01/Sample01_properlypaired.bam Sample02/Sample02_properlypaired.bam
# samtools index Sample01/merged_Sample01.bam
# samtools merge -f Sample03/merged_Sample03.bam Sample03/Sample03_properlypaired.bam Sample04/Sample04_properlypaired.bam
# samtools index Sample03/merged_Sample03.bam


# # SUBTRACTING ---------------------------------------------------
# echo Subtracting input
# python /Users/scripts/subtract_norm_txt.py Project01/Sample01/Sample01_Normalizedcounts.txt Project01/Sample02/Sample02_Normalizedcounts.txt Project01/Sample01/Sample01_inputSub.txt
# python /Users/scripts/subtract_norm_txt.py Project01/Sample03/Sample03_Normalizedcounts.txt Project01/Sample04/Sample04_Normalizedcounts.txt Project01/Sample03/Sample03_inputSub.txt

# echo Convert TXT to WIG
# python3 /Users/scripts/make_wig_from_nucleotide_coverage.py Project01/Sample01/Sample01_inputSub.txt Project01/Sample01/Sample01_inputSub.wig
# python3 /Users/scripts/make_wig_from_nucleotide_coverage.py Project01/Sample03/Sample03_inputSub.txt Project01/Sample03/Sample03_inputSub.wig

# echo Convert WIG to TDF
# /Applications/IGV_2.19.2/igvtools toTDF Project01/Sample01/Sample01_inputSub.wig Project01/Sample01/Sample01_inputSub.tdf bt2_index_files/Pfalciparum3D7_Genome.fasta
# /Applications/IGV_2.19.2/igvtools toTDF Project01/Sample03/Sample03_inputSub.wig Project01/Sample03/Sample03_inputSub.tdf bt2_index_files/Pfalciparum3D7_Genome.fasta
