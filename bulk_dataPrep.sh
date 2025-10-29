#!/bin/bash

path+=/Users/tools/hisat2-2.2.1
path+=/Users/tools/samtools-1.19.2
path+=/Users/tools/bedtools2/bin
path+=/Users/tools/bowtie2-2.5.3
path+=/Users/tools/wigToBigWig

# ============================================================================================
chmod +x chipseq_dataPrep.sh

mkdir Sample01
./chipseq_dataPrep.sh Sample01_R1 Sample01_R2 Sample01 <MMR>
mkdir Sample02
./chipseq_dataPrep.sh Sample02_R1 Sample02_R2 Sample02 <MMR>
mkdir Sample03
./chipseq_dataPrep.sh Sample03_R1 Sample03_R2 Sample03 <MMR>
mkdir Sample04
./chipseq_dataPrep.sh Sample04_R1 Sample04_R2 Sample04 <MMR>
mkdir Sample05
./chipseq_dataPrep.sh Sample05_R1 Sample05_R2 Sample05 <MMR>
mkdir Sample06
./chipseq_dataPrep.sh Sample06_R1 Sample06_R2 Sample06 <MMR>
mkdir Sample07
./chipseq_dataPrep.sh Sample07_R1 Sample07_R2 Sample07 <MMR>
