# RNA-seq & ChIP-seq Analysis Pipelines

This repository contains example pipelines for processing and analyzing RNA-seq and ChIP-seq data. The pipelines demonstrate standard bioinformatics workflows, including quality control, alignment, peak calling, differential analysis, and visualization.

## Overview

- **RNA-seq pipeline:** Performs QC, alignment, counting, and differential expression analysis.
- **ChIP-seq pipeline:** Performs QC, alignment, peak calling, annotation, and visualization.
- **Tools used:** FastQC, MultiQC, HISAT2, Bowtie2, SAMtools, MACS3, DESeq2, ChIPseeker, R, Python.

## Pipeline Steps

### RNA-seq
1. **Quality control**: FastQC + MultiQC
2. **Alignment**: HISAT2
3. **Counting reads**: FeatureCounts / HTSeq
4. **Differential expression**: DESeq2
5. **Visualization**: R (ggplot2, pheatmap)

### ChIP-seq
1. **Quality control**: FastQC + MultiQC
2. **Alignment**: Bowtie2
3. **Peak calling**: MACS3
4. **Annotation**: ChIPseeker
5. **Visualization**: R (IGV snapshots, ggplot2)

## Usage
These scripts are intended as examples of reproducible pipelines. They can be adapted to similar datasets with minor modifications.

## Notes
- Sample names and sensitive data have been omitted.
- This repo is for educational and portfolio purposes.
