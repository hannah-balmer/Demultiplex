# Overview:

**Summary**: This pipeline performs initial quality control checks on Illumina pair-wise dual-match-indexed sequencing data (FASTQ) and then outputs demultiplexed sequencing files and summary stats. 

The quality control step examined per nucleotide position quality score distribution (based on phred scoring).

The demultiplexing step will output a total of i*2 + 4 files, with i representing the number of index sequences. It outputs two files for each matched combination of index sequences (one file containing the first raw sequencing read and the other containing the second) as well as four additional files for instances of mismatched index combinations (hopped) and other disqualifying instances (unknown), with the raw sequencing reads 1 and 2 in separate files as was done for matches too. 

**Heatmap Displaying Index Matching and Misatching**:

![heatmap summary](./Demultiplexing/fin_heatmap.png)

