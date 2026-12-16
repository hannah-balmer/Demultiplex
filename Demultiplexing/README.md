# Demultiplexing and Index Swapping

**Overview**: This program takes in all four raw Illumina sequencing read files, a newline-delimited text file of index sequences, and a quality score threshold for index reads (0-33). Index reads below this threshold, regardless of sequence, will not be kept and will be written to an output file titled "unknown".

Files 1 and 4 must be your raw sequencing files (forward and reverse, respectively) and files 2 and 3 must be your associated index sequencing reads (forward and reverse, respectively.)

The program outputs two files for each matched combination of index sequences (one file containing the first raw sequencing read from file 1 and the other containing the second from file 4) as well as four additional files for instances of mismatched index combinations (hopped) and other disqualifying instances (unknown), with the raw sequencing reads 1 and 2 in separate files as was done for matches too. Of note, the reverse complement sequence of the second index read (file 3) is what is being compared to the sequence of index read 1 (file 2)

Raw sequencing reads can be tossed in the unknown file due to three circumstances:

1. Either associated index sequence not meeting the quality score threshold
2. Either associated index sequence containing an unknown base ('N')
3. Either associated index sequence not matching to any of the known index sequences

## File Organization:

Pseudocode planning for program: [pseudocode_strategy.txt](./pseudocode_strategy.txt)

Newline-delimited text file of all 24 index seqs: [index_only.txt](./index_only.txt)

Python script of demultiplexing program: [demultiplex.py](./demultiplex.py)

Slurm script to run demultiplexing program: [demux_run.sh](./demux_run.sh)

General bioinformatic functions (quality score calculation) file: [bioinfo.py](./bioinfo.py)

Summary stats of demultiplexing run: [fin.log.md](./fin.log.md)


---

**Summary Output**:

Heatmap of index seq pairing:
![heatmap summary](./fin_heatmap.png)

Summary stats of matched pairs as included in fin.log.md:
```
GTAGCGTA-GTAGCGTA: 8119243, 2.24%
CGATCGAT-CGATCGAT: 5604966, 1.54%
GATCAAGG-GATCAAGG: 6587100, 1.81%
AACAGCGA-AACAGCGA: 8872034, 2.44%
TAGCCATG-TAGCCATG: 10629633, 2.93%
CGGTAATC-CGGTAATC: 5064906, 1.39%
CTCTGGAT-CTCTGGAT: 34976387, 9.63%
TACCGGAT-TACCGGAT: 76363857, 21.02%
CTAGCTCA-CTAGCTCA: 17332036, 4.77%
CACTTCAC-CACTTCAC: 4191388, 1.15%
GCTACTCT-GCTACTCT: 7416557, 2.04%
ACGATCAG-ACGATCAG: 7942853, 2.19%
TATGGCAC-TATGGCAC: 11184304, 3.08%
TGTTCCGT-TGTTCCGT: 15733007, 4.33%
GTCCTAAG-GTCCTAAG: 8830276, 2.43%
TCGACAAG-TCGACAAG: 3853350, 1.06%
TCTTCGAC-TCTTCGAC: 42094112, 11.59%
ATCATGCG-ATCATGCG: 10087503, 2.78%
ATCGTGGT-ATCGTGGT: 6887592, 1.90%
TCGAGAGT-TCGAGAGT: 11741547, 3.23%
TCGGATTC-TCGGATTC: 4611350, 1.27%
GATCTTGC-GATCTTGC: 3641072, 1.00%
AGAGTCCA-AGAGTCCA: 11316780, 3.12%
AGGATAGC-AGGATAGC: 8673180, 2.39%
```

