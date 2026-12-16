# Quality Control Pre-Demultiplexing

**Goals**: Perform initial data exploration and generate quality score distribution per nucleotide position.

**Sequencing File Info**:

| File name | label | Read length | Phred encoding |
|---|---|---|---|
| 1294_S1_L008_R1_001.fastq.gz | read1 | 101 | +33 |
| 1294_S1_L008_R2_001.fastq.gz | index1  | 8 | +33 |
| 1294_S1_L008_R3_001.fastq.gz | index2 | 8 | +33 |
| 1294_S1_L008_R4_001.fastq.gz | read2 | 101 | +33 |

[Quality score distribution python script](./qc_dist_args.py)

[Shell script for running all four distributions](./dist_run.sh)

[Python script containing quality score calculation function](./bioinfo.py)

**Quality Score Plots**:

Read 1 (raw sequence 1) distribution:
![Read 1 (raw sequence 1) distribution](./1294_S1_L008_R1_001.fastq.gz_dist.png)

Read 2 (index seq 1) distribution:
![Read 2 (index seq 1) distribution](./1294_S1_L008_R2_001.fastq.gz_dist.png)

Read 3 (index sequence 2) distribution:
![Read 3 (index sequence 2) distribution](./1294_S1_L008_R3_001.fastq.gz_dist.png)

Read 4 (raw sequence 2) distribution:
![Read 4 (raw sequence 2) distribution](./1294_S1_L008_R4_001.fastq.gz_dist.png)
