# Project for the course [Genome Analysis](https://www.uu.se/en/study/course?query=1MB462) at Uppsala University VT2024

Aim is to reproduce the results of the research paper "RNA-seq and Tn-seq reveal fitness determinants of vancomycin-resistant Enterococcus faecium during growth in human serum” by Xinglin Zhang et al. 2017. [DOI](https://doi.org/10.1186/s12864-017-4299-9)

## Analysis Workflow
| Order | Analysis                              | Software     | Input file type      | Output file type      | Deadline |
|-------|---------------------------------------|--------------|----------------------|-----------------------|----------|
| 1.    | Reads Quality Check                   | FastQC       | _.fastq.gz_          | _.html_, _.zip_       | 8.4.     |
| 2.    | Reads pre-processing                  | Trimmomatic  | _.fastq.gz_          | _.fq.gz_              | 8.4.     |
| 3.    | Reads Quality Check (after trimming)  | FastQC       | _.fastq.gz_          | _.html_, _.zip_       | 8.4.     |
| 4.    | PacBio genome assembly                | Flye         | _.fastq.gz_          | _.fasta_              | 8.4.     |
| 5.    | PacBio genome assembly                | Canu         | _.fastq.gz_          | _.fasta_              | 12.4.    |
| 6.    | Illumina and Nanopore assembly        | Spades       | _.fasta.gz_, _.fq.gz_| _.fasta_              | 12.4.    |
| 7.    | Evaluation of assemblies              | MUMmerplot   |                      | _.png_                | 16.4.    |
| 8.    | Correction of assemblies              |              |                      |                       | 16.4.    |
| 9.    | Synteny comparison                    | Blast        |                      |                       | 18.4.    |
| 10.   | Annotations                           | Prokka       |                      |                       | 25.4.    |
| 11.   | Mapping/Aligning                      | BWA          |                      | _.bam_                | 2.5.     |
| 12.   | Counting RNA reads                    | HTseq        |                      | _.readcount.txt_      | 2.5.     |
| 13.   | Differential expression               | DESeq2       |                      | _.png_                | 6.5.     |


## Methods

Explanation of steps noted above.

**Read Quality Control**

Step 1. Perform Quality Control of Illumina reads with FastQC.

Step 2. Perform trimming (pre-processing) of Illumina reads with Trimmomatic.
Flag for pair-end reads.

Step 3. Perform Quality Control on results from step 2.


**Read Pre-processing**


