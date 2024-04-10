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
| 7.    | Correction of assemblies              | Pilon        |                      | _.png_                | 16.4.    |
| 8.    | Evaluation of assemblies              | Quast        |                      |                       | 16.4.    |
| 9.    | Synteny comparison                    | Blast        |                      |                       | 18.4.    |
| 10.   | Annotations                           | Prokka       |                      |                       | 25.4.    |
| 11.   | Mapping/Aligning                      | BWA          |                      | _.bam_                | 2.5.     |
| 12.   | Counting RNA reads                    | HTseq        |                      | _.readcount.txt_      | 2.5.     |
| 13.   | Differential expression               | DESeq2       |                      | _.png_                | 6.5.     |


## Methods

Explanation of steps noted above.

### Read Quality Control and Pre-processing

Step 1. Perform Quality Control of Illumina reads with FastQC.

Step 2. Perform trimming (pre-processing) of Illumina reads with Trimmomatic.
Flag for pair-end reads.

Step 3. Perform Quality Control on results from step 2.

### Genome assembly
Step 4. Flye genome assembly

Flye version used is 2.9.1.
Arguments used : 
- --pacbio-raw : Indicates that the input reads are raw PacBio reads.
- --out-dir : The directory where Flye will write its output. 
- --treads : The number of CPU threads to use, which speeds up the assembly process, 4 threads were used.

Based on [documentation](https://gensoft.pasteur.fr/docs/Flye/2.9/USAGE.html) [Parameter descriptions section] genome size is no longer required as input and minimum overlap length is chosen based on the length distribution of N90 reads.

From the output : 
- Total read length: 541755197
- Reads N50/N90: 6854/2688
- Minimum overlap set to 3000

The output directory contains several files, including the assembly graph and the final assembly sequences.
- assembly.fasta :: assembled genome, contains contigs and possibly scaffolds.
- assembly_graph :: Represents connectivity of contigs with the assembled genome. It is a visual and data representation of how different reads are linked together base on overlaps found during the assembly process.
- assembly_info.txt :: Provides additional information about contigs, it is tab-delimited table. Contains following columns length, coverage, circular, repetitive, multiplicity, alternative group and graph path.


Step 5. [SPAdes](https://github.com/ablab/spades) Genome Assembler

An open source tool for de novo assembly, initially designed for single cell and multi-cells bacterial data sets.

With following command SPAdes will assemble a genome using pair-end Illumina reads and long-read sequencing data from PacBio.

Arguments : 
* -1 and -2 :: Paths to the compressed FASTQ files with forwards reads and reverse reads from Illumina sequencing, respectively.
* --pacbio :: Flag that specify that long reads from PacBio sequencing will be used as supplementary data.
* -o :: Path to the output directory.

Some the output files : 
* _contigs.fasta_ :: File that contains assembled contigs (sequences of DNA that were assembled from the reads, 
 longer than the original reads and represent contiguous sequences of the genome).
* _scaffolds.fasta_ :: Scaffolds are contigs that have been connected together with gaps (that are typically filled with series of 'N' characters, represent the regions where the exact sequence is unknown) between them to represent longer sequences of the genome.

### Genome assembly improvements 

Step 6. Pilon


### Genome assembly evaluation 



Step 7. 
