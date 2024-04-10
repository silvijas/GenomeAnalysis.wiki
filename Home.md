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


Step 5. **[SPAdes](https://github.com/ablab/spades) Genome Assembler**

An open source tool for de novo assembly, initially designed for single cell and multi-cells bacterial data sets. 

With following command SPAdes will provide hybrid assemble of a genome using short pair-end Illumina reads and long-read sequencing data from PacBio.

Arguments : 
* -1 and -2 :: Paths to the compressed FASTQ files with forwards reads and reverse reads from Illumina sequencing, respectively.
* --pacbio :: Flag that specify that long reads from PacBio sequencing will be used as supplementary data.
* -o :: Path to the output directory.

Some the output files : 
* _contigs.fasta_ :: File that contains assembled contigs (sequences of DNA that were assembled from the reads, 
 longer than the original reads and represent contiguous sequences of the genome).
* _scaffolds.fasta_ :: Scaffolds are contigs that have been connected together with gaps (that are typically filled with series of 'N' characters, represent the regions where the exact sequence is unknown) between them to represent longer sequences of the genome.

### Flye genome assembly improvements 

In order to improve a genome assembly using Pilon with Illumina paired-end reads, the first step is to align these reads to the Flye assembly of the PacBio reads [created in the step 4] and create a BAM file.
BAM file will provide a reference for Pilot to know where the Illumina reads map onto the Flye assembly, and these information will be used to make corrections that will improve the quality of the final assembly.

Function _mem_, from BWA [version 0.7.17], was used for mapping Illumina reads onto assembly fasta. It provides SAM file as output.

...

SAMtools [version 1.19] is used to : 
- `view` :: convert SAM file to BAM format
- `sort` :: sorts BAM file (as Pilon require sorted BAM file)
- `index` :: creates an index for the sorted BAM file which allows for rapid access to parts of the BAM file (required my Pilon)

...

Step 6. **Pilon**

A software tool used for improving the accuracy of genome assembly. Pilon operates by comparing the provided genome assembly against the aligned reads, identified discrepancies will might indicate errors in the assembly, among them are base substitutions, small insertions and deletions, larger structural errors..
It corrects the assembly to be more representative of the true genome sequence.

With the following command Pilon will polish a genome assembly using Illumina sequencing data in order to improve quality and accuracy of the assembly.

...

Arguments : 
* -- genome :: Path to the genome sequence that we want to correct.
* -- frags :: Path to the bam file containing fragment paired-end alignments, aligned to the -- genome argument using bwa tools.
* -- output :: Sets the prefix for output files.
* -- outdir :: Specifies the directory for output files.

Output file _pilon.fasta_ is revised version of the input genome assembly.

Version used is 1.24.


### Genome assembly evaluation 



Step 7. **[QUAST](https://quast.sourceforge.net/docs/manual.html)** - Quality Assessment Tool for Genome Assemblies.

A tool used to evaluate assemblies by computing and analyzing multiple metrics, even though it does not require a reference genome it will be provided as it improves the assessment.

[NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_009734005.1/) ReqSeq assembly is used (as it is curated database) and file format [_.fna.gz_](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/734/005/GCF_009734005.1_ASM973400v2/) is our reference genome sequence.

Arguments :
* -r :: Reference genome
* -o :: Path to the output directory
* --threads
* --gene-finding :: Assumes that genome is prokaryotic, hence, it applies GeneMarkS for gene finding.

Some of the output files : 
* _report.txt_ :: A summary of the most important metrics
* _report.html_ :: An interactive HTML version of the report.

Spades : 
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/2807aa35-4e4f-44d8-8a3d-2f1e26bcc5a2)

Pilon : 
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/1ef58ccd-6ccf-4413-b72c-afa43d267671)

Based on the metrics





