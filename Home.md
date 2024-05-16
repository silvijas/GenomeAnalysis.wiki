# Project for the course [Genome Analysis](https://www.uu.se/en/study/course?query=1MB462) at Uppsala University VT2024

Aim is to reproduce the results of the research paper "RNA-seq and Tn-seq reveal fitness determinants of vancomycin-resistant Enterococcus faecium during growth in human serum” by Xinglin Zhang et al. 2017. [DOI](https://doi.org/10.1186/s12864-017-4299-9)

## Project plan
| Order | Analysis                              | Software     | Input file type      | Output file type      | Deadline | Done   |
|-------|---------------------------------------|--------------|----------------------|-----------------------|----------|--------|
| 1.    | Reads Quality Check                   | FastQC       | _.fastq.gz_          | _.html_, _.zip_       | 08.04.   | 08.04. |
| 2.    | Reads pre-processing                  | Trimmomatic  | _.fastq.gz_          | _.fq.gz_              | 08.04.   | 08.04. |
| 3.    | Reads Quality Check (after trimming)  | FastQC       | _.fastq.gz_          | _.html_, _.zip_       | 08.04.   | 08.04. |
| 4.    | PacBio genome assembly                | Flye         | _.fastq.gz_          | _.fasta_              | 08.04.   | 09.04. |
| 5.    | Illumina and Nanopore genome assembly | Spades       | _.fasta.gz_, _.fq.gz_| _.fasta_              | 12.04.   | 09.04. |
| 6.    | Correction of assemblies              | Pilon        | _.fasta_, _.bam_     | _.fasta_              | 16.04.   | 09.04. |
| 7.    | Evaluation of assemblies              | Quast        | _.fasta_, _.fna_     | _.pdf_, _.html_...    | 16.04.   | 10.04. |
| 8.    | Evaluation of assemblies              | BUSCO        | _.fasta_, _.fna_     | _.txt_, _.tsv_ ...    | 18.04.   | 12.04. |
| 9.    | Synteny comparison                    | Blast        | _.fasta_, _.fna_     | _.png_, _.out_        | 18.04.   | 10.04. |
| 10.   | Annotations                           | Prokka       | _.fasta_             | _.gff_,               | 25.04.   | 10.04. |
| 11.   | Mapping/Aligning RNA reads            | BWA          | _.fasta_             | _.bam_, _.bai_ ...    | 02.05.   | 11.04. |
| 12.   | Counting RNA reads                    | HTseq        | _.gff_, _.bam_       | _.readcount.txt_      | 02.05.   | 12.04. |
| 13.   | Differential expression               | DESeq2       | _.readcount.txt_     | _.png_                | 06.05.   | 14.04. |
| 14.   | Mapping/Aligning Tn  reads            | BWA          | _.fasta_             | _.bam_, _.bai_        | 06.05.   | 12.04. |
| 15.   | Counting Tn reads                     | HTseq        | _.gff_, _.bam_       | _.readcount.txt_      | 06.05.   | 14.04. |
| 16.   | Identifying genes                     | R            | _.readcount.txt_     | _.csv_                | extra    | 18.04. |
| 17.   | Identifying plasmids                  | PlasmidFinder| _.fasta_             | _.tsv_, _.fsa_        | extra    | 18.04. |
| 18.   | Antibiotic resistance                 | Abricate     | _.fasta_             | _.tsv_                | extra    | 18.04. |
| 19.   | Quality control of SNP data           | FastQC       | _.fastq.gz_          | _.html_, _.zip_       | extra    | 21.04. |
| 20.   | SNP analysis                          | bwa, samtools, bcftools | _.fastq.gz_ | _.vcf_, _.txt_      | extra    | 21.04. |
| 21.   | Identifying genes                     | EggNOG       | _.gff_, _.fasta_     | _.gff_, _.hits_       | extra    | 23.04. |


## Methods

Explanation of steps noted above.

### Read Quality Control and Pre-processing 

The first step in bioinformatics analysis workflow is to assess the quality and integrity of raw sequence data. Input files are in `fastq` format that evolved from `fasta` format file, it contains information about quality.

Tool [FastQC](https://github.com/s-andrews/FastQC) is used to examine quality metrics based on the information stored in a `fastq` file. It generates various analyses, including per base sequence quality, sequence duplication levels, and overrepresented sequences, among others. Results can help us identify problems in our data. Some of the data problems we can overcome in down-stream analysis, but for some we need to contact sequencing facility (if results do not correspond to the expected quality).

Version used 0.11.9. 

Step 1. Perform Quality Control of Illumina reads with FastQC.

      ILL1=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_1_clean.fq.gz
      ILL2=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_2_clean.fq.gz

      fastqc -o $ILL1 $ILL2 

FastQC generate [reports](https://github.com/silvijas/GenomeAnalysis/tree/main/results/00_FastQC) (in .pdf and .html format) and as our data have already been cleaned it have passed all analysis.

Step 2. Perform trimming of Illumina reads with [Trimmomatic](http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/TrimmomaticManual_V0.32.pdf).

Trimming is a part of pre-processing data. Aim is to improve the overall data quality before we start with downstream analyses. 
Reasons to do the trimming : 
* reads often have lower quality towards the ends (due to do how sequencing technologies work)
* adapters and primers used during library preparation are sometimes included in the reads, hence we need to remove them in order for them not to interfere with read mapping and assembly.

With trimming we are also ensuring uniformity of read lengths.

      ILL1=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_1_clean.fq.gz

      ILL2=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_2_clean.fq.gz
      ODir=~/GenomeAnalysis/analysis/01_Trimmomatic
      FP=${ODir}/E745-1_out_forward_paired.fastq
      RP=${ODir}/E745-1_out_reverse_paired.fastq
      FUP=${ODir}/E745-1_out_forward_unpaired.fastq
      RUP=${ODir}/E745-1_out_reverse_unpaired.fastq

      java -jar /sw/bioinfo/trimmomatic/0.39/snowy/trimmomatic-0.39.jar PE -threads 2 -phred33 \
      $ILL1 $ILL2 $FP $FUP $RP $RUP   \ 
      ILLUMINACLIP:/sw/bioinfo/trimmomatic/0.39/snowy/adapters/TruSeq3-PE.fa:2:30:7 TRAILING:3 SLIDINGWINDOW:4:30 MINLEN:36

Arguments : 
* `PE`: Indicates that the input data are paired-end reads.
* `-threads 2` : Allocates 2 CPU threads to improve the processing speed by allowing parallel computation.
* `-phred33` : Specifies that the quality scores in the input data are encoded using the Phred+33 format (a common encoding for Illumina data).
* `ILLUMINACLIP:/sw/bioinfo/trimmomatic/0.39/snowy/adapters/TruSeq3-PE.fa:2:30:7` : Directs Trimmomatic to trim Illumina adapter sequences found in the specified file, with parameters indicating a seed mismatch count of 2, a palindrome clip threshold of 30, and a simple clip threshold of 7.
* `TRAILING:3` : Cuts off the end of reads if the bases have a quality score below 3 (improving the overall quality by removing low-quality bases).
* `SLIDINGWINDOW:4:30` : Applies a sliding window trimming approach, cutting the read once the average quality within a 4-base window drops below 30.
* `MINLEN:36` : Drops any reads that fall below 36 bases in length *after* trimming (so that all remaining reads are of a minimum acceptable length for further analysis).

Each of these parameters helps in fine-tuning the trimming process. I have chosen the specific values based on the information that I have read on multiple forums (unfortunately I did not saved the links).

Trimmomatic output contains : 
* surviving analysis that tells us how many reads have survived after trimming.
* how many reads were dropped (removed) after the trimming because they were short or low in quality 
* trimmed output

From the output of performed analysis we can see that only 0.03% of reads were cut (as expected because used Illumina reads were already pre-processed).

Input Read Pairs: 1666667 
Both Surviving: 1666212 (99.97%) 
Forward Only Surviving: 455 (0.03%) 
Reverse Only Surviving: 0 (0.00%) 
Dropped: 0 (0.00%)

Step 3. Perform Quality Control on the results from step 2.

      ODir=~/GenomeAnalysis/results/02_FastQC_trimmed/
      IDir=~/GenomeAnalysis/results/01_Trimmomatic
      FP=${IDir}/E745-1_out_forward_paired.fastq
      RP=${IDir}/E745-1_out_reverse_paired.fastq
      FUP=${IDir}/E745-1_out_forward_unpaired.fastq
      RUP=${IDir}/E745-1_out_reverse_unpaired.fastq
      
      fastqc -o $ODir $FP $FUP $RP $RUP

### Genome assembly
Step 4. [Flye](https://github.com/fenderglass/Flye) genome assembly

Flye is a de novo assembler for single molecule sequencing reads (long reads) designed to assemble large and complex genomes. In the first step, algorithm is used to construct a disjointig assembly by creating an initial set of highly accurate but fragmented consensus sequences from the reads. These disjointigs are then used to build a repeat graph which represents all possible connections between the disjointigs, capturing the repetitive structures within the genome. Flye iteratively resolves these connections in the repeat graph, simplifying it to produce the final assembled sequence, allowing for the construction of accurate genomes even in the presence of high sequence variability and structural complexity.

      flye --pacbio-raw ~/GenomeAnalysis/data/DNA/PacBio/* --out-dir ~/GenomeAnalysis/analysis/03_Flye/ --threads 4

Flye version used is 2.9.1.
Arguments used : 
- `--pacbio-raw` : Indicates that the input reads are raw PacBio reads.
- `--out-dir` : The directory where Flye will write its output. 
- `--treads` : The number of CPU threads to use, which speeds up the assembly process, 4 threads were used.

Based on [documentation](https://gensoft.pasteur.fr/docs/Flye/2.9/USAGE.html) [Parameter descriptions section] genome size is no longer required as input and minimum overlap length is chosen based on the length distribution of N90 reads. 
With the used version there is guarantee that assembled sequences do not have gaps, as scaffolding was not performed by default. By default there was one iteration of polishing of created assembly. 

The output directory contains several files, including the assembly graph and the final assembly sequences.
- `assembly.fasta` : File containing assembled genome, contains contigs and possibly scaffolds.
- `assembly_graph.{gfa|gv}` : Represents connectivity of contigs with the assembled genome. It is a visual and data representation of how different reads are linked together base on overlaps found during the assembly process.
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/8b69790e-d520-4421-b4a8-5adc5cc63df8)
- `assembly_info.txt` : Provides additional information about contigs, it is tab-delimited table. Contains following columns length, coverage, circular, repetitive, multiplicity, alternative group and graph path.
- `flye.log` : Log files that detail each step's progress and computational resource usage, and among other things contains assembly statistics.
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/b6a6baff-488d-440b-b3c4-3f7ec987b901)
- `params.json` : File that contains parameter values used during assembly. `min_overlap = 3000` This is a minimum overlap length for two reads to be considered overlapping. This parameter was chosen automatically. Higher the value the repeat graph is less tangled, but careful as higher value can lead to assembly gaps.


Step 5. **[SPAdes](https://github.com/ablab/spades) Genome Assembler**

An open source tool for de novo assembly, initially designed for single cell and multi-cells bacterial data sets, for a short read data. It operates by constructing a de Bruijn graph from k-mers (short overlapping substrings derived from reads) and it processes multiple k-mer sizes simultaneously to enhance the assembly quality. SPAdes first corrects errors in reads before graph construction to improve accuracy, then simplifies the graph by removing errors and resolving small repeats. Last step is using various techniques/strategies of optimizatio to resolve complex regions and repetitive sequences. End result should be high-quality genome assembly.

With following command SPAdes will provide hybrid assemble of a genome using short pair-end Illumina reads and long-read sequencing data from PacBio.

     spades.py \
     -1 ~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_1_clean.fq.gz \ 
     -2 ~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_2_clean.fq.gz \ 
     --pacbio ~/GenomeAnalysis/data/DNA/PacBio/* \ 
     -o ~/GenomeAnalysis/analysis/04_Spades/


Arguments : 
* `-1` and `-2` Paths to the compressed FASTQ files with forwards reads and reverse reads from Illumina sequencing, respectively. Combination of both options specify that we have the paired-end reads.
* `--pacbio` Flag that specify that long reads from PacBio sequencing will be used as supplementary data.
* `-o` Path to the output directory where the assembled genome will be stored.

Some the output files : 
* `_contigs.fasta_` File that contains assembled contigs (sequences of DNA that were assembled from the reads, 
 longer than the original reads and represent contiguous sequences of the genome).
* `_scaffolds.fasta_` Scaffolds are contigs that have been connected together with gaps (that are typically filled with series of 'N' characters, represent the regions where the exact sequence is unknown) between them to represent longer sequences of the genome.

### Flye genome assembly improvements 

In order to improve a genome assembly using Pilon with Illumina paired-end reads, the first step is to align these reads to the Flye assembly of the PacBio reads [created in the step 4] and create a BAM file.
BAM file will provide a reference for Pilot to know where the Illumina reads map onto the Flye assembly, and these information will be used to make corrections that will improve the quality of the final assembly.

Function `mem`, from `BWA `[version 0.7.17], was used for mapping Illumina reads onto assembly `fasta`. It provides `.sam` file as output.


     ODir=~/GenomeAnalysis/analysis/05_Mapping_Illumina2PacBio
     ASMB=~/GenomeAnalysis/analysis/03_Flye/assembly.fasta

     ILL1=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_1_clean.fq.gz

     ILL2=~/GenomeAnalysis/data/DNA/Illumina/E745-1.L500_SZAXPI015146-56_2_clean.fq.gz

     bwa mem -t 8 $ASMB $ILL1 $ILL2 > "${ODir}/aln_Ill2PacBio.sam"

     samtools view -bo "${ODir}/aln_Ill2PacBio.bam" "${ODir}/aln_Ill2PacBio.sam"
     samtools sort "${ODir}/aln_Ill2PacBio.bam" -o "${ODir}/aln_Ill2PacBio_sorted.bam"
     samtools index "${ODir}/aln_Ill2PacBio_sorted.bam"

SAMtools [version 1.19] is used to : 
- `view` convert SAM file to BAM format
- `sort` sorts BAM file (as Pilon require sorted BAM file)
- `index` creates an index for the sorted BAM file which allows for rapid access to parts of the BAM file (required my Pilon)


Step 6. **[Pilon](https://github.com/broadinstitute/pilon)**

A software tool that improves the accuracy of genome assembly. Pilon operates by comparing the provided genome assembly against the aligned reads, identified discrepancies will might indicate errors in the assembly, among them are base substitutions, small insertions and deletions, larger structural errors..
It corrects the assembly to be more representative of the true genome sequence.

With the following command Pilon will polish a genome assembly using Illumina sequencing data in order to improve quality and accuracy of the assembly.

     ODir=~/GenomeAnalysis/analysis/06_Pilon
     Genome=~/GenomeAnalysis/analysis/03_Flye/assembly.fasta
     Frags=~/GenomeAnalysis/analysis/05_Mapping_Illumina2PacBio/aln_Ill2PacBio_sorted.bam
     
     java -jar $PILON_HOME/pilon.jar --genome $Genome --frags $Frags --output pilon --outdir $ODir 

Arguments : 
* `-- genome` Path to the genome sequence that we want to correct.
* `-- frags` Path to the bam file containing fragment paired-end alignments, aligned to the -- genome argument using bwa tools.
* `-- output` Sets the prefix for output files.
* `-- outdir` Specifies the directory for output files.

Output file `pilon.fasta` is revised version of the input genome assembly.

Version used is 1.24.


### Genome assembly evaluation 

Step 7. **[QUAST](https://quast.sourceforge.net/docs/manual.html)** - Quality Assessment Tool for Genome Assemblies.

A tool used to evaluate assemblies by computing and analyzing multiple metrics such as the number of contigs, N50, L50, the size of the largest contig.

Comparison between assemblies can be done with or without the reference genome. As providing reference genome improves the assessment, reference genome was used.
[NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_009734005.1/) ReqSeq assembly is used (as it is curated database) and file format [_.fna.gz_](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/734/005/GCF_009734005.1_ASM973400v2/) is reference genome sequence that I have used. 

     ODir=~/GenomeAnalysis/analysis/07_Quast
     REF=~/GenomeAnalysis/data/REF/GCF_009734005.1_ASM973400v2_genomic.fna.gz
     S_ASS=~/GenomeAnalysis/analysis/04_Spades/contigs.fasta
     P_ASS=~/GenomeAnalysis/analysis/06_Pilon/pilon.fasta
     
     quast.py $S_ASS -r $REF -o "${ODir}/Spades" --threads 8 --gene-finding
     quast.py $P_ASS -r $REF -o "${ODir}/Pilon"  --threads 8 --gene-finding

Arguments :
* `-r` Reference genome
* `-o` Path to the output directory
* `--threads`
* `--gene-finding` Assumes that genome is prokaryotic, hence, it applies GeneMarkS for gene finding.

Some of the output files : 
* `report.txt` A summary of the most important metrics
* `report.html` An interactive HTML version of the report.

Interpretation :

Pilon: 
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/2807aa35-4e4f-44d8-8a3d-2f1e26bcc5a2)

Spades: 
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/1ef58ccd-6ccf-4413-b72c-afa43d267671)

Based on the metrics Spades assembly : 
- has higher N50 value, indicating larger contiguous sequences in the assembly
- has largest contig in the assembly
- the number of misassemblies is slightly lower

Total length of both assemblies is roughly equivalent to the reference length, which suggest that both assemblies have good coverage of the genome.

The GC content of both assemblies is very close to the reference GC content which is good and suggests that there are no major biases in base composition in either assembly.

Based on everything mentioned above, further analysis will be done with the genome assembled with Spades (hybrid approach).


### Synteny Comparison

Synteny refers to the conservation of order of genes between compared sequences.

Step 8: **[BLAST](https://www.ncbi.nlm.nih.gov/books/NBK279690/)** - Basic Local Alignment Search Tool

We are looking to find regions in assembly that are similar to regions in the reference genome, and in the same order. Comparing syntenic regions helps identify conserved and variable genomic elements. Conserved elements suggest essential functions that have been maintained through evolution, while variable regions might indicate adaptations to specific niches or environments, or the acquisition of new traits like antibiotic resistance. 

In the following line of code assembly and reference genome will be compared using `blastn` command (as it will be nucleotide-nucleotide comparison).

     ODir=~/GenomeAnalysis/analysis/08_Synteny
     REF=~/GenomeAnalysis/data/REF/GCF_009734005.1_ASM973400v2_genomic.fna.gz
     ASM=~/GenomeAnalysis/analysis/04_Spades/contigs.fasta

     blastn -query $ASM -subject <(gunzip -c $REF) -outfmt 6 -out "${ODir}/spades_blast.out"

Arguments : 
* `-query` Spades genome assembly
* `-subject` reference sequence, as it needs to be in the `.fasta` format decompression is done with `gunzip -c`.
* `-outfmt 6` output will be in the tabular form.
* `-out` file where blast will write output.

Columns of output file : 
   1.  `qseqid`    query or source (gene) sequence id
   2.  `sseqid`    subject or target (reference genome) sequence id
   3.  `pident`    percentage of identical positions
   4.  `length`    alignment length (sequence overlap)
   5.  `mismatch`  number of mismatches
   6.  `gapopen`   number of gap openings
   7.  `qstart`    start of alignment in query
   8.  `qend`      end of alignment in query
   9.  `sstart`    start of alignment in subject
  10.  `send`      end of alignment in subject
  11.  `evalue`    [expect value](https://www.metagenomics.wiki/tools/blast/evalue)
  12.  `bitscore`  [bit score](https://www.metagenomics.wiki/tools/blast/evalue)
If necessary output columns can be [defined](https://www.metagenomics.wiki/tools/blast/blastn-output-format-6) also.

**Visualization of synteny** 

Artemis Comparison Tool = [ACT](https://sanger-pathogens.github.io/Artemis/ACT/) is a tool that visually compare genome sequences and identify regions of similarity and differences. 
Synteny plot where assembled genome was compared to the reference genome : 
![Screenshot 2024-05-15 170944](https://github.com/silvijas/GenomeAnalysis/assets/44141221/1a5ecc67-5d02-401a-85a6-3eda18167b20)

Explanation of the synteny plot : 
- Threads/lines are used to connect homologous regions between genomes. If the lines crisscross it is indicator of rearrangements (inversions, translocations).
- Blue and red block represent regions of synteny (sequences are conserved between compared genomes). `Blue` indicates that sequences are aligned in the opposite direction. `Red` indicates that sequences are aligned in the same direction.
- Numerical labels represent the coordinate positions within each genome that is being compared.

Interpretation of the synteny plot : 
- Large red blocks that indicate that regions are highly conserved.
- There is a lot of blue strips that indicate that inversion occurred.
- As bacterial genome was assembled we are not concerned with with block of read strips that map beginning of one sequence to the ending of another, as it the relative position of bacterial genome.
- There is a small part of the assembled genome that did not match to the reference genome which can be due to a lot of thing. For example, (1) assembly contains a novel genes that are absent in the reference genome which are potentially unique for the species, (2) structural variation occurred across large genomic region, which unable alignment, (3) it can be some kind of contamination. The region in question could be analysed further more to make informed conclusion about it.
- Overall, conclusion can be made that synteny is preserved in considerable portion of the genome (both in direct and inverted orientation).


### Genome Annotation 

It is the process of identifying the locations of genes and all of the coding regions in a genome, determining what those genes do and labelling them with useful information.

An annotation consist of series of features (such as genes, regulatory elements, gene function, other genomic elements) and their locations on the genome.

Step 9: **[PROKKA](https://github.com/tseemann/prokka#invoking-prokka)** 

A software tool for the rapid annotation of prokaryotic genomes. It processes assembled genomic DNA sequences and predicts potential genes, assigning functional annotations such as gene names, protein products, and functional descriptions based on similarity to known proteins.

     ODir=~/GenomeAnalysis/analysis/09_Prokka
     ASM=~/GenomeAnalysis/analysis/04_Spades/contigs.fasta

     prokka --outdir $ODir --force --prefix spades_prokka \
            --genus Enterococcus --species faecium --strain E745 \
            --kingdom Bacteria --gram pos \
            $ASM

Arguments :
* `--outdir` output directory
* `--force` force overwriting existing output directory
* `--prefix` filename output prefix
* `--genus` Genus name
* `--species` Species name
* `--strain` Strain name
* `--kingdom` 
* `--gram` can be positive pr negative
* Path to fasta file of assembly. 

Some of the output files : 
* `.gff` Annotated genome that contains sequence and annotation data.
* `.fna` Fasta file of the input contig sequences
* `.faa` Fasta file of the translated protein sequences
* `.txt` Statistics relating to the annotated features found.
* `.tsv` Tab-separated file of all features : locus_tag, ftype, len_bp, gene, EC_number, COG, product

Results : 
organism: Enterococcus faecium E745 
contigs: 36
bases: 3148469
CDS: 3068
rRNA: 15
tRNA: 59
tmRNA: 1

In the paper they have predicted 3095 coding sequences.


### Differential expression analysis between rich medium and heat-inactivated serum conditions

In order to do expression analysis we need to map RNA-Seq data to assembled genome (final output file _sorted.bam), count the reads that map to each gene or feature in our annotated genome (with HTSeq) and then perform differential expression analysis (with DESeq2 in R) on read counts in Serum and BHI environment.

Step 10: **RNA reads mapping**  

In order to align RNA-Seq data first step was to index the assembled genome.

RNA-Seq data contained paired and single reads, I have used paired reads as I understood from the paper that it is what they used.
The first step, using BWA MEM to map RNA reads to a DNA assembly, in order to locate where these RNA sequences originate in the genome. This alignment helps identify which parts of the genome are actively being transcribed into RNA.
The second step, processing mapped reads in order to be ready for down-stream analysis.

For every sample following functions were performed :

	bwa mem -t 8 $ASMB $ILL1 $ILL2 > ${prefix}.sam
	samtools view  ${prefix}.sam        -bo ${prefix}.bam
	samtools sort  ${prefix}.bam        -o  ${prefix}_sorted.bam
	samtools index ${prefix}_sorted.bam -o  ${prefix}_sorted.bai

	samtools flagstat ${prefix}_sorted.bam > ${prefix}_flagstat.txt
	samtools idxstats ${prefix}_sorted.bam > ${prefix}_idxstats.txt

In order to obtain statistic about how RNA reads are mapped to the assembled genome few additional steps are done : 

	total_reads=$(grep -P 'in total' ${prefix}_flagstat.txt | grep -oP '\d+' | head -1)

    	mapped_reads=$(grep -P 'mapped \(' ${prefix}_flagstat.txt | grep -oP '\d+' | head -1)

 	percentage=$(grep -P 'mapped \(' ${prefix}_flagstat.txt | head -1 | grep -oP '(?<=\()\d+\.\d+(?=%)')

    	echo "$id,$mapped_reads,$total_reads,$percentage" >> "${ODir}/percentages.csv"

From the percentages file we can see that a high mapping rate, which suggests that the assembly accurately represents the genetic material of the organism, covering most of the genomic regions that are actively transcribed into RNA. It is also suggesting that subsequent analyses using this RNA-seq data will be robust and informative.
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/c71ed2fe-df84-4034-bd59-cb483062ab04)


Step 11: **[HTSeq](https://htseq.readthedocs.io/en/release_0.9.1/count.html#count) - Read count**

In order to perform differential expression analysis task of counting aligned sequence reads on every feature from a list of genomic features (in this case annotation file is used `.gff`) needs to be done.

htseq-count processes aligned RNA-Seq reads to count the overlaps between reads and the features of interest specified in an annotation file. It aligns each read to genomic features based on user-defined parameters (like feature type and ID) and then goes through these overlaps to quantify how many reads map to each feature, such as genes or exons. 

As `htseq` works with `.gff` files that does not contain the contig sequences, it was removed with the following line.

     sed '/^##FASTA/Q' spades_prokka.gff > spades_prokka_noSeq.gff


For every `*_sorted.bam` file produced in the previous step following command was used to calculate number of reads per gene. Folder tag was extracted from the name of the sample.

	ODir=~/GenomeAnalysis/analysis/[11_Read_counts](https://github.com/silvijas/GenomeAnalysis/tree/main/results/11_Read_counts)
	BAMs=~/GenomeAnalysis/analysis/10_RNA_mapping
	ANN=~/GenomeAnalysis/analysis/09_Prokka/spades_prokka_noSeq.gff

	## Function that assigns tag to file depending on a folder where it originated.
	get_folder_tag(){
		if [[ $1 == *"BH"* ]]; then
			echo "BH"
		elif [[ $1 == *"Serum"* ]]; then 
			echo "Serum"
		else 
			echo "Error"
		fi
	}

	htseq-count -t CDS -r pos -i ID $file -f bam -s no $ANN > "${ODir}/${folder_tag}_${id}_readcount.txt"

Arguments : 
- `-t CDS` This specifies the type of feature to count in the GFF/GTF annotation file. CDS stands for "coding sequence," indicating that only reads mapping to coding sequences will be counted. 
- `-r pos` Indicates that input files `*_sorted.bam` are sorted by alignment position.
- `-i ID`  Sets the attribute in the GFF/GTF file to be used to identify the feature (gene, exon, etc.).
- `-f bam`  Indicates the format of the input file.
- `-s no` Specifies that the data are not strand-specific.

Using paired-end reads is not the problem, as the script is designed to count "units of evidence" for gene expression, hence, even if both mates are mapping to the same gene they will be counted only once.


Step 12: **[DESeq2](https://bioc.ism.ac.jp/packages/2.14/bioc/vignettes/DESeq2/inst/doc/beginner.pdf) - Expression analysis**

By mapping RNA reads to the genome we are able to quantify gene expression levels by counting how many reads map to specific genes or regions, providing insights into the transcriptional activity under specific conditions or treatments.

DESeq2 is a statistical package for analysing differential expression across different experimental conditions.   It works by taking normalized count data, which are derived from tools like htseq-count, as input. The core of DESeq2’s methodology is based on a model using negative binomial distribution to account for both the mean and variance associated with biological and technical variability in count data. The results are adjusted for multiple testing (using methods like the Benjamini-Hochberg procedure) to control the false discovery rate.

In this case comparative analysis was done for two experimental conditions : human serum and BHI.
DESeq2 starts by estimating size factors, which normalize for sequencing depth across samples, and then it calculates dispersion values, which measure how much a gene's expression varies across samples.

As the [script](https://github.com/silvijas/GenomeAnalysis/blob/main/code/12_DESeq.r) is long I will explain few of the important steps/lines and discus heatmap of the most significantly expressed genes.

A function is called on the dataset to perform normalization, dispersion estimation, and hypothesis testing regarding differential expression between conditions. This function adjusts for library size differences and tests for differential expression
       dds <- DESeq(ddsHTSeq)

When it comes to a filtering results in order to identify significantly differentially expressed genes I have used the same criteria from the paper adjusted p-valu < 0.001 and a log2 fold change in expression of >2 or <0.5 between cultures grown in BHI versus heat-inactivated serum). In the paper they reported 860 significant genes, and I have found 759.

       sig001 <- subset(res, padj < 0.001 & (abs(log2FoldChange) > 2 | abs(log2FoldChange) < 0.5))

Heat map of significantly expression levels for top 15 over expressed and top 15 under expressed genes.
From the heat map we can clearly see that there is a difference in the expression level between the most significant genes.

![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/01be4c18-e9a5-49a5-af9f-43b8ead4a6c6)

Gene cluster with a role in purine biosynthesis (found in the paper, Fig. 2b) is also found.

File [12_Differential_expression_sign30genes.csv](https://github.com/silvijas/GenomeAnalysis/blob/main/results/12_DESeq/12_Differential_expression_sign30genes.csv) contains annotations from Prokka for the most significant differentially expressed genes with additional column that states if the gene is found to be up or down regulated.


### Identify essential genes for growth in human serum based on the Tn-Seq data analysis.

Step 13 & 14: Mapping of the TnSeq reads

Identical steps from the step 10, mapping Tn-seq data on the reference genome in order to obtain read counts.

Step 15: Tn-Seq

Transposon sequencing is a high-throughput technique used to study genome-wide gene function and to identify essential genes in microbial genomes. The method involves the random insertion of a transposon into the DNA of a microbial population, creating a library of mutants with transposons inserted at different genomic locations. After subjecting these mutants to specific conditions or stresses, next-generation sequencing is used to determine the location and frequency of each transposon insertion. The abundance of insertions in specific genes or regions provides insights into which genes are essential for survival or contribute to specific phenotypes under the tested conditions, thus highlighting their functional importance.



Transposon sequencing (Tn-Seq) data is used to determine genes essential genes for growth in human serum. Fitness is a measure of how essential is a gene for a growth in a given environment (in this case human serum).

If insertion happens to the final 10% of a gene it is unlikely that it will inactivate gene function. Hence, modification was done on the length of the genes, they are shorted for 10% from the end.
    awk '{$5=$5-int(($5-$4+1)*0.1); print $0}' spades_prokka_noSeq.gff > spades_prokka_noSeq_90perc.gff

In the the paper they decided to compare heat-inactivated serum to BHI due to their findings that only minor differences were seen between significant genes in heat-activated and heat-inactivted human serum. In-vitro experiments are more reproducible in heat-inactivated serum.

Normalization was performed in two steps : 
1. by gene length (to compensate for the fact that short genes will have less reads mapped to them)
2. by total number of reads per sample (to compensate for non-equal amount of sampling) 
Bu multiplying by a milion we obtained the Score RPKM = (number of reads mapped to a gene × 10^6) / (total mapped input reads in the sample x gene length in kbp).

Average RPKM score was calculated per condition and used for statistical t-test and calculating fitness.
P-value was then adjusted with FDR correction.
Significant genes were initially obtained by filtering by p-values lower than 0.05. Prokka annotations were used to find the if significant genes were annotated.

In this analysis 13 genes were found to be significant. Among them rpoN1, manZ_2 were also found by the researchers. EggNOG mapper was used in an attempt to annotate more genes that were found to be significantly important. But there was no difference in the results.   

If a gene has negative fitness, this generally means that the disruption of this gene has led to a decrease in growth or survival rate compared to the control. The gene may be important for optimal growth or survival in the tested condition.

In total, six genes were found to have negative fitness. Gene with a locus tag HDIIENPN_02795 has the highest negative fitness and the lowest p-values but neither Prokka nor EggNOG had annotated this gene. One of the further attempts to find annotation can be blasting this gene.

[ResultsFolder](https://github.com/silvijas/GenomeAnalysis/tree/main/results/15_Tn_sign_genes) contains three files. 
1. Analysis was done on the whole gene length and Pokka annotation
2. Analysis was done on the first 90% gene length and Pokka annotation
3. Analysis was done on the first 90% gene length and Pokka annotation + EggNOG


## Additional steps

Both genome assembly were additionally evaluated with tool BUSCO.

Step 16: [https://busco.ezlab.org/busco_userguide.html#command-line-options](Busco)

Benchmarking Universal Single-Copy Orthologs is a tool that assess the quality of genome assemblies, annotated genes and transcriptomes by measuring the completeness of these sequences based on expected gene content. 

BUSCO evaluates dataset against a set of highly conserved orthologous genes that are expected to be found in nearly all organisms of a particular lineage. 

`source $AUGUSTUS_CONFIG_COPY`  Configuration of augustus gene predictor.

`S_ASS=~/GenomeAnalysis/analysis/04_Spades/contigs.fasta`
`P_ASS=~/GenomeAnalysis/analysis/06_Pilon/pilon.fasta`

`busco -i $S_ASS -o busco_spades -l $BUSCO_LINEAGE_SETS/bacteria -m genome -c 8 -f`
`busco -i $P_ASS -o busco_pilon  -l $BUSCO_LINEAGE_SETS/bacteria -m genome -c 8 -f`

Arguments : 
- `-i` Defines the input file, in this case _.fasta_ file of assembled genome.
- `-o` Short name of analysis that will be used for labelling output folders and files.
- `-l` Name of the BUSCO lineage dataset.
- `-m` Mode of assessment.
- `-c` Number of threads.
- `-f` Force option that will overwrite files if they already exist.

Busco produced several output directories and files. Amongst them most interesting are log files and reports.

High percentage of "Complete" indicates a more complete and accurate assembly.
Lower percentage of "Fragmented" or high numbers of "Missing" might indicate problems with the assembly.

Results of BUSCO for Pilon and Spades, respectively.
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/450ef8ce-daaa-4cb3-a392-08e268026ace)
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/4164ab8a-6304-451d-8dbd-a2439b027d07)

Both assemblies have really good metrics.

 
### Plasmid identification

Plasmids are extrachromosomal DNA molecules that can replicate independently of the bacterial chromosome because they have their own replicons. They are used as vectors in genetic engineering because of their ability to carry and express genes. 
Plasmids are well-known vectors for antibiotic resistance genes. 

Step 18 : [Plasmid Finder 2.1](https://cge.food.dtu.dk/services/PlasmidFinder/)

PlasmidFinder is a bioinformatics tool designed to identify plasmids in bacterial genomes based on known plasmid sequences. It works by comparing DNA sequence data against a comprehensive database of plasmid replicon sequences to detect the presence of plasmids. By identifying specific plasmid types, PlasmidFinder assists in tracking the spread of antibiotic resistance genes and other plasmid-borne traits that are critical for bacterial survival and virulence.

PlasmidFinder arguments : 
- `Gram Positive` specifies that the analysis is targeted at identifying plasmid sequences in Gram-positive bacteria. 
- `95% threshold for minimum % identity`  dictates that only sequences that match known plasmid sequences with at least 95% sequence identity will be considered as positive hits. This high threshold ensures that the identified plasmids are very similar to known sequences, reducing the likelihood of false positives and ensuring reliability in the identification process.
- `60% minimum % coverage`  requires that at least 60% of the plasmid sequence from the database must be covered by the sequence in the sample for a match to be confirmed. This coverage threshold helps ensure that the identified plasmid is not just a small fragment but a substantial portion of the plasmid, increasing confidence in its presence and relevance in the bacterial genome.

Based on the [results](https://github.com/silvijas/GenomeAnalysis/blob/main/results/18_Plasmid_identification/PlasmidFinder_gramPositive.tsv) contigs 3, 5, 7, 9 and 10 contain plasmids.

### Antibiotic resistance

Step 19 : [ABRicate](https://github.com/tseemann/abricate)

Abricate is a tool used to screen DNA sequences against multiple databases of known resistance genes or other gene markers. It functions by comparing nucleotide sequences in a given assembly against curated databases, using nucleotide sequence alignment tools like BLAST or minimap2. It reports matches based on percentage identity and coverage, providing insights into potential resistance genes present in the sample. 

      ODir=~/GenomeAnalysis/analysis/19_Antibiotic_resistance
      ASMB=~/GenomeAnalysis/analysis/04_Spades/contigs.fasta
      abricate --db ncbi $ASMB > "${ODir}/abricate_output.tsv"

From the identified sequences contig 4 was not identified as plasmid in the plasmid identification. Blast was performed to try to identify it is chromosome or plasmid.

      blastn -db nt -query "${ODir}/contig_04.fasta" > "${ODir}/contig_04_blast.out"

Arguments :
- `--db ncbi` Specifies which database to use for the comparison, in this case, the NCBI database, which includes a comprehensive collection of known antibiotic resistance genes.
- `$ASMB` Represents the variable holding the path to the assembly file(s) that will be analyzed.

### SNP

SNP analysis, or single nucleotide polymorphism analysis, is conducted to identify genetic variations among individuals that involve changes to a single nucleotide. This type of analysis is crucial for understanding genetic diversity within populations, which can influence traits, disease susceptibility, and drug responses.
In evolutionary biology and conservation genetics, SNP analysis provides insights into evolutionary relationships, population structure, and adaptive traits, aiding in the management and conservation of species

Step 20 : Quality control
We were given data from additional 5 species to perform SNP analysis.
Step 21 : 

PICARD toolkit is used to identify and mark duplicate reads in the sorted BAM files. The duplicates are marked but not removed, which is useful for downstream analysis that may need to assess duplicate impact. The metrics or statistics about the duplicates are saved in txt files.

        `java -jar $PICARD MarkDuplicates I=${prefix}_sort.bam O=${prefix}_sort_dupl.bam M=${prefix}_dupl_metrics.txt REMOVE_DUPLICATES=false`

Files are indexed for faster execution of down stream analysis.

        `samtools index ${prefix}_sort_dupl.bam -o  ${prefix}_sort_dupl.bai`

Variant calling using bcftools, our assembly is used as a reference genome.

       ` bcftools mpileup -Ou -f $REF ${prefix}_sort_dupl.bam | bcftools call -mv -Ov -o ${prefix}_variants.vcf`

Variant files were filtered based on a couple of criteria:
- `QUAL<30 ` quality score less than 30
- `DP<10` depth less than 10
- `MQ<30` mapping quality less than 30
If one of these conditions is true the variant will be labeled as low quality.

`bcftools filter -s LOWQUAL -e 'QUAL<30 || DP<10 || MQ<30' -m '+' -O v -o ${prefix}_variants_filtered.vcf ${prefix}_variants.vcf`


The last step was to calculate number of SNPs per sample.

 `count=$(awk ' == "PASS"' ${prefix}_variants_filtered.vcf | wc -l)`
        `echo -e "$id\t$count" >> "$OFile"`

Results that we see in the picture below biologically make sense as two samples are close relatives and another is a very distant species.
![image](https://github.com/silvijas/GenomeAnalysis/assets/44141221/86f5dc24-4409-4b37-8fdb-f36740b074d1)


## Some more

Step 17 : Mapping RNA reads

In the beginning of the working on differential expression analysis results showed a bit more than 2000 differentially expressed gene. As this result was unexpected due to the fact that there is a bit more than 30000 genes in total. Analysis of the .bam files was done to inspect if something maybe went wrong. 

Step 22 : [EggNOG](http://eggnog-mapper.embl.de/)
EggNOG annotates sequences based on the evolutionary orthology annotations provided by the EggNOG database. It maps sequences to EggNOG orthologous groups using a fast sequence similarity search and then transfers functional information from the closest matching sequences in the database. This includes annotations like gene names, protein functions, and pathway information, utilizing precomputed orthologous groups to streamline the process.

Additional annotation was done for the genes that have been found to be significant.

     ODir=~/GenomeAnalysis/analysis/22_EggNOG
     ANN=~/GenomeAnalysis/analysis/09_Prokka/spades_prokka_noSeq.gff
     F=~/GenomeAnalysis/code/sign_genes.fasta

     emapper.py -i $F --output_dir $ODir --output eggnog -m diamond --cpu 8 --decorate_gff $ANN --override

Primary difference between EggNOG-mapper and Prokka lies in their annotation sources and methodologies. While Prokka focuses on local alignment searches against a suite of custom databases to provide annotations primarily for bacterial and archaeal genomes, EggNOG-mapper uses a broader evolutionary approach, leveraging a vast database of orthologous groups covering many life forms for functional prediction.
