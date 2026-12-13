# Metagenomic Workflow Reproduction: Prophage Detection and Host Assignment

## 1. Project Overview

This repository documents a reproduction of the computational workflow described in the research paper [“Long-read metagenomics reveals phage dynamics in the human gut microbiome”](https://www.nature.com/articles/s41586-025-09786-2) upto **'Prophages in long-read assemblies'.**

The project aims to establish and document a reproducible metagenomic analysis workflow, beginning with sequencing-read quality control and preprocessing and progressing towards microbial assembly, viral and prophage detection, and host assignment.

The initial analysis uses a pilot dataset (D02_T2_sample) containing paired-end short-read sequencing data and a corresponding long-read dataset. The pilot approach allows the workflow, software requirements, intermediate outputs, and potential computational issues to be assessed before extending the analysis to additional samples.

The implementation is being developed with reference to the published study, the relevant github workflow resources, and the project requirements. The workflow is executed through individual Bash scripts in a Linux environment using Windows Subsystem for Linux (WSL).

## 2. Pilot Dataset

The workflow is being performed initially using only the (D02_pilot_sample) raw dataset. Three sequencing FASTQ files were downloaded from the [European Nucleotide Archive (ENA)](https://www.ebi.ac.uk/ena/browser/home), study accession PRJEB88320. These include two paired-end short-read files (R1 and R2) and one corresponding long-read file.

| Data type     |  Run accession    |   File                 | Read_count   | Base_count |
|---------------|-------------------|------------------------|--------------|------------|
| Short-read R1 | ERR14836067       | ERR14836067_1.fastq.gz |  17288597    |  2.5 Gbp   |
| Short-read R2 | ERR14836067       | ERR14836067_2.fastq.gz |  17288597    |  2.5 Gbp   |
| Long read     | ERR14838507       | ERR14838507.fastq.gz   |  7294984     |  32.23 Gb  |

All three downloaded files passed the gzip integrity check. Because of their large size, The raw FASTQ files have not been uploaded to GitHub. 

## 3(a). Quality control and preprocessing for short reads

The initial preprocessing phase focuses on sequencing quality control and read preprocessing, following the general workflow described in the paper, include initial quality assessment, duplicate removal, adapter and quality trimming, and human-read removal. This phase prepares the short-read data for subsequent metagenomic assembly and viral/prophage detection.

### i. Initial Quality Control 

FastQC was used to assess the quality of the raw paired-end short-read data before further processing.

**Input**

ERR14836067_1.fastq.gz (R1)

ERR14836067_2.fastq.gz (R2)

**Tool:** FastQC v0.12.1

**Output**

[qc/raw_fastqc/ERR14836067_1_fastqc.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/raw_fastqc/ERR14836067_1_fastqc.html)

[qc/raw_fastqc/ERR14836067_2_fastqc.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/raw_fastqc/ERR14836067_2_fastqc.html)

### ii. Deduplication 

Following the initial quality assessment, SuperDeduper was used to identify and remove duplicate paired-end fragments.

**Input**

Paired-end short reads from run ERR14836067_1.fastq.gz (R1) and ERR14836067_2.fastq.gz (R2)

**Tool:** SuperDeduper (v1.3.3)

**Output**

cleaned_reads/deduplicated/ERR14836067_dedup_R1.fastq.gz

cleaned_reads/deduplicated/ERR14836067_dedup_R2.fastq.gz

**Results**

|    Metric                           |        Count          |
|------------------------------------ |-----------------------|
| Input paired-end fragments          | 17,288,597            |
| Output paired-end fragments         | 17,288,597            |
| Duplicate fragments detected        |     0                 |
| Ignored fragments                   |     0                 |
| R1 output reads                     |  17,288,597           |
| R2 output reads                     |  17,288,597           |
| Total output reads across R1 and R2 | 34,577,194            |

No duplicate fragments were detected. The output files were verified to contain 17,288,597 reads each.

[Deduplication statistics](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/cleaned_reads/deduplicated/stats.log)

### iii. Adapter and Quality Trimming 

Trimming was configured to remove adapter sequences and low-quality bases from the paired-end reads.

**Input**

The input files were paired-end, deduplicated FASTQ files generated during the previous deduplication step.

Read 1 (R1): cleaned_reads/deduplicated/ERR14836067_dedup_R1.fastq.gz

Read 2 (R2): cleaned_reads/deduplicated/ERR14836067_dedup_R2.fastq.gz

**Tool:** Trim Galore v0.6.7

**Output**

Trimmed paired-end FASTQ files in [cleaned_reads/trimmed/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/cleaned_reads/trimmed)

| Output file                           | Result after trimming    |
| --------------------------------------|--------------------------|
|ERR14836067_dedup_R1_val_1.fq.gz       |17,232,868 paired R1 reads|
|ERR14836067_dedup_R2_val_2.fq.gz       |17,232,868 paired R2 reads|
|ERR14836067_dedup_R1_unpaired_1.fq.gz  |41,567 unpaired R1 reads  |
|ERR14836067_dedup_R2_unpaired_2.fq.gz  |28,578 unpaired R2 reads  |

Of 17,288,597 input read pairs, 17,232,868 pairs (99.68%) were retained after adapter and quality trimming (Q30) and the 60 bp minimum paired-read length filter. Eligible reads were saved separately as unpaired reads when their mate did not meet the paired-end length requirement. The unpaired reads had a minimum length of 35 bp.

[FastQC reports: qc/trimmed_fastqc/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/qc/trimmed_fastqc)

[Multiqc report after trimming](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/multiqc_report/multiqc_report.html)

### iv. Human-Read Removal

- The human reference genome was downloaded to identify and remove human-derived reads from the metagenomic sequencing data. The hg38 (GRCh38) reference genome was used for host-read removal.

**Reference source:** UCSC Genome Browse

Downloaded file: references/hg38/hg38.fa.gz

- The reference genome was downloaded in compressed .gz format.It was decompressed to obtain the plain FASTA file required for reference indexing and alignment with BWA.

**Input:** references/hg38/hg38.fa.gz

**Output:** references/hg38/hg38.fa

- After decompression, the hg38.fa file had a reported size of approximately 3.1 GB. The FASTA file contains the human genome nucleotide sequences used as the reference during read alignment.

- The reference genome file references/hg38/hg38.fa was used as the input file to perform indexing using BWA v0.7.17-r1188.

**Input File:** references/hg38/hg38.fa

**Output Files:**

- [hg38.fa.amb](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/references/hg38/hg38.fa.amb)
- [hg38.fa.ann](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/references/hg38/hg38.fa.ann)
- hg38.fa.bwt
- hg38.fa.pac
- hg38.fa.sa
  
The indexing process was completed successfully, and all five output index files were generated.

- The R1 and R2 unpaired reads were combined into a single FASTQ file so that reads originating from either input could be processed together in one BWA alignment step against the human reference genome.

**Input files:**

[cleaned_reads/trimmed/ERR14836067_dedup_R1_unpaired_1.fq.gz](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/cleaned_reads/trimmed/ERR14836067_dedup_R1_unpaired_1.fq.gz)
  
[cleaned_reads/trimmed/ERR14836067_dedup_R2_unpaired_2.fq.gz](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/cleaned_reads/trimmed/ERR14836067_dedup_R2_unpaired_2.fq.gz)
  
**Combined output:**

[cleaned_reads/trimmed/ERR14836067_unpaired_combined.fq.gz](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/cleaned_reads/trimmed/ERR14836067_unpaired_combined.fq.gz)

The combined file contained 70,145 reads, matching the sum of the two input files.

**Tools**

**BWA v0.7.17-r1188** and **SAMtools v1.16.1** were used to align paired and unpaired reads against hg38 and extract unmapped reads.

**Input files:**

cleaned_reads/trimmed/ERR14836067_dedup_R1_val_1.fq.gz
  
cleaned_reads/trimmed/ERR14836067_dedup_R2_val_2.fq.gz
  
cleaned_reads/trimmed/ERR14836067_unpaired_combined.fq.gz
  
**Reference:** references/hg38/hg38.fa

- BWA v0.7.17-r1188, using 2 threads was used to align the reads against the hg38 reference genome. SAMtools v1.16.1, using 1 additional thread was used to process alignment records and extract unmapped reads into FASTQ files.

- Paired-end reads and originally unpaired reads were processed in separate alignment steps. Retained singleton/orphan reads were tracked, and the retained orphan outputs were combined into a final orphan file.

**Output files**

[results/host_removal](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/host_removal)

**Alignment logs:**

[results/host_removal/ERR14836067_paired_bwa.log](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/host_removal/ERR14836067_paired_bwa.log)
  
[results/host_removal/ERR14836067_unpaired_bwa.log](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/host_removal/ERR14836067_unpaired_bwa.log)

### Read-Count Summary and Validation

The human-removal script reported the following counts:

| Metric                        | Read records     |
|-------------------------------|------------------|
|Input paired R1                | 17,232,868       |
|Input paired R2                | 17,232,868       |
|Input unpaired                 | 70,145           |
|Total input records            | 34,535,881       |
|Mapped primary records reported|    0             |
|Retained records reported      | 34,535,881       |

The script reported zero mapped primary records. This result must be verified before concluding that human-derived reads were successfully removed.

### v. Quality Control After Host Removal

FastQC was run on the retained reads to assess their quality after host removal.

**FastQC input files:**

- results/host_removal/ERR14836067_cleaned_1.fastq.gz
- results/host_removal/ERR14836067_cleaned_2.fastq.gz
- results/host_removal/ERR14836067_cleaned_orphans.fastq.gz

**Output:** [qc/cleaned_fastqc/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/qc/cleaned_fastqc)

MultiQC was used to consolidate FastQC reports from the raw, trimmed, and post-host-removal stages.

**MultiQC report:** [qc/multiqc_post_host_removal/multiqc_report.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/multiqc_post_host_removal/multiqc_report.html)

## 3(b) Quality control and preprocessing for long reads

The initial preprocessing phase focuses on sequencing quality control and read preprocessing, following the general workflow described in the paper, include raw quality control, filtering, human-read removal and post qc. This phase prepares the long-read data for subsequent metagenomic assembly and viral/prophage detection.

### i. Raw Long-Read Quality Control (NanoPlot) 

Raw Nanopore long-read sequencing data was subjected to initial quality control (QC) using NanoPlot to assess read quality, read-length distribution, and sequencing statistics before downstream processing.

**Input file**

/mnt/d/Metagenomics/ERR14838507.fastq.gz

The input file was a compressed FASTQ file containing raw, unprocessed Nanopore long reads.

**Tool:** NanoPlot v1.41.6

**Output**

qc/14_long_reads_raw_NanoPlot-report.html

### ii. Quality Filtering and Post-Filtering QC

Raw Nanopore long-read sequencing data was quality-filtered using Fastplong to remove short and low-quality reads.

**Input file**

/mnt/d/Metagenomics/ERR14838507.fastq.gz

The original compressed FASTQ file containing raw Nanopore sequencing reads was used as input for quality filtering.

**Tool:** Fastplong v0.3.0

**Filtering Parameters**

- Minimum read length: 500 bp

- Quality threshold: Q10

- Adapter trimming was disabled to preserve the original read sequences.

**Output File**

cleaned_reads/filtered_long_reads_fastplong/ERR14838507.qc.fq.gz

**Post-filtering NanoPlot QC**

qc/16_long_reads_filtered_NanoPlot-report.html

**Read-Count Summary**

| Metric                        | Before Filtering   | After Filtering |
|-------------------------------|--------------------|-----------------|
|Total reads                    | 7,294,984          | 6,309,145       |
|Total bases (Gb)               | 32.23              | 31.89           |
|Q20 bases (%)                  | 86.96%             | 86.96%          |
|Q30 bases (%)                  | 69.81%	           | 69.80%          |

- Approximately 13.51% (985,839) of reads were removed, accounting for only 1.06% (0.34) of the total bases. This indicates that most removed reads were relatively short.

### iii. Host (Human) Removal from ONT Long Reads

To identify and remove potential human host-derived sequences from quality-filtered (ONT) long reads by aligning sequencing reads against the human reference genome (hg38) and extracting unmapped reads for downstream metagenomic analysis.

**Tools**

- Minimap2 (v2.26-r1175)

- Samtools (v1.16.1)

**Input files**

- Quality-filtered ONT reads: ERR14838507.qc.fq.gz

- Human reference genome: hg38.fa

Quality-filtered ONT long reads were aligned against the human reference genome (hg38) using Minimap2 with the *map-ont preset*. The resulting SAM file was processed using Samtools to identify and extract unmapped reads. The extracted FASTQ file was subsequently validated, and alignment statistics, a summary report, and execution logs were generated.

**Output files**

reads_ERR14838507.fastq.gz

This file contains the extracted unmapped reads intended for downstream metagenomic analysis.

| Metric                        | Count            |
|-------------------------------|------------------|
|Total input reads              |   6,309,145      |
|Mapped reads                   |      0           |
|Unmapped reads                 |   6,309,145      |
|Extracted reads                |   6,309,145      |
|FASTQ validation               |    PASSED        |

**Intermediate Outputs**

- 18_ERR14838507_host_removal_fastq_extraction_summary.txt – Extraction summary report

- FASTQ extraction was successful; however, zero reads mapped to hg38, requiring further verification of host removal.

### iv. Host mapping cross validation (ONT Long Reads)

To validate the Minimap2 alignment workflow - A positive control was performed by generating 50 synthetic human reads (5,000 bp each) from hg38 and aligning them using Minimap2 *(map-ont)*. Samtools was used to calculate mapping statistics to validate the alignment workflow and investigate the zero-mapping result observed during host removal.

**Input file**

- Human reference genome: references/hg38/hg38.fa
  
- Reference index: hg38.fa.fai

**Output file**

**Result summary**

| Metric                        |    Result         |
|-------------------------------|-------------------|
|Synthetic reads                |     50            |
|Read length                    |    5,000 bp       |
|Total SAM records              |     55            |
|Mapped records                 |     55            |
|Unmapped records               |     0             |
|Mapping percentage             |    100%           |

**Conclusion** Minimap2 successfully aligned the synthetic human reads to hg38, confirming that the reference and alignment workflow can detect human sequences.

- Post-host-removal ONT reads were subjected to quality control using NanoPlot v1.41.6 to assess read quality and length distribution.
  
Output 

## 4. Metagenomic Assembly for short reads and longs reads 

Metagenomic assembly is the process of combining sequencing reads to reconstruct longer DNA sequences called contigs. It can be performed using both **short-read** and **long-read** sequencing data separately with their respective tools. We perform assembly to reconstruct genomic fragments from microbial communities, making it easier to identify microorganisms, enabling the detection and characterization of prophages and other viral sequences within microbial communities. It also helps identify potential microbial hosts of these viruses and supports the study of virus–host relationships.

### i. Short-Read Metagenomic Assembly Using MEGAHIT

Paired-end short-read metagenomic assembly was performed using MEGAHIT to reconstruct longer DNA sequences (contigs) from overlapping sequencing reads. MEGAHIT uses iterative k-mer-based graph construction to generate contigs. The default `--min-contig-len` parameter was set to 200 bp, excluding contigs shorter than 200 bp from the final assembly.

**Tool** MEGAHIT v1.2.9 

**Input files**

- R1: ERR14836067_cleaned_1.fastq.gz
  
- R2: ERR14836067_cleaned_2.fastq.gz

**Output file**

- ERR14836067.contigs.fa – Final assembled contigs in FASTA format.

**Assembly results**

- Total contigs: 162,625
- Total assembly length: 295.93 Mb
- N50: 7,010 bp
- Minimum contig length: 200 bp
- Maximum contig length: 459,259 bp
- Average contig length: 1,819 bp

### ii. Quality Assessment of Short-Read Assembly Using QUAST

- The quality of the MEGAHIT-assembled contigs was assessed using QUAST **(Quality Assessment Tool for Genome Assemblies)**. QUAST evaluates assembly statistics, including contig length, N50, L50, and total assembly length, to assess the overall assembly quality.

**Tool:** QUAST v5.2.0 

**Input file:**

ERR14836067.contigs.fa

**Output files:**

link[assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/QUAST_Short_Read_Full/]

QUAST applied its default minimum contig length threshold of 500 bp for statistical calculations. Contigs shorter than 500 bp were excluded from the reported statistics. These shorter contigs remained present in the original MEGAHIT assembly FASTA file and were not deleted or modified.

**Assembly assessment results**

- Total assembly length	 - 272,961,575 bp (272.96 Mb)
- N50	- 9,239 bp
- L50 -	4,718
- auN -	32,370.4 bp
- GC content - Undefined
- Ns per 100 kbp - 0

## ONT Read Subsampling and FASTQ Extraction

Since Host-filtered ONT reads from sample ERR14838507 has large amount of long reads (7.19 GB) were randomly subsampled to approximately 2 Gb with a fixed random seed (42) to check the outputs of following steps on a small scale. A total of **395,514 reads (1,999,999,560 bp approximately 2 GB)** were selected. The selected reads were extracted from the original ONT FASTQ file using **seqtk**. The resulting compressed FASTQ file contained 395,514 reads, totaling approximately 2 Gb.

Input files:
- Read metadata: read_qual_ERR14838507.tsv
- Source FASTQ: reads_ERR14838507.fastq.gz (host-filtered ONT reads).

Output files:

- reads_ERR14838507_subsampled.fastq.gz – Extracted 2 GB ONT reads.
- extraction_summary.txt – Extraction statistics and validation results.

## Metagenomic Assembly Using MetaFlye

The verified 2 Gb ONT dataset was assembled using **Flye v2.9.2-b1786** in metagenomic mode with high-quality nanopore read settings (--nano-hq), and an estimated genome size of 200 Mb.

Input files:

- reads_ERR14838507_subsampled.fastq.gz
- verification_summary.txt

Parameter:

- Assembler:	Flye v2.9.2-b1786
  
- Assembly mode	ONT high-quality (--nano-hq)
  
- Metagenomic mode	--meta

**Output files:**

assemblies/subsampled_2GB_metaflye/

**MetaFlye Assembly Results**

| Assembly Metric               |    Result                    |
|-------------------------------|------------------------------|
|Input Data                     |  2 Gb ONT reads              |
|Number of reads                |    3,054                     |
|Total Assembly Length          | 160,654,155 bp (160.65 Mb)   |
|N50                            | 128,500 bp (128.5 kb)        |
|Largest Fragment               | 3,015,709 bp (3.02 Mb)       |
|Mean Coverage                  |       11×                    |

- MetaFlye successfully generated a 160.65 Mb metagenomic assembly from the **2 Gb ONT read dataset, with an N50 of 128.5 kb.**

- The 2 Gb subsampled ONT FASTQ file was assessed using **NanoPlot v1.41.6** to evaluate read length and quality distributions.

**Input:** results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz

**Output:** qc/40_long_reads_subsampled_2GB_20261126_184507/NanoPlot-report.html

### Quality Assessment of long-Read Assembly Using QUAST

- The MetaFlye assembly was evaluated using QUAST for a comprehensive assessment of assembly quality and statistics.

Input: assemblies/subsampled_2GB_metaflye/assembly.fasta

Output: assemblies/subsampled_2GB_metaflye/QUAST_Long_Read_2GB_Full/report-html

## Stage 5: Metagenomic Binning and MAG Quality Assessment

Metagenomic binning and genome quality assessment were performed independently on short-read and long-read assemblies using the same overall workflow. The procedure included read mapping, contig-depth calculation, independent binning, bin consolidation using DAS Tool, MAG quality assessment using CheckM, and taxonomic classification using GTDB-Tk.

**i. Read Mapping and Contig Depth Calculation**

Short-read and long-read datasets were mapped against their respective metagenomic assemblies using BWA-MEM v0.7.17 for short reads and Minimap2 -v2.26 (map-ont preset) for long reads. The resulting alignments were sorted and indexed using Samtools v1.16.1.

Contig coverage information was calculated using jgi_summarize_bam_contig_depths v2.15, with a minimum contig length of 1,000 bp, minimum depth of 1, and minimum read identity of 50%.

**Input files:**

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa (short reads)
- results/host_removal/ERR14836067_cleaned_1.fastq.gz
- results/host_removal/ERR14836067_cleaned_2.fastq.gz
- assemblies/subsampled_2GB_metaflye/assembly.fasta (long reads)
- results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz

**Output directories:**

- assembly_mapping/short_read/
- assembly_mapping/long_read/

| Parameter                          | Short reads        | Long reads        |
|------------------------------------|--------------------|-------------------|
|Reads processed / alignment records | 34,520,765         | 551,413           |
|Well-mapped reads reported          | 33,552,381         | 442,196           |
|Mapping approach                    | BWA-MEM            | Minimap2 (map-ont)|

The short-read and long-read mapping and depth-calculation steps were completed successfully. Paired-contig information was not generated for long reads because the ONT dataset consisted of single-end reads.

**ii. Metagenomic Binning**

Metagenomic binning was performed independently using three binning tools: **MetaBAT2 v2.15, MaxBin2 v2.2.7, and CONCOCT v1.1.0.** The respective assemblies and contig coverage information were used to group contigs into genome bins.

**Input files:**

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa
- assembly_mapping/short_read/ERR14836067.bam
- assembly_mapping/short_read/ERR14836067.fa.depth.txt (short reads)
- assemblies/subsampled_2GB_metaflye/assembly.fasta
- assembly_mapping/long_read/ERR14838507_lr.bam
- assembly_mapping/long_read/ERR14838507.fa.depth.txt (long reads)

**Output directories:**

-binning/short_read/metabat/maxbin/concoct/
-binning/long_read/metabat/maxbin/concoct/

**Results:**

| Binning tool                | Version            | Short-read bin  | Long-read bin |
|-----------------------------|--------------------|-----------------|---------------|
|MetaBAT2                     | 2.15               |    108          |   98          |
|MaxBin2                      | 2.2.7              |    77           |   28          |
|CONCOCT                      | 1.1.0              |    129          |   76          |
|Total                        |                    |    314          |   202         |

These three independent bin sets were retained for subsequent consolidation.

**iii. DAS Tool Input Preparation and Contig-to-Bin Mapping**

The bin FASTA files generated by the three binning tools were organized into separate input directories using symbolic links. Contig-to-bin mapping TSV files were subsequently generated using the DAS Tool helper script Fasta_to_Contig2Bin.sh.

Input files:

- binning/short_read/metabat/
- binning/short_read/maxbin/
- binning/short_read/concoct/ (for short-reads)
- binning/long_read/metabat/
- binning/long_read/maxbin/
- binning/long_read/concoct/concoct_bins/ (for long-reads)

**Output files**

- bins/short_read/metabat.tsv
- bins/short_read/maxbin.tsv
- bins/short_read/concoct.tsv
- bins/long_read/metabat.tsv
- bins/long_read/maxbin.tsv
- bins/long_read/concoct.tsv

**Results:**

| Binning tool                |Short-read mappings |Long-read mappings|
|-----------------------------|--------------------|------------------|
|MetaBAT2                     | 11,787             | 2,106            |
|MaxBin2                      | 39,079             | 2,057            |
|CONCOCT                      | 45,408             | 3,021            |
|Total                        | 96,274             | 7,184            |

All contig-to-bin mapping files were generated and validated successfully.

**iv. Bin Consolidation Using DAS Tool**

The independent binning results were consolidated using DAS Tool v1.1.6 to select non-redundant genome bins. The respective assemblies and validated contig-to-bin mapping files were supplied as inputs. DIAMOND v2.1.10 and Prodigal v2.6.3 were used as supporting tools for genome scoring and gene prediction.

**Input files**

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa
- bins/short_read/metabat.tsv
- bins/short_read/maxbin.tsv
- bins/short_read/concoct.tsv (short_reads)
- assemblies/subsampled_2GB_metaflye/assembly.fasta
- bins/long_read/metabat.tsv
- bins/long_read/maxbin.tsv
- bins/long_read/concoct.tsv (long_reads)
  
**Output directory:**

- binning/short_read/dastool/
- binning/long_read/dastool/

**Results:**

| Parameter                                        |Short reads |Long reads|
|--------------------------------------------------|------------|----------|
|Consolidated MAGs prepared for quality assessment | 47         | 39       |

The consolidated MAG FASTA files were retained for downstream quality assessment, excluding the unbinned sequence file (unbinned.fa).

**v. MAG Quality Assessment Using CheckM**

The quality of the consolidated MAGs was evaluated using CheckM v1.2.2 for short reads and the CheckM lineage-specific assessment workflow for long reads. Genome completeness and contamination were estimated using lineage-specific single-copy marker genes.

Dedicated input directories were prepared using symbolic links to the consolidated MAG FASTA files. The original DAS Tool outputs were preserved.

**Input directories:**

- binning/short_read/checkm_input/
- binning/long_read/checkm_input/

**Output directories:**

- binning/short_read/checkm_reduced/
- binning/long_read/CheckM lineage

**Results:**

| MAG quality category        |Short reads         |Long reads        |
|-----------------------------|--------------------|------------------|
|High-quality-like (HQ-like)  | 26 (55.3%)         | 14 (35.9%)       |
|Medium-quality (MQ)          | 10 (21.3%)         | 18 (46.2%)       |
|Low-quality (LQ)             | 11 (23.4%)         | 7 (17.9%)        |
|Total MAGs                   | 47 (100%)          | 39 (100%)        |

**Quality assessment criteria:**

- HQ-like: Completeness >90% and contamination <5%.
- MQ: Completeness ≥50% and contamination ≤10%, excluding HQ-like MAGs.
- LQ: MAGs not meeting the above criteria.

*Note: HQ-like represents a CheckM-based classification and does not automatically establish formal MIMAG high-quality status.*

**vi. Taxonomic Classification of MAGs Using GTDB-Tk**

Taxonomic classification of short-read and long-read Metagenome-Assembled Genomes (MAGs) was performed using GTDB-Tk v2.3.2 with the Genome Taxonomy Database (GTDB) reference release r214. Classification was conducted using the classify_wf workflow.

GTDB-Tk uses average nucleotide identity (ANI) screening and phylogenetic placement based on conserved marker genes to assign taxonomic classifications. The resulting classifications were summarized at the domain, phylum, class, order, family, genus, and species levels.

**Input files:**

- Quality-assessed short-read MAGs (47 MAGs).
- Quality-assessed long-read MAGs (39 MAGs).

**Output files**

**A. Short-Read MAGs**

GTDB-Tk successfully classified all 47 short-read MAGs, with all MAGs assigned to the domain Bacteria.

| Phylum                        | Number of MAGs     | Percentage      |
|-------------------------------|--------------------|-----------------|
| Bacillota_A                   |  32                | 68.09%          |
| Bacteroidota                  |  6                 | 12.77%          |
| Bacillota                     |  3                 | 6.38%           |
| Pseudomonadota                |  2                 | 4.26%           |
| Actinomycetota                |  2                 | 4.26%           |
| Bacillota_C                   |  2                 | 4.26%           |
| Total                         |  47                | 100%            |

All 47 MAGs received taxonomic classifications, with no unclassified MAGs reported.

**B. Long-Read MAGs**

GTDB-Tk successfully processed all 39 long-read MAGs, and all were assigned to the domain Bacteria.

| Phylum                        | Number of MAGs     | Percentage      |
|-------------------------------|--------------------|-----------------|
| Bacillota_A                   |  27                | 69.23%          |
| Bacteroidota                  |  6                 | 15.38%          |
| Bacillota                     |  3                 | 7.69%           |
| Pseudomonadota                |  1                 | 2.56%           |
| Actinomycetota                |  1                 | 2.56%           |
| Bacillota_C                   |  1                 | 2.56%           |
| Total                         |  39                | 100%            |

| Classification method         | MAGs     | Percentage      |
|-------------------------------|----------|-----------------|
| ANI screening                 |  37      | 94.87%          |
| Topology and ANI              |  1       | 2.56%           |
| Taxonomic novelty based on RED|  1       | 2.56%           |
| Total                         |  39      | 100%            |

At the species level, 37 MAGs received named species-level assignments, whereas 2 MAGs lacked specific species-level assignments (s__). However, these two MAGs retained higher-level taxonomic classifications.


### Stage 5(a): Build bins and evaluate MAG quality for short_reads

i. **Short-Read Mapping**

Short reads from sample ERR14836067 were mapped against the MEGAHIT short-read assembly using BWA-MEM v0.7.17. The assembly was indexed using BWA, and the resulting alignments were sorted and indexed using Samtools.

**Input files:**

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa (short reads)
- results/host_removal/ERR14836067_cleaned_1.fastq.gz
- results/host_removal/ERR14836067_cleaned_2.fastq.gz
- assemblies/subsampled_2GB_metaflye/assembly.fasta (long reads)
- results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz

**Output files:**

- assembly_mapping/sh
  
Result: Short-read mapping completed, and the sorted BAM file and its index were generated for downstream coverage calculation and binning.

**ii. Short-Read Contig Depth Calculation**

Contig coverage and paired-contig information were calculated using jgi_summarize_bam_contig_depths v2.15 from the mapped BAM file. Samtools v1.16.1 was used for BAM validation. The analysis used a minimum contig length of 1,000 bp, minimum depth of 1, and 50% minimum read identity.

Input files:
- assembly_mapping/short_read/ERR14836067.bam
- assembly_mapping/short_read/ERR14836067.bam.bai
- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa
  
Output files:
- assembly_mapping/short_read/ERR14836067.fa.depth.txt
- assembly_mapping/short_read/ERR14836067.fa.paired.txt
  
Result: BAM integrity and reference FASTA identity checks passed. The depth matrix (1.8 MB) and paired-contig matrix (15 MB) were generated successfully. A total of 34,520,765 reads were processed, of which 33,552,381 were well mapped.

### iii. Short-Read Metagenomic Binning

Metagenomic binning was performed independently using MetaBAT2 v2.15, MaxBin2 v2.2.7, and CONCOCT. The MEGAHIT assembly and mapped-read coverage information were used to group contigs into genome bins. CONCOCT used 10 kb subcontigs and a coverage table.

Input files:

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa
- assembly_mapping/short_read/ERR14836067.bam
- assembly_mapping/short_read/ERR14836067.fa.depth.txt

Output directories and files:

- binning/short_read/metabat/ — MetaBAT2 bin FASTA files
- binning/short_read/maxbin/ — MaxBin2 bin FASTA files and summary files
- binning/short_read/concoct/ — CONCOCT bin FASTA files, coverage table, and clustering files.

Results:

| Binning tool                | Version            | Bin generated   |
|-----------------------------|--------------------|-----------------|
|MetaBAT2                     | 2.15               |    108          |
|MaxBin2                      | 2.2.7              |    77           |
|CONCOCT                      | 1.1.0              |    129          |
|Total                        |                    |    314          |

These three independent bin sets were retained for subsequent consolidation.

**iv. DAS Tool Input Preparation**

The bin FASTA files generated by MetaBAT2, MaxBin2, and CONCOCT were organized into separate input directories for DAS Tool. Symbolic links were created to prepare the binning results without duplicating the original FASTA files.

Input files:

- binning/short_read/metabat/
- binning/short_read/maxbin/
- binning/short_read/concoct/
  
Output directory:

- bins/short_read/
- metabat_input/
- maxbin_input/
- concoct_input/

Result: All source bin counts were verified successfully, and 314 symbolic links were created: 108 MetaBAT2, 77 MaxBin2, and 129 CONCOCT bins.

**v. DAS Tool TSV Generation**

Contig-to-bin mapping TSV files were generated from the prepared FASTA bin directories using the DAS Tool helper script Fasta_to_Contig2Bin.sh.

**Input files**

- bins/short_read/metabat_input/
- bins/short_read/maxbin_input/
- bins/short_read/concoct_input/
  
**Output files**

- bins/short_read/metabat.tsv
- bins/short_read/maxbin.tsv
- bins/short_read/concoct.tsv

| Binning tool                | Version            | Bin generated   | Contig-to-bin mappings  |
|-----------------------------|--------------------|-----------------|-------------------------|
|MetaBAT2                     | 2.15               |    108          |      11,787             |
|MaxBin2                      | 2.2.7              |    77           |      39,079             |
|CONCOCT                      | 1.1.0              |    129          |      45,408             |
|Total                        |                    |    314          |      96,274             |
  
Result: All three TSV files passed validation. The generated mappings contained 11,787 MetaBAT2, 39,079 MaxBin2, and 45,408 CONCOCT contig-to-bin assignments.

**vi. Short-Read Bin Consolidation Using DAS Tool**

The three independent binning results were consolidated using **DAS Tool v1.1.6** to select and refine non-redundant genome bins. The MEGAHIT assembly and the three validated contig-to-bin TSV files were supplied as inputs. **DIAMOND v2.1.10** was used as the search engine, while **Prodigal v2.6.3** was used for gene prediction. 

**Input files:**

- assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa
- bins/short_read/metabat.tsv
- bins/short_read/maxbin.tsv
- bins/short_read/concoct.tsv
  
Output directory:

- binning/short_read/dastool/

Important output files:

- short_read_dastool_DASTool_bins/ — consolidated bin FASTA files and unbinned.fa
- short_read_dastool_DASTool_summary.tsv — bin quality and summary information
- short_read_dastool_DASTool_contig2bin.tsv — contig-to-bin assignments
- short_read_dastool_proteins.faa — predicted protein sequences
- short_read_dastool_DASTool.log — DAS Tool execution log
  
**Result:** DAS Tool completed successfully and generated 58 non-empty output files, including consolidated bin files, summary tables, contig assignments, and predicted proteins.

Overall outcome: Short-read mapping, contig-depth calculation, three independent binning approaches, and DAS Tool consolidation were completed successfully for sample ERR14836067. The final consolidated outputs are available in binning/short_read/dastool/

**vii. Preparation of Short-Read MAGs for CheckM Quality Assessment**

The consolidated short-read MAG FASTA files were prepared for CheckM quality assessment by creating a dedicated input directory containing symbolic links to the original MAG files.A total of 47 MAGs were included, excluding the unbinned sequence file (unbinned.fa). The input directory was subsequently validated to ensure that all symbolic links pointed to existing, non-empty FASTA files.

**Input files:**

- binning/short_read/dastool/short_read_dastool_DASTool_bins/ – consolidated short-read MAG FASTA files generated by DAS Tool.

**Output files:**

- binning/short_read/checkm_input/ – dedicated directory containing 47 symbolic links to the MAG FASTA files.

Result: A dedicated CheckM input directory containing 47 validated symbolic links to consolidated short-read MAG FASTA files was prepared for downstream quality assessment.

**viii. Short-Read MAG Quality Assessment Using CheckM (Reduced Reference Tree)**

The quality of 47 consolidated short-read Metagenome-Assembled Genomes (MAGs) was assessed using CheckM v1.2.2 through the lineage-specific workflow (lineage_wf) with the reduced reference tree option (--reduced_tree). CheckM evaluates MAG quality by identifying lineage-specific single-copy marker genes and estimating genome completeness and contamination. Completeness is estimated from the presence of expected marker genes, whereas contamination is primarily assessed based on the duplication of marker genes. 

**Input files:**

- binning/short_read/dastool/short_read_dastool_DASTool_bins/ – consolidated short-read MAG FASTA files.

- binning/short_read/checkm_input/ — 47 MAG FASTA symlinks (.fa).

**Output files:**

- binning/short_read/checkm_reduced/short_read_checkm_reduced.tsv — final CheckM quality assessment report containing completeness and contamination estimates.
  
- binning/short_read/checkm_reduced/ — CheckM intermediate files and lineage-specific marker information.

**Overall MAG Quality Distribution**

A total of 47 short-read MAGs were assessed using **CheckM v1.2.2.** Based on genome completeness and contamination estimates, the MAGs were classified into the following quality categories:

| Quality Category              | Number of MAGs     | Percentage      |
|-------------------------------|--------------------|-----------------|
|High-quality-like (HQ-like)    | 26                 | 55.3%           |
|Medium-quality (MQ)            | 10                 | 21.3%           |
|Low-quality (LQ)               | 11                 | 23.4%           |
|Total                          | 47                 | 100%            |

**Quality Assessment Criteria:**

HQ-like: Completeness >90% and contamination <5%.

MQ: Completeness ≥50% and contamination ≤10%, excluding HQ-like MAGs.

LQ: MAGs not meeting the above criteria.

Note: HQ-like is a CheckM-based classification. Formal MIMAG high-quality status additionally requires specified rRNA and tRNA criteria.

**ix. Taxonomic Classification of Short-Read MAGs Using GTDB-Tk**

A total of 47 short-read Metagenome-Assembled Genomes (MAGs) were taxonomically classified using GTDB-Tk (Genome Taxonomy Database Toolkit) version 2.3.2 using KBase website. The classification was performed against the GTDB reference database release r214 using the classify_wf workflow. The analysis employed Mash-based ANI pre-screening, FastANI for average nucleotide identity calculations, and phylogenetic placement using pplacer for genomes requiring further classification. Taxonomic assignments were summarized at the domain, phylum, class, order, family, genus, and species levels.

**Input files:**

47 short-read MAG genome FASTA files submitted through a GTDB-Tk batch file.

**Output files**

- GTDB-Tk taxonomic classification summary containing the taxonomic assignments of 47 MAGs.

- gtdbtk.bac120.ani_summary.tsv – ANI screening results.

- markers_files

- krona_chart

Overall Taxonomic Distribution:

| Phylum                        | Number of MAGs     | Percentage      |
|-------------------------------|--------------------|-----------------|
| Bacillota_A                   |  32                | 68.09%          |
| Bacteroidota                  |  6                 | 12.77%          |
| Bacillota                     |  3                 | 6.38%           |
| Pseudomonadota                |  2                 | 4.26%           |
| Actinomycetota                |  2                 | 4.26%           |
| Bacillota_C                   |  2                 | 4.26%           |
| Total                         |  47                | 100%            |

### Stage 5(b): Build bins and evaluate MAG quality for long_reads

**i. Long-Read Mapping**

Long reads from sample ERR14838507 were mapped against the subsampled MetaFlye long-read assembly using **Minimap2 v2.26** with the map-ont preset. The resulting alignments were sorted and indexed using **Samtools v1.16.1.**

**Input files:**

- assemblies/subsampled_2GB_metaflye/assembly.fasta
- results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz

**Output files:**

- assembly_mapping/long_read/ERR14838507_lr.bam
- assembly_mapping/long_read/ERR14838507_lr.bam.bai
- assembly_mapping/long_read/ERR14838507_lr.flagstat.txt
- Reference assembly under assembly_mapping/long_read/index/ERR14838507.fa
  
**Result:** Long-read mapping completed successfully. A total of 365,976 primary reads were mapped (92.53%). Overall, 521,875 alignment records were mapped (94.64%). The sorted BAM file was indexed, and BAM integrity checks passed.

**ii. Long-Read Contig Depth Calculation**

Contig coverage and paired-contig information were calculated using jgi_summarize_bam_contig_depths v2.15 from the mapped BAM file. The analysis used a minimum contig length of 1,000 bp, minimum depth of 1, and 50% minimum read identity.

**Input files:**

- assembly_mapping/long_read/ERR14838507_lr.bam
- assemblies/subsampled_2GB_metaflye/assembly.fasta
  
**Output files:**

- assembly_mapping/long_read/ERR14838507.fa.depth.txt
- assembly_mapping/long_read/ERR14838507.fa.paired.txt (not generated)
  
**Result:** A total of 551,413 alignment records were processed, of which 442,196 reads were reported as well mapped by the depth calculation tool. The depth matrix (123 KB) was generated successfully. No paired-contig information was reported because the input consisted of single-end ONT reads.

**iii. Long-Read Metagenomic Binning**
Metagenomic binning was performed independently using MetaBAT2 v2.15, MaxBin2 v2.2.7, and CONCOCT v1.1.0. The MetaFlye long-read assembly and mapped-read coverage information were used to group contigs into genome bins. The three binning tools were executed sequentially using one thread per tool.

**Input files:**

- assemblies/subsampled_2GB_metaflye/assembly.fasta
- assembly_mapping/long_read/ERR14838507_lr.bam
- assembly_mapping/long_read/ERR14838507.fa.depth.txt
  
**Output directories and files:**

- binning/long_read/metabat/ — MetaBAT2 bin FASTA files
- binning/long_read/maxbin/ — MaxBin2 bin FASTA files and summary files
- binning/long_read/concoct/ — CONCOCT bin FASTA files, coverage table, and clustering files
  
**Results:**

| Binning tool                | Version            | Bin generated   |
|-----------------------------|--------------------|-----------------|
|MetaBAT2                     | 2.15               |    98           |
|MaxBin2                      | 2.2.7              |    28           |
|CONCOCT                      | 1.1.0              |    76           |
|Total                        |                    |    202          |

These three independent bin sets were retained for subsequent consolidation.

**iv. DAS Tool Input Preparation**

The bin FASTA files generated by MetaBAT2, MaxBin2, and CONCOCT were organized into separate input directories for DAS Tool. Symbolic links were created to prepare the binning results without duplicating the original FASTA files.

**Input directories:**

- binning/long_read/metabat/
- binning/long_read/maxbin/
- binning/long_read/concoct/concoct_bins/
  
**Output directories:**

- bins/long_read/metabat_input/
- bins/long_read/maxbin_input/
- bins/long_read/concoct_input/
  
**Result:** All source bin counts were verified successfully, and 202 symbolic links were created: 98 MetaBAT2, 28 MaxBin2, and 76 CONCOCT bins.

**v. DAS Tool TSV Generation**

Contig-to-bin mapping TSV files were generated from the prepared FASTA bin directories using the DAS Tool helper script Fasta_to_Contig2Bin.sh.

**Input directories:**
- bins/long_read/metabat_input/
- bins/long_read/maxbin_input/
- bins/long_read/concoct_input/
  
**Output files:**

- bins/long_read/metabat.tsv
- bins/long_read/maxbin.tsv
- bins/long_read/concoct.tsv
  
**Result:** The script was configured to validate the two-column TSV format, non-empty fields, and duplicate contig IDs.

| Binning tool                | Version            | Bin generated   | Contig-to-bin mappings  |
|-----------------------------|--------------------|-----------------|-------------------------|
|MetaBAT2                     | 2.15               |    98           |         2106            |
|MaxBin2                      | 2.2.7              |    28           |         2057            |
|CONCOCT                      | 1.1.0              |    76           |         3021            |
|Total                        |                    |    202          |         7184            |

**vi. Long-Read Bin Consolidation Using DAS Tool**

The three independent binning results were consolidated using **DAS Tool v1.1.6** to select non-redundant genome bins. The MetaFlye assembly and the three contig-to-bin TSV files were specified as inputs. DIAMOND and Prodigal were used as supporting tools for genome scoring and gene prediction.

**Input files:**

- assemblies/subsampled_2GB_metaflye/assembly.fasta
- bins/long_read/metabat.tsv
- bins/long_read/maxbin.tsv
- bins/long_read/concoct.tsv
  
**Output directory:**

- binning/long_read/dastool/

**Expected output files:**
- long_read_dastool_DASTool_bins/ — consolidated bin FASTA files
- long_read_dastool_DASTool_summary.tsv — bin quality and summary information
- long_read_dastool_DASTool_contig2bin.tsv — contig-to-bin assignments
- long_read_dastool_proteins.faa — predicted protein sequences
- long_read_dastool_DASTool.log — DAS Tool execution log
  
**Results:**

| Binning Method              | MAG Count          |
|-----------------------------|--------------------|
|MetaBAT2                     | 16                 |    
|MaxBin2                      | 5                  |    
|CONCOCT                      | 18                 |    
|Total                        | 39                 |    

**vii. Preparation of Long-Read MAGs for CheckM Quality Assessment**

The consolidated long-read MAG FASTA files were prepared for CheckM quality assessment by creating a dedicated input directory containing symbolic links to the original MAG files. A total of 39 MAGs were included, excluding the unbinned sequence file (unbinned.fa). The input directory was subsequently validated to ensure that all symbolic links pointed to existing, non-empty FASTA files, while preserving the original DAS Tool output files.

**Input files:**

- binning/long_read/dastool/long_read_dastool_DASTool_bins/ – consolidated long-read MAG FASTA files generated by DAS Tool.

**Output files:**

- binning/long_read/checkm_input/ – dedicated directory containing 39 symbolic links to the MAG FASTA files.

**Results:**  

- A dedicated CheckM input directory containing 39 validated symbolic links to consolidated long-read MAG FASTA files was successfully prepared for downstream quality assessment. The unbinned sequence file was excluded, and the original DAS Tool files remained unchanged. CheckM was not executed at this stage.

## viii. Long-Read MAG Quality Assessment Using CheckM

A total of 39 long-read MAGs were assessed using CheckM. Based on genome completeness and contamination estimates, the MAGs were classified into the following quality categories:

| Quality Category              | Number of MAGs     | Percentage      |
|-------------------------------|--------------------|-----------------|
|High-quality-like (HQ-like)    | 14                 | 35.9%           |
|Medium-quality (MQ)            | 18                 | 46.2%           |
|Low-quality (LQ)               | 7                  | 17.9%           |
|Total                          | 39                 | 100%            |

**Quality Assessment Criteria:**

- HQ-like: Completeness >90% and contamination Classification verified

**Output file:** binning/long_read/CheckM lineage 

## ix. Taxonomic Classification of Long-Read MAGs Using GTDB-Tk

Taxonomic classification of the long-read metagenome-assembled genomes (MAGs) was performed using GTDB-Tk v2.3.2 with the Genome Taxonomy Database (GTDB) reference release r214. The classify_wf workflow was used to assign taxonomic classifications to the MAGs based on average nucleotide identity (ANI) screening and phylogenetic placement.

A total of 39 long-read MAGs were processed. All 39 MAGs were assigned to the domain Bacteria. The classification results included assignments at the phylum, class, order, family and genus levels.GTDB-Tk successfully processed all 39 long-read MAGs using reference database release r214. ANI pre-screening classified 37 MAGs, while the remaining two were evaluated through marker-gene identification and phylogenetic placement. All MAGs received bacterial taxonomic assignments, with two MAGs lacking species-level assignments in the final classification.

Output files:

krona chart

## Stage 6: Predict phage and prophage regions for short reads and long reads

In this stage, geNomad was used to identify and classify viral sequences, including integrated prophages and their regions, and plasmid sequences from the short-read and long-read metagenomic assembly. 

**Tool used**
- geNomad tool (Version 1.12.0+galaxy0; Galaxy Australia)
  
- **Reference Dataset**
- reference data (Version 1.9; built-in Galaxy database)
  
**Input files:**

- assemblies/ERR14836067.contigs.fa (for short reads)
- assemblies/subsampled_2GB_metaflye/assembly.fasta (for long reads)

**Output directories:**

- [results/geNomad_tool/Short_reads_geNomad](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/geNomad_tool/Short_reads_geNomad)
- [results/geNomad_tool/long_reads_geNomad](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/geNomad_tool/long_reads_geNomad)

**Results**

**i. Viral sequences prediction**

| Parameter                     | Short_reads        |  Long_reads         |
|-------------------------------|--------------------|---------------------|
|Provirus                       | 76                 |  140                |
|No terminal repeats            | 1,608              |  98                 |
|Direct Terminal Repeats (DTR)  | 4                  |  0                  |
|Inverted Terminal Repeats (ITR)| 2                  |  0                  |  
|Total viral sequences          | 1,690              |  238                |

**Short_reads** A total of 1,690 viral sequences were identified by geNomad. The predicted viral sequences (76) were classified as proviruses, indicating viral sequences integrated within their host genomic contigs. Additionally, sequences (1,608) did not contain identifiable terminal repeats.

**Long_reads** A total of 238 viral sequences were identified by geNomad. Among these, 140 predicted viral sequences were classified as proviruses, indicating viral regions potentially integrated within their host genomic contigs. Additionally, 98 sequences did not contain identifiable terminal repeats.

**ii. Distribution of viral taxonomic assignments**

*Caudoviricetes* was the predominant taxonomic group in in both datasets, accounting for 1,620 sequences in short reads and 230 sequences in long reads. The remaining sequences were assigned to other viral taxonomic groups or remained unclassified..

| Taxonomic group               | Number of sequences (SR)| Number of sequences (LR) |
|-------------------------------|-------------------------|--------------------------|
|*Caudoviricetes*               | 1,620 (95.86%)          |   230 (96.64%)           |
|Unclassified                   | 35  (2.07%)             |    2 (0.84%)             |
|Other taxa                     | 35 (2.07%)              |    6 (2.52%)             |
|Total                          | 1,689 (100%)            |    238 (100%)            |

**iii. Viral Gene Annotation**

| Parameter                     | Short_reads        |   Long_reads   |
|-------------------------------|--------------------|----------------|
|Total viral gene records       | 13,530             |  10,518        |
|Virus hallmark-positive genes  | 2,567              |  1,259         |
|Plasmid hallmark-positive genes| 7                  |    10          | 

**Short_reads:** A total of 13,530 viral gene records were identified and annotated. In which Virus hallmark-positive genes contain (2,567) and Plasmid hallmark-positive genes contains (7) number of genes.

**Long_reads:** A total of 10,518 viral gene records were identified and annotated. Among these, 1,259 genes were identified as virus hallmark-positive genes, while 10 genes were identified as plasmid hallmark-positive genes.

**iv. Summary of predicted plasmid sequences**

| Parameter                     | Short_reads        |   Long_reads   |
|-------------------------------|--------------------|----------------|
|No terminal repeats            | 1,238              |     196        |
|Direct Terminal Repeats (DTR)  | 19                 |      1         |
|Total plasmid sequences        | 1,257              |    197         | 

**Short_reads:** A total of 1,257 plasmid sequences were identified by geNomad. Most predicted plasmid sequences (1,238) did not contain identifiable terminal repeats, whereas 19 sequences showed direct terminal repeats.

**Long_reads:** A total of 197 plasmid sequences were identified by geNomad. Most predicted plasmid sequences (196) did not contain identifiable terminal repeats, whereas one sequence showed direct terminal repeats.

**v. Plasmid Gene Annotation**

A total of 7,809 plasmid gene for short_reads and 4,506 plasmid gene for long_reads records were identified.

| Parameter                            |Number of genes(SR) | Number of genes(LR) |
|--------------------------------------|--------------------|---------------------|
|Total plasmid gene records            | 7,809              | 4,506               |
|Plasmid hallmark-positive genes       | 749                |  153                |        
|Virus hallmark-positive genes         | 16                 |  21                 |
|AMR-positive plasmid sequences        | 32                 |  25                 |
|AMR-annotated genes                   | 33                 |  30                 |
|Conjugation-positive plasmid sequences| 288                |  41                 |
|Conjugation_related gene annotations  | 300                |  49                 |

The analysis also detected conjugation-related genes, and AMR-associated annotations. The identification of conjugation-related genes suggests the potential presence of mobile genetic elements involved in horizontal gene transfer.

## Stage 7: Evaluate viral quality and refine boundaries

CheckV was used to assess the quality, completeness, and potential host contamination of viral contigs recovered from the geNomad-based short-read and corresponding long-read metagenomic workflows. The analysis was performed using the CheckV end-to-end workflow on the Galaxy Europe platform to identify complete and high-quality viral genomes and evaluate the reliability of the recovered sequences.

**Tool used**
- CheckV end-to-end (Version 1.0.3+galaxy0; Galaxy Europe)

**Reference Dataset**
- CheckV reference data (Version 1.5; built-in Galaxy database)

**Input files**

- [results/geNomad_tool/Short_reads_geNomad/virus.fasta](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/geNomad_tool/Short_reads_geNomad/[%20virus%20fasta].fasta) (for short reads)
- [results/geNomad_tool/long_reads_geNomad/virus.fasta](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/geNomad_tool/long_reads_geNomad/virus%20fasta].fasta) (for long reads)
  
**Output directories**

- [result/CheckV geNomad/Short_reads/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/CheckV%20geNomad/Short_reads) (for short reads)
- [result/CheckV geNomad/Long_reads/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/CheckV%20geNomad/Long_reads) (for long reads)

**Viral and Proviral Sequences**

| Sequence Type                     |Number of Sequences (SR) |Number of Sequences (LR) |
| ----------------------------------|-------------------------|-------------------------|
| Viral sequences                   | 1,617                   |  201                    |
| Proviral sequences                | 73                      |  37                     |   
| Total                             | 1,690                   |  238                    |

**Results**

**Overall Quality and MIUVIG Classification**

- A total of **1,690** viral contigs for short-reads and a total of **238** viral contigs for long-reads were assessed by CheckV.

| Quality Category                     |CheckV (SR Contigs) | CheckV (LR Contigs) | MIUVIG (SR Contigs) | MIUVIG (LR Contigs) |
|--------------------------------------|--------------------|---------------------|---------------------|---------------------|
|High-quality                          | 31 (1.83%)         | 56 (23.53%)         | 35 (2.07%)          | 56 (23.53%)         |
|Medium-quality                        | 57 (3.37%)         | 42 (17.65%)         |  -                  |   -                 |
|Low-quality                           | 1,287(76.15%))     | 118 (49.58%)        |  -                  |   -                 |
|Not-determined                        | 311 (18.40%)       | 22 (9.24% )         |  -                  |   -                 |
|Complete                              | 4 (0.24%)          |    -                |  -                  |   -                 |
|Genome-fragment                       | -                  |    -                | 1,655 (97.93%)      |  182 (76.47%)       |
|Total                                 | 1,690              | 238                 | 1,690               |  238                |

- The majority of the assessed viral contigs were classified as low-quality, while **31** were classified as high-quality and four as complete for short-reads. However, **56** high-quality viral contigs in the long-read dataset, with generally higher completeness estimates than the short-read dataset according to the CheckV quality classification.

- The MIUVIG classification identified 35 high-quality genomes, whereas most sequences were categorized as genome fragments for short-reads.

**Genome Completeness and Contamination**

| Parameter                         | Result (SR) | Result (LR)  |
|-----------------------------------|-------------|--------------|
|Contigs with completeness estimates| 1,379       | 216          |
| Mean completeness                 | 10.72%      | 50.76%       |
| Median completeness               | 3.56%       | 42.80%       |
| Completeness range                | 0.18–100%   | 0.16–100%    |
| Mean contamination                |  1.56%      | 4.13%        |
| Median contamination              |  0.00%      | 0.00%        |
| Minimum contamination             |  00.00%     | 00.00%       |
| Maximum contamination             |  90.89%     | 84.35%       |

The mean genome completeness was 10.72%, with a median of 3.56%, indicating that most recovered viral sequences were relatively fragmented. The median contamination was 0%, although a small number of contigs exhibited elevated contamination levels for short-reads.

The long-read dataset showed a mean completeness of 50.76% and a median completeness of 42.80%, indicating moderate genome recovery. The mean contamination was 4.13%, with a median of 0.00%, suggesting that most contigs had no detectable contamination, although a few contigs showed high contamination levels.

## Stage 8: Short-read vs Long-read Phage Prediction Comparison

This Stage focused on comparing phage prediction results obtained from Short-read and Long-read metagenomic assemblies using geNomad and CheckV.

The primary objective was to evaluate differences in phage detection, integrated prophage identification, phage-region length distributions, and viral genome quality between the two sequencing approaches.

**Tools used**

- Python: 3.12.3
- pandas: 3.1.1
- Matplotlib: 3.11.2

**Input files:**

- [results/geNomad_tool/Short_reads_geNomad/virus summary.tabular](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/geNomad_tool/Short_reads_geNomad/[virus%20summary].tabular)
- [results/geNomad_tool/long_reads_geNomad/virus summary.tabular](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/geNomad_tool/long_reads_geNomad/virus%20summary.tabular)
- [results/CheckV geNomad/Short_reads/Quality summary.tabular](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/CheckV%20geNomad/Short_reads/[Quality%20summary].tabular)
- [results/CheckV geNomad/Long_reads/Quality summary.tabular](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/CheckV%20geNomad/Long_reads/[%20Quality%20summary].tabular)

**Output files**

- [Tables (results/Step8_Comparison/tables/)](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/Step8_Comparison/tables)
- [Figures (results/Step8_Comparison/figures/)](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/Step8_Comparison/figures)

**Results**

| Parameter                         | Short-read  | Long-read    |
|-----------------------------------|-------------|--------------|
|Total phage predictions            | 1,690       | 238          |
| Provirus predictions              | 76          | 140          |
| Provirus percentage               | 4.50%       |58.82%        |
| Median phage length (bp)          | 2,251.5     | 19,690.5     |
| Mean phage length (bp)            |  5,722.10   | 30,894.83    |

**Key findings**

The comparison of geNomad predictions revealed substantial differences between Short-read and Long-read metagenomic assemblies.

- **Total phage predictions:** Short-read detected more phage predictions (1,690) than Long-read (238).

- **Integrated prophages:** Despite the lower total number of predictions, Long-read identified more integrated prophages (140; 58.82%) compared to Short-read (76; 4.50%).[illustrative Figure](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Step8_Comparison/figures/Fig1b_phage_detection.pdf)

- **Median phage length:** Long-read showed longer phage regions (19,690.5 bp) than Short-read (2,251.5 bp).

- **Mean phage length:** Long-read showed a higher mean length (30,894.83 bp) compared to Short-read (5,722.10 bp).[illustrative Figure](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Step8_Comparison/figures/Fig1c_phage_length.pdf)

- **CheckV assessment:** Viral genome quality categories were compared between both sequencing approaches.[illustrative Figure](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Step8_Comparison/figures/Fig1e_checkv_quality.pdf)

- These findings suggest that Long-read assembly detected fewer total phage predictions but showed a higher proportion of integrated prophages and considerably longer phage regions compared to Short-read assembly.

## Stage 9 – Prophage Fragmentation Analysis

This stage evaluates the coverage of long-read-derived prophage regions by short-read assembly contigs. The analysis uses BLASTN alignments to identify matching regions, quantify coverage, and investigate potential multi-contig fragmentation across 140 prophage regions.

**i. BLAST Database Construction**

A nucleotide BLAST database was created using the long-read MetaFlye assembly (assembly.fasta).

- Tool: makeblastdb
- Database type: Nucleotide
- Sequences added: 3,054
- Total database length: 160,654,155 bp
- BLAST+ version: 2.2.31+

**Output file:** [BLAST_database/long_read_assembly_db](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/Stage9_Fragmentation/BLAST_database)

**ii. Short-Read to Long-Read Alignment**

Short-read MEGAHIT assembly contigs were aligned against the long-read BLAST database using blastn.

**Required Criteria**

- Minimum sequence identity: 99%
- Minimum query coverage: 90%
- Total BLAST alignment records: 31,002

**Output file:** [alignments/short_to_long_blast.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/alignments/short_to_long_blast.tsv)

**iii. Provirus Coordinate Extraction**

Provirus regions were extracted from the geNomad virus summary using the Provirus topology classification.

- Total provirus regions identified: 140
- Valid coordinates: 140
- Invalid or missing coordinates: 0
- Length mismatches: 0
- Total provirus length: 4,553,090 bp
- Mean length: 32,522.07 bp
- Median length: 26,399.5 bp

**Output files:**
- [provirus_regions/long_read_provirus_coordinates.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/provirus_regions/long_read_provirus_coordinates.csv)
- [provirus_regions/long_read_provirus_summary.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/provirus_regions/long_read_provirus_summary.csv)

**iv. Provirus Fragmentation Assessment**

BLAST alignment coordinates were intersected with the extracted provirus regions to calculate individual and combined short-read contig coverage.

A 95% coverage threshold was used for classification.

| Classification                    | Regions     | Percentage   |
|-----------------------------------|-------------|--------------|
|Single-contig coverage ≥95%        | 18          | 12.86%       |
|Potentially fragmented             | 20          | 14.29%       |
| Partial coverage <95%             | 76          |54.29%        |
| No BLAST overlap                  | 26          | 18.57%       |
| Total                             |  140        | 100%         |

**Output files:**

- [fragmentation_analysis/provirus_fragmentation_details.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/provirus_fragmentation_details.csv)
- [fragmentation_analysis/fragmentation_summary.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/fragmentation_summary.csv)

**v. Detailed Coverage Analysis**

Analysed all 140 regions for best single-contig coverage, combined coverage, uncovered bases, single/multiple-contig coverage, and distinct-contig depth.

| Metric                       | Mean     | Median   |
|------------------------------|----------|----------|
|Best single-contig coverage   | 38.65%   | 27.91%   |
|Combined coverage             | 53.15%   | 57.98%   |
|Uncovered bases (%)           | 46.85%   |42.02%    |
|Matching contigs per region   | 5.24     | 2        |

**Output files:** [Stage9_5/tables/figures](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5)

- [Figure_9_5A_fragmentation_overview.pdf](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5A_fragmentation_overview.pdf)

- [Figure_9_5B_representative_alignment.pdf](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5B_representative_alignment.pdf)

[i. **Representative example (contig_573|provirus_127276_158434)**](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5B_representative_alignment.pdf)

- Prophage length: 31,159 bp
- Matching short-read contigs: 20
- Best single-contig coverage: 34.21%
- Combined coverage: 100%
- Classification: Potential multi-contig fragmentation

**Overall Summary**

- This stage successfully analysed 140 long-read-derived prophage regions using short-read assembly alignments. The analysis identified **18** regions with at least 95% single-contig coverage and **20** additional regions with potential multi-contig fragmentation, where combined coverage reached at least 95%.

- Most regions **(76/140)** showed partial combined coverage, while **26** regions had no overlapping BLAST alignments.

- These results describe assembly-contig alignment and coverage patterns. They do not independently establish biological fragmentation or represent raw sequencing read depth.































































































### Stage 6(a): Predict phage and prophage regions for short reads

In this stage, geNomad was used to identify and classify viral sequences, including integrated prophages and their regions, and plasmid sequences from the short-read metagenomic assembly. Virus and plasmid identification was performed on Galaxy Australia online platform, with geNomad version (1.12.0+galaxy0) and build-in reference database version 1.9.

**Input file:**

assemblies/ERR14836067.contigs.fa

**Output files:**

results/geNomad_tool/Short_reads

**Results**

**i. Viral sequence prediction**

A total of 1,690 viral sequences were identified by geNomad. The predicted viral sequences (76) were classified as proviruses, indicating viral sequences integrated within their host genomic contigs. Additionally, sequences (1,608) did not contain identifiable terminal repeats.

**Summary of predicted viral sequences**

| Parameter                     | Result             | 
|-------------------------------|--------------------|
|Provirus                       | 76                 | 
|No terminal repeats            | 1,608              | 
|Direct Terminal Repeats (DTR)  | 4                  | 
|Inverted Terminal Repeats (ITR)| 2                  |
|Total viral sequences          | 1,690              |

**ii. Distribution of viral taxonomic assignments**

*Caudoviricetes* was the predominant taxonomic group, accounting for 1,620 predicted viral sequences.

| Taxonomic group               | Number of sequences| 
|-------------------------------|--------------------|
|Caudoviricetes                 | 1,620              | 
|Unclassified                   | 35                 | 
|Microviridae                   | 7                  | 
|Crassvirales                   | 6                  |
|Inoviridae                     | 4                  |
|Kyanoviridae                   | 4                  |
|Autographiviridae              | 3                  |
|Poxviridae                     | 3                  |
|Suoliviridae                   | 1                  |
|Drexlerviridae                 | 1                  |
|Aliceevansviridae              | 1                  |
|Circoviridae                   | 1                  |
|Peduoviridae                   | 1                  |
|Mimiviridae                    | 1                  |
|Casjensviridae                 | 1                  |
|Total                          | 1,689              |

**iii. Viral Gene Annotation**

A total of 13,530 viral gene records were identified and annotated. In which Virus hallmark-positive genes contain (2,567) and Plasmid hallmark-positive genes contains (7) number of genes.

**iv. Summary of predicted plasmid sequences**

A total of 1,257 plasmid sequences were identified by geNomad. Most predicted plasmid sequences (1,238) did not contain identifiable terminal repeats, whereas 19 sequences showed direct terminal repeats.

**v. Summary of predicted viral sequences**

| Parameter                     | Result             | 
|-------------------------------|--------------------|
|No terminal repeats            | 1,238              | 
|Direct Terminal Repeats (DTR)  | 19                 | 
|Total plasmid sequences        | 1,257              |

**vi. Plasmid Gene Annotation**

A total of 7,809 plasmid gene records were identified.

| Parameter                         | Number of genes    | 
|-----------------------------------|--------------------|
|Total plasmid gene records         | 7,809              | 
|Plasmid hallmark-positive genes    | 749                |          
|Virus hallmark-positive genes      | 16                 |
|AMR annotations in plasmid sequence| 35                 |

The analysis also detected conjugation-related genes, and AMR-associated annotations. The identification of conjugation-related genes suggests the potential presence of mobile genetic elements involved in horizontal gene transfer.






