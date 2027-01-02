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

## Stage 3(a): Quality control and preprocessing for short reads

The initial preprocessing phase focuses on sequencing quality control and read preprocessing, following the general workflow described in the paper, include initial quality assessment, duplicate removal, adapter and quality trimming, and human-read removal. This phase prepares the short-read data for subsequent metagenomic assembly and viral/prophage detection.

**i. Initial Quality Control** 

FastQC was used to assess the quality of the raw paired-end short-read data before further processing.

**Input files**

- ERR14836067_1.fastq.gz (R1)
- ERR14836067_2.fastq.gz (R2)

**Tool used:** **FastQC v0.12.1**

**Output files**

[qc/raw_fastqc/ERR14836067_1_fastqc.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/raw_fastqc/ERR14836067_1_fastqc.html)

[qc/raw_fastqc/ERR14836067_2_fastqc.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/raw_fastqc/ERR14836067_2_fastqc.html)

**ii. Deduplication** 

Following the initial quality assessment, SuperDeduper was used to identify and remove duplicate paired-end fragments.

**Input file**

Paired-end short reads from run ERR14836067_1.fastq.gz (R1) and ERR14836067_2.fastq.gz (R2)

**Tool:** SuperDeduper (v1.3.3)

**Output files**

- cleaned_reads/deduplicated/ERR14836067_dedup_R1.fastq.gz
- cleaned_reads/deduplicated/ERR14836067_dedup_R2.fastq.gz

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

**iii. Adapter and Quality Trimming**

Trimming was configured to remove adapter sequences and low-quality bases from the paired-end reads.

**Input files**

The input files were paired-end, deduplicated FASTQ files generated during the previous deduplication step.

- Read 1 (R1): cleaned_reads/deduplicated/ERR14836067_dedup_R1.fastq.gz
- Read 2 (R2): cleaned_reads/deduplicated/ERR14836067_dedup_R2.fastq.gz

**Tool:** Trim Galore v0.6.7

**Output files**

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

**iv. Human-Read Removal**

- The human reference genome was downloaded to identify and remove human-derived reads from the metagenomic sequencing data. The hg38 (GRCh38) reference genome was used for host-read removal.

**Reference source:** UCSC Genome Browse

Downloaded file: references/hg38/hg38.fa.gz

- The reference genome was downloaded in compressed .gz format.It was decompressed to obtain the plain FASTA file required for reference indexing and alignment with BWA.

**Input:** references/hg38/hg38.fa.gz

**Output:** references/hg38/hg38.fa

- After decompression, the hg38.fa file had a reported size of approximately 3.1 GB. The FASTA file contains the human genome nucleotide sequences used as the reference during read alignment.
- The reference genome file references/hg38/hg38.fa was used as the input file to perform indexing using BWA v0.7.17-r1188.

**Input file:** references/hg38/hg38.fa

**Output files:**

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

- cleaned_reads/trimmed/ERR14836067_dedup_R1_val_1.fq.gz  
- cleaned_reads/trimmed/ERR14836067_dedup_R2_val_2.fq.gz
- cleaned_reads/trimmed/ERR14836067_unpaired_combined.fq.gz
  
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

**v. Quality Control After Host Removal**

FastQC was run on the retained reads to assess their quality after host removal.

**FastQC input files:**

- results/host_removal/ERR14836067_cleaned_1.fastq.gz
- results/host_removal/ERR14836067_cleaned_2.fastq.gz
- results/host_removal/ERR14836067_cleaned_orphans.fastq.gz

**Output:** [qc/cleaned_fastqc/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/qc/cleaned_fastqc)

MultiQC was used to consolidate FastQC reports from the raw, trimmed, and post-host-removal stages.

**MultiQC report:** [qc/multiqc_post_host_removal/multiqc_report.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/multiqc_post_host_removal/multiqc_report.html)

## Stage: 3(b) Quality control and preprocessing for long reads

The initial preprocessing phase focuses on sequencing quality control and read preprocessing, following the general workflow described in the paper, include raw quality control, filtering, human-read removal and post qc. This phase prepares the long-read data for subsequent metagenomic assembly and viral/prophage detection.

**i. Raw Long-Read Quality Control (NanoPlot)**

Raw Nanopore long-read sequencing data was subjected to initial quality control (QC) using NanoPlot to assess read quality, read-length distribution, and sequencing statistics before downstream processing.

**Input file**

/mnt/d/Metagenomics/ERR14838507.fastq.gz

The input file was a compressed FASTQ file containing raw, unprocessed Nanopore long reads.

**Tool:** **NanoPlot (v1.41.6)**

**Output file**

[qc/14_long_reads_raw_NanoPlot-report.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/14_long_reads_raw/NanoPlot-report.html)

**ii. Quality Filtering and Post-Filtering QC**

Raw Nanopore long-read sequencing data was quality-filtered using Fastplong to remove short and low-quality reads.

**Input file**

/mnt/d/Metagenomics/ERR14838507.fastq.gz

The original compressed FASTQ file containing raw Nanopore sequencing reads was used as input for quality filtering.

**Tool:** **Fastplong v0.3.0**

**Filtering Parameters**

- Minimum read length: 500 bp
- Quality threshold: Q10
- Adapter trimming was disabled to preserve the original read sequences.

**Output file**

cleaned_reads/filtered_long_reads_fastplong/ERR14838507.qc.fq.gz

**Post-filtering NanoPlot QC**

[qc/16_long_reads_filtered_NanoPlot-report.html](YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/16_long_reads_filtered_/NanoPlot-report.html)

**Read-Count Summary**

| Metric                        | Before Filtering   | After Filtering |
|-------------------------------|--------------------|-----------------|
|Total reads                    | 7,294,984          | 6,309,145       |
|Total bases (Gb)               | 32.23              | 31.89           |
|Q20 bases (%)                  | 86.96%             | 86.96%          |
|Q30 bases (%)                  | 69.81%	           | 69.80%          |

- Approximately 13.51% (985,839) of reads were removed, accounting for only 1.06% (0.34) of the total bases. This indicates that most removed reads were relatively short.

**iii. Host (Human) Removal from ONT Long Reads**

To identify and remove potential human host-derived sequences from quality-filtered (ONT) long reads by aligning sequencing reads against the human reference genome (hg38) and extracting unmapped reads for downstream metagenomic analysis.

**Tools**

- **Minimap2 (v2.26-r1175)**
- **Samtools (v1.16.1)**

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

**Output files**

- [18_ERR14838507_host_removal_fastq_extraction_summary.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/host_removal_ONT_long_reads/18_ERR14838507_host_removal_fastq_extraction_summary.txt) – Extraction summary report
- host_removal-ont-long-reads/reads_ERR14838507.fastq - FASTQ extraction was successful; however, zero reads mapped to hg38, requiring further verification of host removal.

**iv. Host mapping cross validation (ONT Long Reads)**

To validate the Minimap2 alignment workflow - A positive control was performed by generating 50 synthetic human reads (5,000 bp each) from hg38 and aligning them using Minimap2 *(map-ont)*. Samtools was used to calculate mapping statistics to validate the alignment workflow and investigate the zero-mapping result observed during host removal.

**Input files**

- Human reference genome: references/hg38/hg38.fa
- Reference index: hg38.fa.fai

**Output folder**

- [host_mapping_cross_validation_long-reads](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/host_mapping_cross_validation/ERR14838507_long_read)

**Result summary**

| Metric                        |    Result         |
|-------------------------------|-------------------|
|Synthetic reads                |     50            |
|Read length                    |    5,000 bp       |
|Total SAM records              |     55            |
|Mapped records                 |     55            |
|Unmapped records               |     0             |
|Mapping percentage             |    100%           |

**Conclusion** 

- Minimap2 successfully aligned the synthetic human reads to hg38, confirming that the reference and alignment workflow can detect human sequences.
- Post-host-removal ONT reads were subjected to quality control using NanoPlot (v1.41.6) to assess read quality and length distribution.
  
**Output file:**

- [Post host removal ONT report](YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/20_long_reads_host_removed/NanoPlot-report.html)
  
## Stage 4(a): Metagenomic Assembly for short reads and longs reads 

Metagenomic assembly is the process of combining sequencing reads to reconstruct longer DNA sequences called contigs. It can be performed using both **short-read** and **long-read** sequencing data separately with their respective tools. We perform assembly to reconstruct genomic fragments from microbial communities, making it easier to identify microorganisms, enabling the detection and characterization of prophages and other viral sequences within microbial communities. It also helps identify potential microbial hosts of these viruses and supports the study of virus–host relationships.

**i. Short-Read Metagenomic Assembly Using MEGAHIT**

Paired-end short-read metagenomic assembly was performed using **MEGAHIT** to reconstruct longer DNA sequences (contigs) from overlapping sequencing reads. MEGAHIT uses iterative k-mer-based graph construction to generate contigs. The default `--min-contig-len` parameter was set to 200 bp, excluding contigs shorter than 200 bp from the final assembly.

**Tool** **MEGAHIT (v1.2.9)**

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

**ii. Quality Assessment of Short-Read Assembly Using QUAST**

- The quality of the MEGAHIT-assembled contigs was assessed using QUAST **(Quality Assessment Tool for Genome Assemblies)**. QUAST evaluates assembly statistics, including contig length, N50, L50, and total assembly length, to assess the overall assembly quality.

**Tool:** **QUAST v5.2.0**

**Input file:**

ERR14836067.contigs.fa

**Output files:**

[QUAST_Short_Read_report.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/assemblies/Short_Read_Assembly_MEGAHIT/QUAST_Short_Read_Full/report.pdf)

QUAST applied its default minimum contig length threshold of 500 bp for statistical calculations. Contigs shorter than 500 bp were excluded from the reported statistics. These shorter contigs remained present in the original MEGAHIT assembly FASTA file and were not deleted or modified.

**Assembly assessment results**

- Total assembly length	 - 272,961,575 bp (272.96 Mb)
- N50	- 9,239 bp
- L50 -	4,718
- auN -	32,370.4 bp
- GC content - Undefined
- Ns per 100 kbp - 0

## Stage 4(b): Long-Read Metagenomic Assembly Using MetaFlye

**i. ONT Read Subsampling and FASTQ Extraction**

Since Host-filtered ONT reads from sample ERR14838507 has large amount of long reads **(7.29 M reads and 32.23 Gb)** were randomly subsampled to approximately 2 Gb with a fixed random seed (42) to check the outputs and results of following steps on a small scale. A total of **395,514 reads (1,999,999,560 bp approximately 2 Gb)** were selected. The selected reads were extracted from the original ONT FASTQ file using **seqtk**. The resulting compressed FASTQ file contained 395,514 reads, totaling approximately 2 Gb.

**Input files:**

- [Read metadata: read_qual_ERR14838507.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/long_read_subsampling_2GB/ERR14838507/selected_read_ids.txt)
- Source FASTQ: reads_ERR14838507.fastq.gz (host-filtered ONT reads).

**Output files:**

- reads_ERR14838507_subsampled.fastq.gz – Extracted 2 GB ONT reads.
- [extraction_summary.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/long_read_subsampling_2GB/ERR14838507/extraction_summary.txt) – Extraction statistics and validation results.

**ii. Metagenomic Assembly Using MetaFlye**

The verified 2 Gb ONT dataset was assembled using **Flye v2.9.2-b1786** in metagenomic mode with high-quality nanopore read settings (--nano-hq), and an estimated genome size of 200 Mb.

**Input files:**

- reads_ERR14838507_subsampled.fastq.gz
- [verification_summary.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/long_read_subsampling_2GB/ERR14838507/verification_summary.txt)

**Parameter:**

- Assembler:	Flye v2.9.2-b1786
- Assembly mode	ONT high-quality (--nano-hq)
- Metagenomic mode:	--meta

**Output files:**

[assemblies/subsampled_2GB_metaflye/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/long_read_subsampling_2GB/ERR14838507)

**MetaFlye Assembly Results**

| Assembly Metric               |    Result                    |
|-------------------------------|------------------------------|
|Input Data                     |  2 Gb ONT reads              |
|Number of assembled contigs    |    3,054                     |
|Total Assembly Length          | 160,654,155 bp (160.65 Mb)   |
|N50                            | 128,500 bp (128.5 kb)        |
|Largest Fragment               | 3,015,709 bp (3.02 Mb)       |
|Mean Coverage                  |       11×                    |

- MetaFlye successfully generated a 160.65 Mb metagenomic assembly from the **2 Gb ONT read dataset, with an N50 of 128.5 kb.**
- The 2 Gb subsampled ONT FASTQ file was assessed using **NanoPlot v1.41.6** to evaluate read length and quality distributions.

**Input file:** results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz

**Output file:** [qc/40_long_reads_subsampled_2GB_20261126_184507/NanoPlot-report.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/qc/40_long_reads_subsampled_2GB_/NanoPlot-report.html)

**iii. Quality Assessment of long-Read Assembly Using QUAST**

- The MetaFlye assembly was evaluated using QUAST for a comprehensive assessment of assembly quality and statistics.

**Input file:** assemblies/subsampled_2GB_metaflye/assembly.fasta

**Output file:** [assemblies/subsampled_2GB_metaflye/QUAST_Long_Read_2GB_Full/report-html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/assemblies/subsampled_2GB_metaflye/QUAST_Long_Read_2GB_Full/report.pdf)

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

- [assembly_mapping/short_read/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/assembly_mapping/short-read)
- [assembly_mapping/long_read/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/assembly_mapping/long-read)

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
- [assembly_mapping/short_read/ERR14836067.fa.depth.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/assembly_mapping/short-read/ERR14836067.fa.depth.txt)( (short reads)
- assemblies/subsampled_2GB_metaflye/assembly.fasta
- assembly_mapping/long_read/ERR14838507_lr.bam
- [assembly_mapping/long_read/ERR14838507.fa.depth.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/assembly_mapping/long-read/ERR14838507.fa.depth.txt) (long reads)

**Output directories:**

- [binning/short_read/metabat/maxbin/concoct/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/short-read)
- [binning/long_read/metabat/maxbin/concoct/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/long-read)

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

**Input files:**

- binning/short_read/metabat/
- binning/short_read/maxbin/
- binning/short_read/concoct/ (for short-reads)
- binning/long_read/metabat/
- binning/long_read/maxbin/
- binning/long_read/concoct/concoct_bins/ (for long-reads)

**Output files**

- [bins/short_read/metabat.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/metabat.tsv)
- [bins/short_read/maxbin.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/maxbin.tsv)
- [bins/short_read/concoct.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/concoct.tsv)
- [bins/long_read/metabat.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/metabat.tsv)
- [bins/long_read/maxbin.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/maxbin.tsv)
- [bins/long_read/concoct.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/concoct.tsv)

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
- [bins/short_read/metabat.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/metabat.tsv)
- [bins/short_read/maxbin.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/maxbin.tsv)
- [bins/short_read/concoct.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/short-read/concoct.tsv) (short_reads)
- assemblies/subsampled_2GB_metaflye/assembly.fasta
- [bins/long_read/metabat.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/metabat.tsv)
- [bins/long_read/maxbin.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/maxbin.tsv)
- [bins/long_read/concoct.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/bins/long-read/concoct.tsv)(long_reads)
  
**Output directory:**

- [binning/short_read/dastool/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/short-read/dastool)
- [binning/long_read/dastool/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/long-read/dastool)

**Results:**

| Parameter                                        |Short reads |Long reads|
|--------------------------------------------------|------------|----------|
|Consolidated MAGs prepared for quality assessment | 47         | 39       |

The consolidated MAG FASTA files were retained for downstream quality assessment, excluding the unbinned sequence file (unbinned.fa).

**v. MAG Quality Assessment Using CheckM**

The quality of the consolidated MAGs was evaluated using **CheckM lineage_wf** tool on europe galaxy platform (version 1.2.4 + galaxy 2) with --reduced tree option for short reads and long reads. Genome completeness and contamination were estimated using lineage-specific single-copy marker genes.

Dedicated input directories were prepared using symbolic links to the consolidated MAG FASTA files to exclude unbinned FASTA files while preserving the original MAG files and DAS Tool outputs unchanged.

**Input directories:**

- [binning/short_read/checkm_input/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/short-read/checkm_input)
- [binning/long_read/checkm_input/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/binning/long-read/checkm_input)

**Output directories:**

- [results/Check_m_galaxy/Short_reads/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Check_m_galaxy/Short_reads/Galaxy48-[CheckM%20lineage_wf%20on%20dataset%201-47_%20Bin%20statistics]%20(1).tabular) (for short reads)
- [results/Check_m_galaxy/Short_reads/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Check_m_galaxy/Long_reads/long_read_checkm_39_MAGs.tabular) (for long reads)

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

Taxonomic classification of short-read and long-read Metagenome-Assembled Genomes (MAGs) was performed using GTDB-Tk (Genome Taxonomy Database Toolkit) v2.3.2 with the Genome Taxonomy Database (GTDB) reference release r214 using KBase platform. Classification was conducted using the classify_wf workflow.

GTDB-Tk uses average nucleotide identity (ANI) screening and phylogenetic placement based on conserved marker genes to assign taxonomic classifications. The resulting classifications were summarized at the domain, phylum, class, order, family, genus, and species levels.

**Input files:**

- Quality-assessed short-read MAGs (47 MAGs).
- Quality-assessed long-read MAGs (39 MAGs).

**Output files**

- [krona_chart.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/gtdbtk_R214/short_reads/krona_chart.html) (for short-read MAGs)
- [krona_chart.html](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/gtdbtk_R214/long-reads/krona_chart.html) (for long-read MAGs)
  
**Short-read and Long-read MAGs**

GTDB-Tk successfully classified all **47 short-read MAGs,** and processed all **39 long-read MAGs,** and all were assigned to the **domain Bacteria.**

| Phylum                        |Number of MAGs (SR) |Number of MAGs (LR)|
|-------------------------------|--------------------|-------------------|
| Bacillota_A                   |  32 (68.09% )      |   27 (69.23%)     |
| Bacteroidota                  |  6  (12.77%)       |    6 (15.38% )    |
| Bacillota                     |  3  (6.38% )       |    3 (7.69%)      |
| Pseudomonadota                |  2  (4.26%)        |    1 (2.56%)      |
| Actinomycetota                |  2  (4.26% )       |    1 (2.56%)      |
| Bacillota_C                   |  2  (4.26%)        |    1 (2.56%)      |
| Total                         |  47 (100% )        |    39 (100% )     |

- All 47 MAGs received taxonomic classifications, with no unclassified MAGs reported (short_reads). 
- At the species level, 37 MAGs received named species-level assignments, whereas 2 MAGs lacked specific species-level assignments (s__). However, these two MAGs retained higher-level taxonomic classifications (long_reads).

| Classification method         | MAGs     | Percentage      |
|-------------------------------|----------|-----------------|
| ANI screening                 |  37      | 94.87%          |
| Topology and ANI              |  1       | 2.56%           |
| Taxonomic novelty based on RED|  1       | 2.56%           |
| Total                         |  39      | 100%            |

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
|Total                          | 1,690 (100%)            |    238 (100%)            |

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
| Viral sequences                   | 1,690                   |  238                    |
| Proviral sequences                | 76                      |  140                    |   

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

- [Figure_9_5B_representative_alignment.pdf](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5B_representative_alignment_improved.pdf)

[i. **Representative example (contig_573|provirus_127276_158434)**](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5B_representative_alignment_improved.pdf)

- Prophage length: 31,159 bp
- Matching short-read contigs: 20
- Best single-contig coverage: 34.21%
- Combined coverage: 100%
- Classification: Potential multi-contig fragmentation

[ii. Another representative example](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/figures/Figure_9_5C_contig_938_fragmentation.pdf)

**Overall Summary**

- This stage successfully analysed 140 long-read-derived prophage regions using short-read assembly alignments. The analysis identified **18** regions with at least 95% single-contig coverage and **20** additional regions with potential multi-contig fragmentation, where combined coverage reached at least 95%.

- Most regions **(76/140)** showed partial combined coverage, while **26** regions had no overlapping BLAST alignments.

- These results describe assembly-contig alignment and coverage patterns. They do not independently establish biological fragmentation or represent raw sequencing read depth.

## Stage 10 – Inference of Host Taxonomy from Prophage-Containing Long-Read Contigs

This stage infers the bacterial host taxonomy associated with prophage-containing long-read contigs using genomic context surrounding prophage regions. Bakta-annotated coding sequences (CDSs) overlapping prophage regions were excluded, and the retained host-context proteins were taxonomically classified using MMseqs2 against UniRef50. NCBI taxonomic lineages were reconstructed, followed by contig-level majority consensus and quality control of final host assignments.

**Taxonomy database:** The published study used GTDB release 214.1, whereas this workflow used NCBI Taxonomy for gene-level lineage reconstruction as an alternative due to limitation of RAM and unsufficient laptop storage.

- [Extended_Data_Fig_4a_Host_taxonomy_workflow](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Figures_stage10_11_12/Extended_Data_Fig_4a_Host_taxonomy_workflow.pdf)

**i. Long-Read Gene Annotation**

Bakta was used through Galaxy Europe to annotate the long-read assembly and generate coding sequences and predicted proteins.

**Tool:** **Bakta v1.8.2 and reference database: V5.1**

**Input file:** assembly.fasta

**Output files:**

- results/stage_10_Annotation_and_sequences.gff3
- results/stage_10_Amino_acid_sequences.fasta

**Results:**

- Total CDS features identified: 182,672
- Corresponding protein sequences: 182,672

**ii. Prophage-Overlap CDS Filtering**

CDS features overlapping prophage regions were excluded to retain bacterial host-context genes. Any CDS overlapping a prophage region, including partial overlaps, was excluded. Non-overlapping CDS features were retained as host-context genes.

**Input files:**

- results/stage_10_Annotation_and_sequences.gff3
- results/stage_10_Amino_acid_sequences.fasta

**Output files:**

- [contig_filtering_summary.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_2_Infer_Taxonomy_Filtering/contig_filtering_summary.tsv)
- [excluded_prophage_overlap_CDS.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_2_Infer_Taxonomy_Filtering/excluded_prophage_overlap_CDS.tsv)
- [filtering_statistics.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_2_Infer_Taxonomy_Filtering/filtering_statistics.txt)
- retained_CDS_metadata.tsv
- filtered_host_context_proteins.faa

**Results:**

| Metric                            | Results     | 
|-----------------------------------|-------------|
|Total prophage regions             | 140         | 
|Unique prophage-containing contigs | 119         | 
|Total CDS features                 | 182,672     |
|CDS overlapping prophage regions   | 6,563       | 
|Retained non-overlapping CDS       | 176,109     |
|Missing protein identifiers        |  0          |
|Extra protein identifiers          |  0          |

All 119 prophage-containing contigs were successfully identified in the Bakta annotation, and gene identifier validation passed.

**iii. MMseqs2 Taxonomic Classification**

Retained host-context protein sequences were classified taxonomically using **MMseqs2** against the **UniRef50** reference database.

**Input file:**

filtered_host_context_proteins.faa

**Tool and database:**

- Tool: MMseqs2 Taxonomy (Galaxy Europe)
- Reference database: UniRef50 and database release: 21102025
- Taxonomic reference: NCBI Taxonomy

**Output files:**

- [MMseqs2 Taxonomy Report (tabular)](https://raw.githubusercontent.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/refs/heads/main/results/Stage_10_Infer_host_taxonomy/Step_3_MMseqs2_Classification/Galaxy13-%5BMMseqs2%20taxonomy%20on%20dataset%2012_%20Taxonomy%20Report%5D.tabular)
- [Kraken Report](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_3_MMseqs2_Classification/Galaxy14-[MMseqs2%20taxonomy%20on%20dataset%2012_%20Kraken%20Report].txt)
- [Krona Report](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_3_MMseqs2_Classification/MMseqs2_taxonomy_on_dataset_12__Krona_Report_html.html)

**Results:**

- Retained protein records submitted: 176,109
- Unique MMseqs2 report identifiers: 176,109
- Matched gene identifiers: 176,109
- Missing gene identifiers: 0

The 176,109 retained proteins represent the non-overlapping CDSs across the entire assembly that were submitted to MMseqs2. Of these, 27,908 (15.8%) genes were located on the 119 prophage-containing contigs and were subsequently used for gene-level lineage reconstruction and contig-level host-taxonomy consensus analysis.

**iv. Gene-Level Lineage Reconstruction and Contig Consensus**

This step reconstructs NCBI taxonomic lineages for classified host-context genes and determines the dominant taxonomy associated with each prophage-containing contig using a strict majority threshold of more than 50%.

**Input files:**

- retained_CDS_metadata.tsv
- [contig_filtering_summary.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Stage_10_Infer_host_taxonomy/Step_2_Infer_Taxonomy_Filtering/contig_filtering_summary.tsv)
- [MMseqs2 Taxonomy Report](https://raw.githubusercontent.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/refs/heads/main/results/Stage_10_Infer_host_taxonomy/Step_3_MMseqs2_Classification/Galaxy13-%5BMMseqs2%20taxonomy%20on%20dataset%2012_%20Taxonomy%20Report%5D.tabular)
- NCBI nodes.dmp and names.dmp

**Output files:**

- [gene_taxonomy_lineage.tsv](https://raw.githubusercontent.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/refs/heads/main/results/revision_Stage10_UniRef50_NCBI/outputs/gene_taxonomy_lineage.tsv)
- [contig_host_taxonomy_consensus.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/contig_host_taxonomy_consensus.tsv)
- [taxonomy_mapping_audit.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/taxonomy_mapping_audit.tsv)
- [step4_consensus_statistics.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/step4_consensus_statistics.txt)

**Results:**

| Metric                             | Results     | 
|------------------------------------|-------------|
|Prophage-containing contigs         | 119         | 
|Retained genes processed            | 27,908      | 
|Genes without MMseqs2 report entries|     0       |           
|Genes with TaxID 0                  | 2,816       | 
|Genes with non-zero TaxIDs          | 25,092      |
|Successfully reconstructed NCBI ling| 25,089      |
|Missing/invalid lineage mappings    |  3          |
|Distinct unmatched TaxIDs           |  2          |
|Contigs with classified genes       | 119         |
|Consensus records generated         | 119         |

**Rank-wise consensus results:**

| Taxonomic rank  | Accepted consensus | 
|-----------------|--------------------|
|Kingdom          |    119/119         | 
|Phylum           |    119/119         | 
|Class            |    118/119         |           
|Order            |    111/119         | 
|Family           |    104/119         |
|Genus            |    85/119          |
|Species          |    30/119          |

**v. Final Host Taxonomy Assignment**

Final host taxonomy was assigned using a hierarchical majority-rule approach with a strict consensus-support threshold of more than 50% (>0.50). Assignment stopped at the first taxonomic rank that failed the acceptance criteria.

**Input file:**

- [contig_host_taxonomy_consensus.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/contig_host_taxonomy_consensus.tsv)
- [contig_filtering_summary.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/inputs/contig_filtering_summary.tsv)

**Output files:**

- [final_host_taxonomy_assignments.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/final_host_taxonomy_assignments.tsv)
- [step5_assignment_statistics.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/step5_assignment_statistics.txt)

**Results:**

| Final assigned taxonomic rank | Contigs | 
|-------------------------------|---------|
|Species                        | 24      | 
|Genus                          | 55      | 
|Family                         | 24      |           
|Order                          | 7       | 
|Class                          | 8       |
|Phylum                         | 1       |
|Unclassified                   | 0       |
|Total                          |119      |

*All 119 prophage-containing contigs had a kingdom-level majority assignment. However, none had Kingdom as their final assigned rank because more specific taxonomic assignments were available.*

- All 119 final host taxonomy assignments passed the implemented quality-control checks.

**Input files**

- [contig_host_taxonomy_consensus.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/contig_host_taxonomy_consensus.tsv)
- [gene_taxonomy_lineage.tsv](https://raw.githubusercontent.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/refs/heads/main/results/revision_Stage10_UniRef50_NCBI/outputs/gene_taxonomy_lineage.tsv)
- [final_host_taxonomy_assignments.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/final_host_taxonomy_assignments.tsv)

**Output files**

- [host_taxonomy_final_validated.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/host_taxonomy_final_validated.tsv)
- [step6_host_taxonomy_qc_report.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/step6_host_taxonomy_qc_report.txt)

- Stage 10 Outcome: Host taxonomy was successfully inferred and validated for all 119 prophage-containing long-read contigs using NCBI taxonomic lineage reconstruction and contig-level majority consensus. These assignments were used for downstream bin-based validation (Stage 11) and iPHoP comparison (Stage 12).

## Stage 11 – Bin-Based Validation of Prophage Host Assignments

To validate Stage 10 host taxonomy assignments using corresponding bacterial genome bins (MAGs), GTDB-Tk taxonomy and CheckM quality assessment.

**Input files**

- [revision_Stage10_UniRef50_NCBI/outputs/host_taxonomy_final_validated.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/host_taxonomy_final_validated.tsv)
- [binning/long_read/dastool/long_read_dastool_DASTool_contig2bin.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/binning/long-read/dastool/long_read_dastool_DASTool_contig2bin.tsv)
- [gtdbtk_R214/Long_reads/id_to_name-genomes.map](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/gtdbtk_R214/long-reads/id_to_name-genomes.map)
- [gtdbtk_R214/Long_reads/gtdbtk.bac120.summary.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/gtdbtk_R214/long-reads/gtdbtk.bac120.summary.tsv)
- [results/Check_m_galaxy/Long_reads/long_read_checkm_39_MAGs.tabular](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Check_m_galaxy/Long_reads/long_read_checkm_39_MAGs.tabular)

**Validation Workflow**

- **Contig-to-bin mapping:** Linked prophage-containing contigs to MAGs using DASTool and identified ambiguous and unassigned mappings.
- **Taxonomic classification:** Retrieved MAG taxonomy from GTDB-Tk (r214).
- **Quality assessment:** Applied CheckM thresholds of completeness >90% and contamination <5%.
- **Taxonomy comparison:** Compared Stage 10 NCBI and GTDB-Tk taxonomy at phylum, class, order and family levels.
- **High-confidence selection:** Selected contigs with high-quality MAGs and matching taxonomy through family level.

**Output files:**

- [revision_Stage11_Bin_Validation/outputs/](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/revision_Stage11_Bin_Validation/outputs)
- [stage11_bin_validation_report.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage11_Bin_Validation/report/stage11_bin_validation_report.txt)

**Key Results**

A total of 119 prophage-containing contig records were evaluated.
- **11** records were classified as high-confidence host candidates.
- **86** contigs had unique bin assignments.
- **33** records had no bin assignment.
- **0** ambiguous bin assignments were detected.
- **39** MAGs matched across input datasets; **14** passed CheckM quality criteria.

**Taxonomic agreement between Stage 10 and GTDB-Tk:**

| Taxonomic rank |  Agreement    | 
|----------------|---------------|
|Phylum          | 26/86 (30.23%)| 
|Class           | 81/85 (95.29%)| 
|Order           | 63/82 (76.83%)|           
|Family          | 63/78 (80.77%)| 

[Extended_Data_Fig_4b_Stage10_Stage11_taxonomy_agreement.pdf](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Figures_stage10_11_12/Extended_Data_Fig_4b_Stage10_Stage11_taxonomy_agreement.pdf)

**Conclusion:**

- Stage 11 identified 11 high-confidence computational host candidates supported by MAG quality and taxonomic agreement through family level. Experimental validation is required to confirm biological host relationships.

*Taxonomy Database Note: Stage 10 used NCBI Taxonomy, whereas MAG taxonomy in Stage 11 was obtained from GTDB-Tk. Differences in taxonomic nomenclature, such as Bacillota in NCBI versus Bacillota_A or Bacillota_C in GTDB, required harmonisation and further review.*

**Taxonomic Harmonisation**

- During the initial comparison between Stage 10 NCBI taxonomy assignments and GTDB-Tk MAG classifications, a substantial difference was observed at the phylum level. The main reason was the use of different taxonomic naming conventions between NCBI and GTDB. In particular, GTDB uses additional suffixes such as _A, _B and _C for certain phylum names. For example, the phylum was classified as Bacillota in NCBI, whereas GTDB used names such as *Bacillota_A, Bacillota_B and Bacillota_C* for corresponding classifications.
- To reduce these nomenclature-related mismatches, taxonomic harmonisation was performed during the taxonomic comparison step of Stage 11. The GTDB-specific suffixes were removed from phylum names before comparing the two taxonomic classification systems. The comparison was then repeated using the harmonised taxonomy.

The effect of this procedure is shown below:

| Taxonomic rank | Comparable Assignments| Before Harmonisation | After Harmonization | Improved Assignments |
|----------------|-----------------------|----------------------|---------------------|----------------------|
|Phylum          | 86                    | 26/86 (30.23%)       | 84/86 (97.67%)      |     +58              |
|Class           | 85                    | 81/85 (95.29%)       | 81/85 (95.29%)      |      0               |
|Order           | 82                    | 63/82 (76.83%)       | 63/82 (76.83%)      |      0               |       
|Family          | 78                    | 63/78 (80.77%)       | 63/78 (80.77%)      |      0               |

Following taxonomic harmonisation, the number of high-confidence candidates increased from 11 to 31. Family-level agreement was 30/31 (96.77%), while genus-level agreement was 25/31 (80.65%). All 31 candidates mapped to 11 unique MAGs, and all passed CheckM quality criteria (completeness: 94.42–98.95%; contamination: 0–4.70%).

|   Parameter             | Before Harmonisation | After Harmonization  | 
|-------------------------|----------------------|----------------------|
|High-confidence contigs  | 11                   | 31                   | 
|Family-level agreement   | 10/11 (90.91%)       | 30/31 (96.77%)       | 
|Genus-level agreement    | 10/11 (90.91%)       | 25/31 (80.65%)       |     

The revised analysis identified 31 high-confidence prophage-containing contigs, compared with 11 in the original analysis. The candidate sets were different; therefore, the genus-level percentages should not be interpreted as a direct change in agreement for the same contigs.

**Input:** Stage 10 validated host taxonomy assignments, DASTool contig-to-bin mapping, GTDB-Tk r214 taxonomy results and CheckM quality information.

**Revised output:** revision_Stage11_Harmonised/outputs/stage11_high_confidence_contigs_for_stage12.tsv

## Stage 12 – Integrated Prophage Host Comparison Using iPHoP

- iPHoP predict was performed on galaxy europe (version 1.3.3 + galaxy 0) and built-in database (iPHoP_db_Aug23_rw) with the geNomad.virus.fasta as an input.
- To compare prophage host assignments inferred from local genomic context (Stage 10) and bacterial genome bins (Stage 11) with independent host predictions generated by iPHoP.

**Input files:**

- [iPHoP predict _Host prediction to genus.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/host_prediction/iPHOP%20predict%20_%20long%20reads/iPHoP%20predict%20_Host%20prediction%20to%20genus.csv)
- [iPHoP predict _ Host prediction to genome.csv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/host_prediction/iPHOP%20predict%20_%20long%20reads/iPHoP%20predict%20_%20Host%20prediction%20to%20genome.csv)
- [Stage 10: host_taxonomy_final_validated.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage10_UniRef50_NCBI/outputs/host_taxonomy_final_validated.tsv)
- [stage11_high_confidence_contigs.tsv](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage11_Bin_Validation/outputs/stage11_high_confidence_contigs.tsv)

**Output files**

- All outputs were saved in: [revision_Stage12_iPHoP_Comparison/outputs](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/tree/main/results/revision_Stage12_iPHoP_Comparison/outputs)
- [stage12_iphop_comparison_qc_report.txt](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/revision_Stage12_iPHoP_Comparison/reports/stage12_iphop_comparison_qc_report.txt)

**Key Results**

- A total of 119 Stage 10 prophage-containing contigs were evaluated.
- Of these, 110 contigs were present in the iPHoP genus-level output, while 9 were missing.
- 118 contigs were present in the iPHoP genome-level output, while 1 was missing.
- All 11 Stage 11 high-confidence candidates were present in both iPHoP outputs.

### Taxonomic Harmonisation

- During the initial comparison, differences between NCBI and GTDB taxonomic naming affected agreement, particularly at genus level. For example, GTDB may use *Blautia_A*, whereas NCBI uses *Blautia*.
- To reduce these nomenclature-related mismatches, GTDB-specific suffixes were removed before recalculating taxonomic agreement between Stage 10, the revised Stage 11 candidates and iPHoP predictions.
- The revised analysis included all 119 Stage 10 contigs and 31 high-confidence Stage 11 candidates. All 31 candidates were present in both iPHoP output files.

- Revised Input file: [Revised Stage 11: stage11_high_confidence_contigs_for_stage12.tsv](results/revision_Stage11_Harmonised/outputs/stage11_high_confidence_contigs_for_stage12.tsv)
- Revised output folder: results/revision_Stage12_Harmonised/outputs/

**Stage 10 vs Stage 11 host taxonomy vs iPHoP**

- Any potential host includes all host candidates predicted by iPHoP. Agreement was recorded if at least one predicted host matched the Stage 10 or Stage 11 taxonomy.
- Top-host comparison considers only the highest-ranked iPHoP prediction. Only contigs with available taxonomy at the corresponding rank were included.

**Agreement with any potential iPHoP host**

| Comparison                     | Taxonomic Rank    | Before Harmonisation | After Harmonisation   |
|--------------------------------|-------------------|----------------------|-----------------------|
|Stage 10 vs iPHoP genus (119)   | Family            | 69/98 (70.41%)       | 69/98 (70.41% )       |
|Stage 10 vs iPHoP genus (119)   | Genus             | 47/74 (63.51%)       | 55/74 (74.32%)        |
|Stage 10 vs iPHoP genome (119)  | Family            | 72/103 (69.90%)      | 72/103 (69.90%)       |
|Stage 10 vs iPHoP genome (119)  | Genus             | 50/79 (63.29%)       | 59/79 (74.68%)        |
|Stage 10 vs iPHoP genome (119)  | Species           | 11/24 (45.83%)       | 11/24 (45.83%)        |
|Stage 11 vs iPHoP genus(11 → 31)| Family            | 10/11 (90.91%)       | 30/31 (96.77%)        |
|Stage 11 vs iPHoP genus(11 → 31)| Genus             | 10/11 (90.91%)       | 21/31 (67.74%)        |
|Stage 11 vs iPHoP genome(11→ 31)| Family            | 10/11 (90.91%)       | 30/31 (96.77%)        |                   
|Stage 11 vs iPHoP genome(11→ 31)| Genus             | 10/11 (90.91%)       | 25/31 (80.65%)        |                   
|Stage 11 vs iPHoP genome(11→ 31)| Species           | 6/11 (54.55%)        | 21/31 (67.74%)        |

*Note: Values represent the number of contigs with at least one matching predicted host out of the total contigs with an available comparison at the corresponding taxonomic rank. The original Stage 11 set contained 11 candidates, whereas the harmonised set contained 31 candidates; therefore, these percentages are based on different candidate populations.*

[Fig_4c_Stage10_iPHoP.pdf](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/Figures_stage10_11_12/Extended_Data_Fig_4c_Aligned_Stage10_iPHoP.pdf)

**Agreement with the top-ranked iPHoP host**

| Comparison                     | Taxonomic Rank    | Before Harmonisation | After Harmonisation   |
|--------------------------------|-------------------|----------------------|-----------------------|
|Stage 10 vs iPHoP genus (119)   | Family            | 68/98 (69.39%)       |   68/98 (69.39%)      |
|Stage 10 vs iPHoP genus (119)   | Genus             | 35/74 (47.30%)       |   42/74 (56.76%)      |
|Stage 10 vs iPHoP genome (119)  | Family            | 72/103 (69.90%)      |   72/103 (69.90%)     |
|Stage 10 vs iPHoP genome (119)  | Genus             | 37/79 (46.84%)       |   45/79 (56.96%)      |
|Stage 10 vs iPHoP genome (119)  | Species           | 3/24 (12.50%)        |   4/24 (16.67%)       |
|Stage 11 vs iPHoP genus(11 → 31)| Family            | 10/11 (90.91%)       |   30/31 (96.77%)      |
|Stage 11 vs iPHoP genus(11 → 31)| Genus             | 8/11 (72.73%)        |   18/31 (58.06%)      |
|Stage 11 vs iPHoP genome(11→ 31)| Family            | 10/11 (90.91%)       |   30/31 (96.77%)      |                   
|Stage 11 vs iPHoP genome(11→ 31)| Genus             | 3/11 (27.27%)        |   14/31 (45.16%)      |                   
|Stage 11 vs iPHoP genome(11→ 31)| Species           | 0/11 (0%)            |   7/31 (22.58%)       |

*Note: Stage 11 before and after results represent different candidate sets (11 and 31 contigs, respectively).*

**Comparison with the published study**

- The published study reported approximately 90% family-level agreement between gene-based host taxonomy and potential iPHoP host predictions. In comparison, the initial Stage 10 analysis showed 70.41% (69/98) agreement with genus-level iPHoP predictions and 69.90% (72/103) with genome-level predictions. The initial Stage 11 high-confidence subset showed higher family-level agreement of 90.91% (10/11) with both iPHoP prediction outputs, although this result was based on only 11 candidates.
- Following taxonomic harmonisation, Stage 10 genus-level agreement increased to 74.32% (55/74) with genus-level iPHoP predictions and 74.68% (59/79) with genome-level predictions, while family-level agreement remained unchanged. The revised Stage 11 candidate set showed family-level agreement of 96.77% (30/31) with both iPHoP outputs.
- These results indicate that taxonomic harmonisation improved genus-level comparability between Stage 10 and iPHoP predictions. However, the revised Stage 11 candidate set differed from the original set in both size and composition. Furthermore, direct comparison with the published study is limited by differences in taxonomic reference databases, sample coverage and candidate selection. The results should therefore be interpreted as computational agreement between host prediction approaches rather than experimental confirmation of biological host relationships.

[Comparative analysis_results](https://github.com/YusraTahir13/Prophage-assemblies-and-detection-in-metagenomic-data/blob/main/results/comparative%20analysis%20-%20results.pdf)





















































































