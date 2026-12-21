# grothlab/crepas: Output

> [!IMPORTANT]
> Please read this documentation on the grothlab/crepas website: [https://crepas.grothlab.workers.dev/output/](https://crepas.grothlab.workers.dev/output/)

## Table of Contents

1. [Introduction](#introduction)
2. [Pipeline overview](#pipeline-overview)
3. [Library-level analysis](#library-level-analysis)
   - [Raw read QC](#raw-read-qc)
   - [UMI extraction/transfer](#umi-extractiontransfer)
   - [Adapter trimming](#adapter-trimming)
   - [Alignment](#alignment)
4. [Merged library-level analysis](#merged-library-level-analysis)
   - [Alignment merging](#alignment-merging)
   - [Preseq](#preseq)
   - [UMI-based alignment deduplication](#umi-based-alignment-deduplication)
   - [Duplicate marking](#duplicate-marking)
   - [Filtering](#filtering)
   - [Splitting alignments by genome (spike-in normalization)](#splitting-alignments-by-genome-spike-in-normalization)
   - [Allocation of multimapping reads](#allocation-of-multimapping-reads)
   - [Final filtering of BAM files](#final-filtering-of-bam-files)
   - [Collection of multiple metrics](#collection-of-multiple-metrics)
   - [Read shifting (ATAC-seq)](#read-shifting-atac-seq)
   - [phantompeakqualtools](#phantompeakqualtools)
   - [Normalized coverage files](#normalized-coverage-files)
   - [deepTools plots](#deeptools-plots)
   - [Repli-seq replication-timing tracks](#repli-seq-replication-timing-tracks)
   - [High-resolution Repli-seq](#high-resolution-repli-seq)
   - [Peak calling](#peak-calling)
   - [Create and quantify consensus set of peaks](#create-and-quantify-consensus-set-of-peaks)
   - [ENCODE-ChIP-seq-pipeline-like analysis](#encode-chip-seq-pipeline-like-analysis)
   - [Partition, bias and replication fork directionality analysis](#partition-bias-and-replication-fork-directionality-analysis)
     - [Partition and RFD plots around initiation zones](#partition-and-rfd-plots-around-initiation-zones)

   ***

## Introduction

This document describes the output produced by the pipeline. The directories listed below will be created in the output directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Library-level analysis

The initial QC and alignments are performed at the library-level e.g. if the same library has been sequenced more than once to increase sequencing depth. This has the advantage of being able to assess each library individually, and the ability to process multiple libraries from the same sample in parallel.

### Raw read QC

<details markdown="1" open>
    <summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for read 1 (_and read2 if paired-end_) **before** adapter trimming.
- `fastqc/zips/`
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

### UMI extraction/transfer

<details markdown="1" open>
    <summary>Output files</summary>

- `umitransfer/`: If UMIs are provided in a separate FastQ file, the UMI sequence will be transferred to the read name using [umi-transfer](https://github.com/SciLifeLab/umi-transfer).
  - `*umitransfer.fastq.gz`: FastQ files (single-end) containing the UMI sequence transferred to the read name.
  - `*umitransfer_1.fastq.gz`, `*umitransfer_2.fastq.gz`: FastQ files (paired-end) containing the UMI sequence transferred to the read name.

- `umitools_extract/`: If UMIs are provided in the read sequence, the UMI sequence will be extracted using [UMI-tools](https://github.com/CGATOxford/UMI-tools).
  - `*umi_extract.fastq.gz`: FastQ files (single-end) containing the UMI sequence extracted from the read.
  - `*umi_extract_1.fastq.gz`, `*umi_extract_2.fastq.gz`: FastQ files (paired-end) containing the UMI sequence extracted from the read.

</details>

Unique molecular identifiers (UMIs) are short sequences that are added to the 5' or 3' end of the read sequence. They are used to identify and remove PCR duplicates from the sequencing data. UMIs can be provided in a separate FastQ file or can be part of the read sequence in one of the main FastQ files. The pipeline supports both scenarios and will transfer ([umi-transfer](https://github.com/SciLifeLab/umi-transfer)) or extract ([UMI-tools](https://github.com/CGATOxford/UMI-tools)) the UMI sequence to the read name for further processing.

### Adapter trimming

<details markdown="1" open>
    <summary>Output files</summary>

- `trimgalore/`
  - `*fastq.gz`: If `--save_trimmed` is specified, FastQ files **after** adapter trimming will be placed in this directory.
- `trimgalore/logs/`
  - `*.log`: Log file generated by Trim Galore!.
- `trimgalore/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for read 1 (_and read2 if paired-end_) **after** adapter trimming.
- `trimgalore/fastqc/zips/`
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[Trim Galore!](https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/) is a wrapper tool around Cutadapt and FastQC to consistently apply quality and adapter trimming to FastQ files. By default, Trim Galore! will automatically detect and trim the appropriate adapter sequence. See [`usage.md`](https://crepas.grothlab.workers.dev/usage/) for more details about the trimming options.

![MultiQC - Cutadapt trimmed sequence plot](images/mqc_cutadapt_plot.png)

### Alignment

The pipeline has been written in a way where all the files generated downstream of the alignment are placed in the same directory as specified by `--aligner` e.g. if `--aligner bwa` is specified then all the downstream results will be placed in the `bwa/` directory. This helps with organising the directory structure and more importantly, allows the end-user to get the results from multiple aligners by simply re-running the pipeline with a different `--aligner` option along the `-resume` parameter. It also means that results won't be overwritten when resuming the pipeline and can be used for benchmarking between alignment algorithms if required. Thus, `<aligner>` in the directory structure below corresponds to the aligner set when running the pipeline.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/library/`
  - `*.bam`: The files resulting from the alignment of individual libraries are not saved by default so this directory will not be present in your results. You can override this behaviour with the use of the `--save_align_intermeds` flag in which case it will contain the coordinate sorted alignment files in [`*.bam`](https://samtools.github.io/hts-specs/SAMv1.pdf) format.
  - `<sample>.sorted.bam.flagstat`, `<sample>.sorted.bam.idxstats` and `<sample>.sorted.bam.stats` are the SAMtools stat files generated from the alignment files.

> [!NOTE]
> File names in the resulting directory (i.e. `<aligner>/library/`) will have the '`.Lb.`' suffix.

</details>

Adapter-trimmed reads are mapped to the reference assembly using the aligner set by the `--aligner` parameter. Available aligners are [BWA](http://bio-bwa.sourceforge.net/bwa.shtml), [Bowtie 2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml), [Chromap](https://github.com/haowenz/chromap) (default) and [STAR](https://github.com/alexdobin/STAR). A genome index is required to run any of this aligners so if this is not provided explicitly using the corresponding parameter (e.g. `--bwa_index`), then it will be created automatically from the genome fasta input. The index creation process can take a while for larger genomes so it is possible to use the `--save_reference` parameter to save the indices for future pipeline runs, reducing processing times.

![MultiQC - SAMtools stats plot](images/mqc_samtools_stats_plot.png)

#### Unmapped reads

The `--save_unaligned` parameter enables to obtain FastQ files containing unmapped reads (only available for STAR and Bowtie2).

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/library/unmapped/`
  - `*.fastq.gz`: If `--save_unaligned` is specified, FastQ files containing unmapped reads will be placed in this directory.

</details>

#### STAR logs

<details markdown="1" open>
    <summary>Output files</summary>

- `star/library/log/`
  - `*.SJ.out.tab`: File containing filtered splice junctions detected after mapping the reads.
  - `*.Log.final.out`: STAR alignment report containing the mapping results summary.
  - `*.Log.out` and `*.Log.progress.out`: STAR log files containing detailed information about the run. Typically only useful for debugging purposes.

</details>

## Merged library-level analysis

The library-level alignments associated with the same sample are merged and subsequently used for the downstream analyses.

### Alignment merging

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/`
  - `*.bam`: Merged library-level, coordinate sorted `*.bam` files. The file suffix for the final merged files will be `*.mLb.sorted.bam`. If you specify the `--save_align_intermeds` parameter then the unsorted merged files will be present in the directory with the suffix `*.mLb.bam`.

  - SAMtools `*.flagstat`, `*.idxstats` and `*.stats` files generated from the merged alignment files.

</details>

[Picard MergeSamFiles](https://broadinstitute.github.io/picard/command-line-overview.html) is used to merge the alignments. If you only have one library for any given replicate then the merging step is not carried out because the library-level and merged library-level BAM files will be exactly the same.

![MultiQC - Picard insert size plot](images/mqc_picard_insert_size_plot.png)

### Preseq

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/preseq/`
  - `*.lc_extrap.txt`: Preseq expected future yield file.

</details>

The [Preseq](http://smithlabresearch.org/software/preseq/) package is aimed at predicting and estimating the complexity of a genomic sequencing library, equivalent to predicting and estimating the number of redundant reads from a given sequencing depth and how many will be expected from additional sequencing using an initial sequencing experiment. The estimates can then be used to examine the utility of further sequencing, optimize the sequencing depth, or to screen multiple libraries to avoid low complexity samples. The dashed line shows a perfectly complex library where total reads = unique reads. Note that these are predictive numbers only, not absolute. The MultiQC plot can sometimes give extreme sequencing depth on the X axis - click and drag from the left side of the plot to zoom in on more realistic numbers.

![MultiQC - Preseq library complexity plot](images/mqc_preseq_plot.png)

### UMI-based alignment deduplication

a

### Duplicate marking

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/picard_markduplicates/`
  - `*.bam`: Merged library-level, coordinate sorted `*.bam` files after the marking of duplicates.

  - `*.metrics.txt`: Metrics file from MarkDuplicates.

</details>

For samples for which UMIs have not been provided, UMI-based deduplication is not possible. Thus, the pipeline will automatically use the [Picard MarkDuplicates](https://broadinstitute.github.io/picard/command-line-overview.html) tool to _mark_ their duplicate alignments. These samples will then be specifically _filtered_ for duplicates in the downstream [filtering step](#filtering) (in addition to the standard filtering criteria). The pipeline will also generate a MultiQC plot showing the percentage of duplicates in each sample.

![MultiQC - Picard deduplication stats plot](images/mqc_picard_deduplication_plot.png)

### Filtering

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/bam_filter/`
  - `*.bam`: Merged library-level, coordinate sorted `*.bam` files after filtering. The file suffix for the final filtered files will be `*.flT1.sorted.bam`. If you specify the `--save_align_intermeds` parameter then the unsorted filtered files will be present in the directory with the suffix `*.flT1.bam`.

  - `*.{bai,csi,crai}`: Index files for the filtered BAM files.

  - SAMtools `*.flagstat`, `*.idxstats` and `*.stats` files generated from the alignment files.

</details>

Alignments are then filtered using [SAMBAMBA](https://github.com/biod/sambamba) to remove:

- Duplicates (if not already removed with UMI-based deduplication)

- Improper pairs (in the case of paired-end samples)

- Unmapped reads

### Splitting alignments by genome (spike-in normalization)

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/spikein_split/`
  - `*.bam`: Merged library-level, coordinate sorted BAM files split by genome and refiltered. The file suffix for the final filtered files will be `*.<genome>.flT2.sorted.bam` and `*.<spikein_genome>.flT2.sorted.bam`, e.g. `*.mm10.flT2.sorted.bam` and `*.dm6.flT2.sorted.bam`. If you specify the `--save_spikein_intermeds` parameter then the unsorted files will be present in the directory with the suffix `*.flT2.bam`.
  - `*.{bai,csi,crai}`: Index files for the split and refiltered BAM files.
  - SAMtools `*.flagstat`, `*.idxstats` and `*.stats` files generated from the split and refiltered files.

</details>

### Allocation of multimapping reads

Multimapping reads are reads that map to multiple locations in the genome. The `--allocation_method` parameter allows you to choose the method to use for allocating these reads.

As with the choice of aligner, the pipeline has been written in a way where all the files generated downstream of the allocation are placed in the same directory as specified by `--allocation_method` e.g. if `--allocation_method 'allo'` is specified then all the downstream results will be placed in the `<aligner>/mergedLibrary/allo/` directory. This helps with organising the directory structure and more importantly, allows the end-user to get the results from multiple allocation methods by simply re-running the pipeline with a different `--allocation_method` option along the `-resume` parameter. It also means that results won't be overwritten when resuming the pipeline and can be used for benchmarking between allocation algorithms if required.

Thus, `<allocation_method>` in the directory structure below corresponds to the allocation method set when running the pipeline. If multimapper allocation is disabled (by leaving the parameter `--allocate_n_multimappers 0` as it is by default) then the `--allocation_method` parameter will be ignored and the downstream directories will be placed in the `<aligner>/mergedLibrary/` directory.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<allocation_method>/`
  - `*.bam`: Merged library-level, coordinate sorted BAM files after the allocation of multimapping reads. The file suffix for the final filtered files will be `*.<allocation_method>.sorted.bam`. If you specify the `--save_align_intermeds` parameter then the unsorted files will be present in the directory with the suffix `*.<allocation_method>.sorted.bam`.

  - `*.{bai,csi,crai}`: Index files for the allocated BAM files.

  - SAMtools `*.flagstat`, `*.idxstats` and `*.stats` files generated from the allocated alignment files.

> [!NOTE]
> These files will not be present if the `--allocation_method` is set to `'chromap'`, since Chromap's allocation algorithm is part of the alignment step. In such case, the BAM files with allocated multimappers will be found in the `<aligner>/mergedLibrary/` directory with the suffix `*.cm_allo.sorted.bam`, which means these will go through the same merging, deduplication, filtering and spike-in splitting steps described above.

</details>

### Final filtering of BAM files

a

### Collection of multiple metrics

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/*/picard_metrics/`
  - `*_metrics`: Alignment QC files from picard CollectMultipleMetrics.

- `<aligner>/mergedLibrary/*/picard_metrics/pdf/`
  - `*.pdf`: Alignment QC plot files from picard CollectMultipleMetrics.

</details>

### Read shifting (ATAC-seq)

a

### phantompeakqualtools

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/phantompeakqualtools/`
  - `*.spp.out`, `*.spp.pdf`: phantompeakqualtools output files.

  - `*_mqc.tsv`: MultiQC custom content files.

</details>

[phantompeakqualtools](https://github.com/kundajelab/phantompeakqualtools) plots the strand cross-correlation of aligned reads for each sample. In a strand cross-correlation plot, reads are shifted in the direction of the strand they map to by an increasing number of base pairs and the Pearson correlation between the per-position read count for each strand is calculated. Two cross-correlation peaks are usually observed in a ChIP experiment, one corresponding to the read length ("phantom" peak) and one to the average fragment length of the library. The absolute and relative height of the two peaks are useful determinants of the success of a ChIP-seq experiment. A high-quality IP is characterized by a ChIP peak that is much higher than the "phantom" peak, while often very small or no such peak is seen in failed experiments.

![MultiQC - spp strand-correlation plot](images/mqc_spp_strand_correlation_plot.png)

Normalized strand coefficient (NSC) is the normalized ratio between the fragment-length cross-correlation peak and the background cross-correlation. NSC values range from a minimum of 1 to larger positive numbers. 1.1 is the critical threshold. Datasets with NSC values much less than 1.1 (< 1.05) tend to have low signal to noise or few peaks (this could be biological e.g. a factor that truly binds only a few sites in a particular tissue type OR it could be due to poor quality). ENCODE cut-off: **NSC > 1.05**.

![MultiQC - spp NSC plot](images/mqc_spp_nsc_plot.png)

Relative strand correlation (RSC) is the ratio between the fragment-length peak and the read-length peak. RSC values range from 0 to larger positive values. 1 is the critical threshold. RSC values significantly lower than 1 (< 0.8) tend to have low signal to noise. The low scores can be due to failed and poor quality ChIP, low read sequence quality and hence lots of mis-mappings, shallow sequencing depth (significantly below saturation) or a combination of these. Like the NSC, datasets with few binding sites (< 200), which is biologically justifiable, also show low RSC scores. ENCODE cut-off: **RSC > 0.8**.

![MultiQC - spp RSC plot](images/mqc_spp_rsc_plot.png)

### Normalized coverage files

Coverage tracks are generated for the final filtered BAM files with [deepTools bamCoverage](https://deeptools.readthedocs.io/en/develop/content/tools/bamCoverage.html). The coverage is calculated as the number of reads per bin ($\alpha_i$), where bins are short consecutive counting windows of a defined size (`--coverage_bin_size <Int>` parameter). The lengths of the reads are extended to better reflect the actual fragment length (`--coverage_extend_reads <Int>` parameter). In the case of paired-end data, reads with mates are always extended to match the fragment size defined by the two read mates, so the user-provided fragment length is only used as a fallback for singletons or mate reads that map too far apart (with a distance greater than four times the fragment length or are located on different chromosomes).

Additionally, the following normalization methods (e.g., to account for input control or spike-in reads) are available in the pipeline; note that $\alpha_i$ corresponds to the read count in each bin:

| Method         | Description                                                                               | Formula                                                                                                                                                                                                                                                                                                                                                                                                                                    | Output                                                                                                                                                                                                                                     | References                                                                                                                                |
| -------------- | ----------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------- |
| **Raw**        | No normalization                                                                          | $$\alpha_i \times 1$$                                                                                                                                                                                                                                                                                                                                                                                                                      | <ul><li>$$\text{endogenous ChIP } \alpha$$</li><li>$$\text{exogenous ChIP } \alpha$$ </li><li>$$\text{endogenous input } \alpha$$</li><li>$$\text{exogenous input } \alpha$$</li></ul>                                                     | -                                                                                                                                         |
| **RPM**        | **R**eads **P**er **M**illion mapped reads                                                | $$\alpha_i \times \frac{10^6}{\text{total mapped reads}}$$                                                                                                                                                                                                                                                                                                                                                                                 | <ul><li>$$\text{endogenous ChIP } \alpha_{\text{RPM}}$$</li><li>$$\text{exogenous ChIP } \alpha_{\text{RPM}}$$ </li><li>$$\text{endogenous input } \alpha_{\text{RPM}}$$</li><li>$$\text{exogenous input } \alpha_{\text{RPM}}$$</li></ul> | -                                                                                                                                         |
| **SRPM**       | **S**pike-in-normalized **R**eads **P**er **M**illion mapped reads                        | For the endogenous ChIP: <br><br> $$\alpha_i \times \frac{10^6}{\text{total mapped exogenous ChIP reads}}$$ <br><br> For the endogenous input: <br><br> $$\alpha_i \times \frac{10^6}{\text{total mapped exogenous input reads}}$$                                                                                                                                                                                                         | <ul><li>$$\text{endogenous ChIP }\alpha_{\text{SRPM}}$$</li><li>$$\text{endogenous input }\alpha_{\text{SRPM}}$$</li></ul>                                                                                                                 | [Orlando et al. (2014)](https://doi.org/10.1016/j.celrep.2014.10.018), [Petryk et al. (2021)](https://doi.org/10.1038/s41596-021-00585-3) |
| **CISRPM**     | **C**hIP-and-**I**nput-**S**pike-in-normalized **R**eads **P**er **M**illion mapped reads | For the endogenous ChIP: <br><br> $$\alpha_i \times \frac{10^6}{\text{total mapped exogenous ChIP reads}} \times \frac{\text{total mapped exogenous input reads}}{\text{total mapped endogenous input reads}}$$ <br><br> For the endogenous input: <br><br> $$\alpha_i \times \frac{10^6}{\text{total mapped exogenous input reads}} \times \frac{\text{total mapped exogenous input reads}}{\text{total mapped endogenous input reads}}$$ | <ul><li>$$\text{endogenous ChIP }\alpha_{\text{CISRPM}}$$</li><li>$$\text{endogenous input }\alpha_{\text{CISRPM}}$$</li></ul>                                                                                                             | [Fursova et al. (2019)](https://doi.org/10.1016/j.molcel.2019.03.024), [Flury et al. (2023)](https://doi.org/10.1016/j.cell.2023.01.007)  |
| **CISRPM-SOI** | **CISRPM** **S**ignal (ChIP) **O**ver **I**nput                                           | If $\alpha_{\text{CISRPM ChIP}_i} >$ `--soi_min_count` and $\alpha_{\text{CISRPM input}_i} >$ `--soi_min_count`, then: $$\alpha_{\text{CISRPM-SOI}_i} = \frac{\alpha_{\text{CISRPM ChIP}_i}}{\alpha_{\text{CISRPM input}_i}}$$ Otherwise: $$\alpha_{\text{CISRPM-SOI}_i} = \text{NaN}$$                                                                                                                                                    | $$\alpha_{\text{CISRPM-SOI}}$$                                                                                                                                                                                                             | Qian Du                                                                                                                                   |

### Calculation of the _total mapped reads_ for normalization

The $\text{total mapped reads}$ values in the normalization formulae above are calculated as follows:

- **RPM**:
  - ChIPs:
    - If the antibody is in the list specified with `--use_flT2_as_total_ref` (empty by default), the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).
  - Inputs:
    - If the antibody of the corresponding ChIP is in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody of the corresponding ChIP is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).

- **SRPM**:
  - ChIPs:
    - If the antibody is in the list specified with `--use_flT2_as_total_ref` (empty by default), the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).
  - Inputs:
    - If the antibody of the corresponding ChIP is in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody of the corresponding ChIP is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).

- **CISRPM**:
  - ChIPs:
    - If the antibody is in the list specified with `--use_flT2_as_total_ref` (empty by default), the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).
  - Inputs:
    - If the antibody of the corresponding ChIP is in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value is the number of mapped reads after flT2 (flT1 without spike-in splitting), **before** the final filtering step (flT3), which involves filtering of reads based on the mapping quality. Multimapping reads are counted once.
    - If the antibody of the corresponding ChIP is not in the list specified with `--use_flT2_as_total_ref`, the total mapped reads value corresponds to the number of reads **after** the final filtering step (flT3).

---

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/*/<exp_type>/coverage`
  - `/raw/`
    - `*.<bin_size>.raw.bedgraph`: Raw bedgraphs (contiguous bins with the same count are merged).
    - `*.<bin_size>.raw.map.bedgraph`: Raw bedgraphs (all bins of equal size).
    - `*.<bin_size>.raw.map.bigWig`: Raw bigWigs (all bins of equal size).

    - `/bRep_avg/`
      - `*.<bin_size>.raw.map.bRep_avg.bigWig`: Raw bigWigs where the coverage value per bin is the average across the biological replicates of the same condition.

    - `/signal_vs_input/`
      - `/<signal_over_input_operation>/`
        - `*.<bin_size>.raw.map.<signal_over_input_operation>.bigWig`: Raw bigWigs where the coverage value per bin is a comparison between signal and input control per bin. The signal vs input can be calculated using one of the following operations, as specified by the `--signal_vs_input_operation` parameter (by default set to `soi`): `soi`, `log2`, `ratio`, `subtract`, `add`, `mean`, `reciprocal_ratio`, `first`, `second`. Note: `soi` is similar to `ratio`, but the `soi` is only calculated for bins where both the ChIP is above the `--min_signal_for_soi` threshold and the input is above the `--min_input_for_soi` threshold, otherwise the value is set to `NaN`.

        - `/bRep_avg/`
          - `*.<bin_size>.raw.map.<signal_over_input_operation>.bRep_avg.bigWig`: Raw bigWigs where the coverage value per bin is the average of the signal vs input value for that bin across the biological replicates of the same condition.

  - `/rpm/`
    - `*.<bin_size>.rpm.bigWig`: RPM bigWigs for ChIP samples.
    - `*.<bin_size>.rpm.bedgraph`: RPM bedgraphs for ChIP samples.
    - `*.<bin_size>.rpm.ref_<antibody>.bigWig`: RPM bigWigs for input control samples. `ref_<antibody>` is the name of the corresponding antibody to which each input can be compared, because they are normalized in the same way.
    - `*.<bin_size>.rpm.ref_<antibody>.bedgraph`: RPM bedgraphs for input control samples.

  - `/srpm/`
    - `*.<bin_size>.srpm.bigWig`: SRPM bigWigs for ChIP samples.
    - `*.<bin_size>.srpm.bedgraph`: SRPM bedgraphs for ChIP samples.
    - `*.<bin_size>.srpm.ref_<antibody>.bigWig`: SRPM bigWigs for input control samples. `ref_<antibody>` is the name of the corresponding antibody to which each input can be compared, because they are normalized in the same way.
    - `*.<bin_size>.srpm.ref_<antibody>.bedgraph`: SRPM bedgraphs for input control samples.

  - `/cisrpm/`
    - `*.<bin_size>.cisrpm.bigWig`: CISRPM bigWigs for ChIP samples.
    - `*.<bin_size>.cisrpm.ref_<antibody>.bigWig`: CISRPM bigWigs for input control samples. `ref_<antibody>` is the name of the corresponding antibody to which each input can be compared, because they are normalized in the same way.

  - `/cisrpm/cisrpm_soi/`
    - `*.<bin_size>.cisrpm.soi.bigWig`: CISRPM-SOI bigWigs.
    - `*.<bin_size>.cisrpm.soi.bedgraph`: CISRPM-SOI bedgraphs.

</details>

<!--
<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/*/genomecov/`
  - `*.bigWig`: Normalised bigWig files scaled to 1 million mapped reads.

</details>

The [bigWig](https://genome.ucsc.edu/goldenpath/help/bigWig.html) format is in an indexed binary format useful for displaying dense, continuous data in Genome Browsers such as the [UCSC](https://genome.ucsc.edu/cgi-bin/hgTracks) and [IGV](http://software.broadinstitute.org/software/igv/). This mitigates the need to load the much larger BAM files for data visualisation purposes which will be slower and result in memory issues. The coverage values represented in the bigWig file can also be normalised in order to be able to compare the coverage across multiple samples - this is not possible with BAM files. The bigWig format is also supported by various bioinformatics software for downstream processing such as meta-profile plotting. -->

### deepTools plots

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/deepTools/plotFingerprint/`
  - `*.plotFingerprint.pdf`, `*.plotFingerprint.qcmetrics.txt`, `*.plotFingerprint.raw.txt`: plotFingerprint output files.

- `<aligner>/mergedLibrary/deepTools/plotProfile/`
  - `*.computeMatrix.mat.gz`, `*.computeMatrix.vals.mat.tab`, `*.plotProfile.pdf`, `*.plotProfile.tab`, `*.plotHeatmap.pdf`, `*.plotHeatmap.mat.tab`: plotProfile output files.

</details>

[deepTools](https://deeptools.readthedocs.io/en/develop/content/list_of_tools.html) plotFingerprint is a useful QC for ChIP-seq data in order to see the relative enrichment of the IP samples with respect to the controls on a genome-wide basis. The results, however, are expected to look different for example when comparing narrow marks such as transcription factors and broader marks such as histone modifications (see [plotFingerprint docs](https://deeptools.readthedocs.io/en/develop/content/tools/plotFingerprint.html)).

![MultiQC - deepTools plotFingerprint plot](images/mqc_deeptools_plotFingerprint_plot.png)

The results from deepTools plotProfile gives you a quick visualisation for the genome-wide enrichment of your samples at the TSS, and across the gene body. During the downstream analysis, you may want to refine the features/genes used to generate these plots in order to see a more specific condition-related effect.

![MultiQC - deepTools plotProfile plot](images/mqc_deeptools_plotProfile_plot.png)

### Region sets

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/region_sets/<name>/<antibody>/[partition|RFD/]<normalisation>/[bRep_avg/]`
  - `*.<name>.computeMatrix.mat.gz`, `*.<name>.computeMatrix.vals.mat.tab`: deepTools computeMatrix output, with one region group per class of the region set.
  - `*.<name>.plotProfile.pdf`, `*.<name>.plotProfile.tab`: profiles, one panel per class with the samples as lines.
  - `*.<name>.plotHeatmap.pdf`, `*.<name>.plotHeatmap.mat.tab`: heatmaps, one per sample with the classes stacked, and their profiles with the classes as lines.
  - `*.<name>.region_boxplot.pdf`: box plots of the mean signal of each region, one box per sample within each class.
  - `*.<name>.region_values.tsv`: the mean signal of each region (rows) in each sample (columns), with its class.
  - `*.<name>.region_summary.tsv`: per class and sample, the number of regions (and of regions with data), and the mean, quartiles and median of the per-region means.

</details>

Made for each region set given with `--region_sets` (see [Region sets](usage.md#region-sets)) and each group of tracks that the gene profiles are made for: the samples of one antibody and experiment type, per normalisation and replicate averaging. Besides the coverage tracks, region sets are also profiled with the partition tracks of SCAR-seq and eSPAN samples (`partition/`) and the RFD tracks of OK-seq samples (`RFD/`). The box plots average each region over its scaled body in `scale_regions` mode and over the whole window in `reference_point` mode; bins without signal count as zero for coverage tracks (unless `--coverage_skip_nas`) and are left out for partition and RFD tracks.

### Repli-seq replication-timing tracks

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/counts/`
  - `*.counts.tsv`: raw read counts per genomic window across every fraction, from deepTools `multiBamSummary`. Only saved with `--save_repliseq_intermeds`.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/qc/`
  - `*.qc.txt`: how the biological replicates were combined and every pairwise correlation behind that choice.
  - `*.rt_mqc.tsv`: the same summary, formatted for the MultiQC report.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/EL_ratio/{raw,smooth}/`
  - `*.bedGraph`: the log2(early/late) ratio track, unsmoothed and smoothed. Only saved with `--save_repliseq_intermeds`; the bigWig below is written either way. `*.covered.*` is the same track with bins that had no reads in either fraction dropped.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/bigwig/{EL_ratio,RT_index}/{raw,smooth}/`
  - `*.bigWig`: the tracks above, for genome browsers.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/domains/`
  - `*.RT_domains.bed`: domains of constant replication timing with their segment means, plus one BED per class (`*.early.bed`, `*.late.bed` and, with three-way classification, `*.mid.bed`).
  - `*.RT_domains.qc.txt`, `*.RT_domains.plots.pdf`: segmentation summary and diagnostic plots.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/EL_repliseq/gene_classification/`
  - `*.gene_RT_class.tsv`: per-gene read density in each fraction and the class called from it, plus one BED per class.
  - `*.gene_RT_class.qc.txt`, `*.gene_RT_class.plots.pdf`, `*.summary`: class counts, diagnostic plots and the featureCounts summary.

</details>

For `Repli-seq` samples with `early`/`late` fractions, reads are counted per genomic window across
every biological replicate, normalized, combined and turned into a log2(early/late) replication-timing
track. A sample with three or more fractions also gets a replication-timing index track, the
weighted-mean fraction per bin rescaled from 0 (earliest) to 1 (latest), which unlike the ratio uses
every fraction. The covered track is segmented into domains of constant timing, and genes are
classified by the fraction with the highest read density over their gene body. See the
[Repli-seq analysis options](https://crepas.grothlab.workers.dev/parameters/#repliseq-analysis-options)
for the parameters controlling each step.

### High-resolution Repli-seq

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/hr_repliseq/counts/`
  - `*.counts.tsv`: raw read counts per genomic window across every fraction. Only saved with `--save_repliseq_intermeds`.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/hr_repliseq/array/`
  - `*.hr_array.csv`: the Repli-seq array. One row per genomic bin, indexed by `chrom,start,end`, and one column per S-phase fraction holding the percentage of that bin replicated in it, so each row sums to 100. This is the matrix the heatmaps are drawn from.
  - `*.hr_array.qc.txt`: which normalization was applied, how many bins the G1 control did not cover, and per-fraction statistics.
- `<aligner>/mergedLibrary/<allocation_method>/Repli-seq/hr_repliseq/features/`
  - `*.hr_IZ.bed`, `*.hr_TTR.bed`, `*.hr_termination.bed`, `*.hr_CTR.bed`: initiation zones, timing transition regions, termination sites and late constant-timing regions, each with the S-phase fraction it replicates in. `hr_TTR.bed` carries a fifth column with the direction of the transition.
  - `*.hr_breakage.{overlap,disjoint,flanked}.bed`: breakages under each reading of how they relate to transition regions.
  - `*.hr_partition.{overlap,disjoint,flanked}.bed`: the same features resolved so that every analysed bin belongs to exactly one class, one file per reading. Genome-fraction percentages should be read from these rather than from the raw calls, which overlap.
  - `*.hr_TTR.speed.tsv`: fork speed within each transition region, in kb/min, with the fractions it traverses and how many breakages were stitched over.
  - `*.hr_cluster_rank.tsv`: the S-phase fraction of the cluster centroid each bin was assigned to, one row per analysed bin. This is the profile every feature is read off, and what the example-feature pages plot.
  - `*.hr_features.qc.txt`: counts, bp and genome fractions for the raw calls and for all three partitions, plus the fork-speed quartiles.
  - `*.hr_repliseq.plots.pdf`: feature summary, genome coverage under each partition, the fork-speed distribution, pages of example features (one randomly drawn instance of each feature shape, its rank profile over the heatmap of the same bins), and one Repli-seq heatmap per chromosome with the early/late track above it when the sample also has one. Bins removed when building the array (e.g. not covered by the G1 control) are shown as grey gaps in the heatmap and as breaks in the early/late track.
  - `*_mqc.png`: the heatmap of one chromosome, for the MultiQC report.

</details>

For `Repli-seq` samples with `S1`..`S16` fractions, the pipeline builds a Gaussian-smoothed,
column-scaled array and reads it for the replication features described in
[Zhao, Sasaki & Gilbert (2020)](https://doi.org/10.1186/s13059-020-01983-8). A `G1` fraction, if
present, is used to drop bins it does not cover rather than becoming a row of the array.

### Peak calling

The peak callers are chosen with `--peak_callers` (default `macs3`), as a comma-separated list such as `--peak_callers macs3,epic2`. Each one writes its results under `<aligner>/mergedLibrary/<EXP_TYPE>/<PEAK_CALLER>/`. For samples downsampled with `--downsampling_method`, a `downsampled/` directory is added after `<EXP_TYPE>`; with a multimapper allocation method other than Chromap's, a directory named after it is added after `mergedLibrary/`. `<PEAK_TYPE>` below is `narrow_peak` with `--narrow_peak` and `broad_peak` otherwise.

For MACS3, epic2, Genrich, MACE, SEACR and LanceOtron, [HOMER annotatePeaks.pl](http://homer.ucsd.edu/homer/ngs/annotation.html) annotates the peaks relative to the genomic features in the `--gtf` file. The [FRiP score](https://genome.cshlp.org/content/22/9/1813.full.pdf+html), peak count and peak-to-gene feature ratios of these callers are added to the MultiQC report, each caller in its own section. Annotation is switched off by `--skip_peak_annotation`, and the QC plots of the peaks and their annotation by `--skip_peak_qc`.

![MultiQC - MACS3 total peak count plot](images/mqc_macs3_peak_count_plot.png)

![MultiQC - HOMER annotatePeaks peak-to-gene feature ratio plot](images/mqc_annotatePeaks_feature_percentage_plot.png)

![MultiQC - MACS3 peaks FRiP score plot](images/mqc_frip_score_plot.png)

#### MACS3

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/macs3/<PEAK_TYPE>/`
  - `*.peaks.broadPeak` or `*.peaks.narrowPeak`, `*.peaks.gappedPeak`, `*.peaks.xls`, `*.summits.bed`: MACS3 output files. Which ones are written depends on whether MACS3 is run in narrow or broad mode.
  - `*.treat_pileup.bdg`, `*.control_lambda.bdg`: MACS3 pileup tracks, with `--save_macs_pileup` (default).
  - `*.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation file.
- `<aligner>/mergedLibrary/<EXP_TYPE>/macs3/<PEAK_TYPE>/bdgcmp/`
  - `*.bdgcmp.bw`: fold-enrichment track (`macs3 bdgcmp --method FE`). The intermediate bedGraph and BED files are kept with `--save_macs_bdgcmp_intermeds`.
- `<aligner>/mergedLibrary/<EXP_TYPE>/macs3/<PEAK_TYPE>/qc/`
  - `*.macs3_peak_qc.plots.pdf`, `*.macs3_peak_qc.summary.txt`: QC plots and summary statistics of the fold enrichment, p-value, q-value and length of the peaks, per sample.
  - `*.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[MACS3](https://github.com/macs3-project/MACS) is one of the most popular peak-calling algorithms for ChIP-seq data. By default, the peaks are called with the MACS3 `--broad` parameter; provide `--narrow_peak` to call narrow peaks instead. See [MACS3 outputs](https://github.com/macs3-project/MACS/blob/master/docs/callpeak.md#output-files) for a description of the files. Narrow and broad peaks can both be called without redoing the earlier steps: if you already have broad peaks, add `--narrow_peak -resume` to the command you used to run the pipeline. This only works if the `work/` directory of that run still exists.

#### epic2

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/epic2/<PEAK_TYPE>/`
  - `*.epic2.bed`: epic2 output, with a header line and the columns `Chromosome`, `Start`, `End`, `PValue`, `Score`, `Strand`, `ChIPCount`, `InputCount`, `FDR` and `log2FoldChange`.
  - `*.epic2.diffusePeak`: the same domains in HOMER-compatible order: chrom, start, end, name (`peak_N`), score, strand, `PValue`, `ChIPCount`, `InputCount`, `FDR`, `log2FoldChange`. This file is used for annotation, FRiP scores and the downstream steps.
  - `*.epic2.broadPeak`: the same domains in [ENCODE broadPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format13) format, as written by MACS3: chrom, start, end, name (`peak_N`), score, strand, signalValue (fold enrichment), pValue (-log10 p-value) and qValue (-log10 FDR).
  - `*.epic2.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation file.
- `<aligner>/mergedLibrary/<EXP_TYPE>/epic2/<PEAK_TYPE>/qc/`
  - `*.epic2.peaks.qc.plots.pdf`, `*.epic2.peaks.qc.summary.txt`: QC plots and summary statistics of the fold enrichment, p-value, q-value and length of the domains, per sample.
  - `*.epic2.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[epic2](https://github.com/biocore-ntnu/epic2) is an ultrafast reimplementation of [SICER](https://doi.org/10.1093/bioinformatics/btp340), for diffuse domains such as broad histone marks. The bin size and FDR cutoff are set by `--epic2_binsize` and `--epic2_fdr`. epic2 reports raw p-values and FDRs; the broadPeak file converts them to -log10 values, and its log2 fold change to fold enrichment, so that the QC plots are on the same scales as the MACS3 ones.

#### Genrich

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/genrich/<PEAK_TYPE>/`
  - `*.genrich.narrowPeak` or `*.genrich.broadPeak`: Genrich peaks, in ENCODE narrowPeak format. In broad mode the file is only renamed to `.broadPeak`; its columns stay those of a narrowPeak file.
  - `*.genrich.pileup.bedGraph`, `*.genrich.pvalues.bedGraph`, `*.genrich.intervals.bed`: pileups, p-values and the intervals of the significant regions, with `--save_genrich_pileup`, `--save_genrich_pvalues` and `--save_genrich_intervals` (all on by default).
  - `*.nsorted.bam`: the name-sorted BAM files that Genrich reads.
  - `*.genrich.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation file.
- `<aligner>/mergedLibrary/<EXP_TYPE>/genrich/<PEAK_TYPE>/qc/`
  - `*.genrich.peaks.qc.plots.pdf`, `*.genrich.peaks.qc.summary.txt`: QC plots and summary statistics of the area under the curve (the signalValue column), p-value, q-value and length of the peaks, per sample.
  - `*.genrich.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[Genrich](https://github.com/jsh58/Genrich) calls peaks from all replicates of a sample at once, leaving out the blacklisted regions, and runs in its ATAC-seq mode for ATAC-seq samples. The cutoff is a p-value or q-value (`--peak_cutoff_method`), set by `--narrow_cutoff` or `--broad_cutoff`; the maximum gap between significant sites is `--genrich_narrow_gap` or `--genrich_broad_gap`.

#### SEACR

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/SEACR/`
  - `*.<BIN_SIZE>.<NORM>[.map].stringent.bed` (or `.relaxed.bed`, depending on `--seacr_stringency`): SEACR peaks, one file per bin size (`--coverage_bin_size` and 1) and normalisation (`raw`, `rpm`, and `srpm` and `cisrpm` when they are made).
  - `*.seacr.<BIN_SIZE>.<NORM>.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation files.
- `<aligner>/mergedLibrary/<EXP_TYPE>/SEACR/qc/`
  - `*.seacr.<BIN_SIZE>.<NORM>.peaks.qc.plots.pdf`, `*.seacr.<BIN_SIZE>.<NORM>.peaks.qc.summary.txt`: QC plots and summary statistics of the total signal, maximum signal and length of the peaks, per sample.
  - `*.seacr.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[SEACR](https://github.com/FredHutch/SEACR) calls peaks in CUT&RUN and CUT&Tag data as blocks of contiguous signal. It runs at two bin sizes: on the coverage tracks, at `--coverage_bin_size`, and on 1 bp coverage of the BAM files (`bedtools genomecov`, of paired-end fragments or of single-end reads extended to `--fragment_size`), scaled by the factor of each normalisation of the coverage tracks.

#### MACE

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/mace/`
  - `*.mace.border_pair.peak`: MACE peaks (paired borders). This file is used for annotation, FRiP scores and the downstream steps.
  - `*.mace.border.bed`, `*.mace.border_cluster.bed`, `*.mace.border_pair.bed`, `*.mace.border_pair_elite.bed`: the detected borders, border clusters and border pairs.
  - `*.bw`: forward and reverse strand signal tracks. The WIG files they are made from are kept with `--save_mace_intermeds`.
  - `*.mace.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation file.
- `<aligner>/mergedLibrary/<EXP_TYPE>/mace/qc/`
  - `*.mace.peaks.qc.plots.pdf`, `*.mace.peaks.qc.summary.txt`: QC plots and summary statistics of the p-value and length of the peaks, per sample.
  - `*.mace.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[MACE](https://github.com/tanglab/MACE) (Model-based Analysis of ChIP-exo) calls peaks in ChIP-exo data from the borders of the protein-DNA crosslinks on each strand. It runs on the pooled replicates of each IP sample. MACE has no input control option, so input controls are not given to it. Its options are the `--mace_*` parameters.

#### LanceOtron

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/lanceotron/`
  - `*.lanceotron.narrowPeak`: LanceOtron peaks with an overall peak score of at least `--lanceotron_score_cutoff`. The score column is the overall peak score × 1000, signalValue the enrichment score, pValue the -log10 p-value against the input control (or against the chromosome, for IPs without a control), and the summit the position of maximum coverage. This file is used for annotation, FRiP scores and the downstream steps.
  - `*.lanceotron.tsv`: LanceOtron's own table for the same peaks, with all its scores and p-values.
  - `*.lanceotron.peaks.annotatePeaks.txt`: HOMER peak-to-gene annotation file.
- `<aligner>/mergedLibrary/<EXP_TYPE>/lanceotron/bigwig/`
  - `*.lanceotron.1bp.rpkm.bigWig`: the 1 bp coverage tracks LanceOtron is run on, with `--save_lanceotron_bigwig`.
- `<aligner>/mergedLibrary/<EXP_TYPE>/lanceotron/qc/`
  - `*.lanceotron.peaks.qc.plots.pdf`, `*.lanceotron.peaks.qc.summary.txt`: QC plots and summary statistics of the overall, shape and enrichment scores, p-value and length of the peaks, per sample.
  - `*.lanceotron.homer_annotatePeaks.plots.pdf`: QC plots for peak-to-gene feature annotation.
  - `*.FRiP_mqc.tsv`, `*.peak_count_mqc.tsv`, `*.summary_mqc.tsv`: MultiQC custom-content files for FRiP score, peak count and peak-to-gene ratios.

</details>

[LanceOtron](https://github.com/LHentges/LanceOtron) finds candidate peaks in a coverage track and scores each one with a convolutional neural network, for its shape and its enrichment over the local background. Because it scores the shape of the signal, it runs on its own 1 bp coverage track of each BAM file (deepTools `bamCoverage --binSize 1 --normalizeUsing RPKM`, with reads extended by `--coverage_extend_reads`), not on the binned coverage tracks. IPs with an input control are called with `lanceotron callPeaksInput`, which adds a p-value against the control; IPs without one with `lanceotron callPeaks`. Peaks are then kept when their overall peak score is at least `--lanceotron_score_cutoff` (default 0.5, as in the LanceOtron paper); this is a separate step, so the cutoff can be changed with `-resume` without running LanceOtron again. `--lanceotron_threshold` and `--lanceotron_window` set how candidate regions are selected; lower them if LanceOtron finds no candidates. LanceOtron runs on the CPU and needs no GPU. It skips chromosomes whose names contain `_` or start with `chrUn`, and `chrM`.

#### EDD

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/edd/`
  - `*_peaks.bed`: enriched domains.
  - `*_bin_score.bedgraph`, `*_log_ratio*.bedgraph`: bin scores and log ratios of IP over input.
  - `*.log`: EDD log.

</details>

[EDD](https://github.com/CollasLab/edd) (Enriched Domain Detector) finds very broad domains, such as nuclear lamina-associated domains, from an IP and its input. The bin size and gap penalty are estimated from the data unless they are given with `--edd_bin_size` and `--edd_gap_penalty`; `--edd_num_trials` and `--edd_fdr` set the Monte Carlo trials and the FDR cutoff. The settings of EDD's configuration file are set with `--edd_max_ci_value`, `--edd_required_fraction_of_informative_bins`, `--edd_p_hat_ci_method` and `--edd_log_ratio_bin_size`. A sample is skipped when EDD cannot find a bin size with enough informative bins for it; lowering `--edd_required_fraction_of_informative_bins` or raising `--edd_max_ci_value` can let it run.

#### DANPOS2

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/danpos2/<dpeak|dpos|dregion|dtriple>/`
  - `result/pooled/*.wig`: smoothed signal tracks of the pooled replicates.
  - `result/pooled/*.peaks.xls` (`dpeak`), `*.positions.xls` (`dpos`), `*.regions.xls` and `*.refregions.xls` (`dregion`, `dtriple`): peaks, nucleosome positions or regions.
  - `*.integrative.xls`, `result/diff/*`: integrative tables and differential results, when there is more than one sample to compare.
- `<aligner>/mergedLibrary/<EXP_TYPE>/danpos2/flTsfds/`
  - `*.flTsfds.bam`: the BAM files without scaffolds that DANPOS2 reads.

</details>

[DANPOS2](https://sites.google.com/site/danposdoc/) analyses nucleosome-resolution data such as MNase-seq. The four `--peak_callers` values run its four functions: `dpeak` for peaks, `dpos` for nucleosome positions, `dregion` for enriched regions and `dtriple` for all three.

#### Consenrich and ROCCO

<details markdown="1">
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<EXP_TYPE>/consenrich/`
  - `*consenrich_output.tsv`: consensus signal estimated from all replicates of a sample.
  - `*consenrich_signal_track*.bw`, `*consenrich_residuals_track*.bw`, `*consenrich_eratio_track*.bw`: the consensus signal, its residuals and its error ratio as bigWig tracks.
  - `*.tsv.gz`, `*.json`, `*.npz`: gain logs, the arguments Consenrich was run with, and the signal matrix.
- `<aligner>/mergedLibrary/<EXP_TYPE>/consenrich/rocco/`
  - `*.rocco.bed`, `*.narrowPeak`: consensus peaks called by ROCCO from the Consenrich signal.
  - `*.counts.tsv`, `*.mps`: counts in the peaks and the optimisation model.

</details>

[Consenrich](https://github.com/nolan-h-hamilton/Consenrich) combines the signal of the replicates of each sample into one consensus track, and [ROCCO](https://github.com/nolan-h-hamilton/ROCCO) calls consensus peaks from it (extra options with `--rocco_params`).

#### DeNOPA

`denopa` is accepted by `--peak_callers` but is currently not supported.

### Create and quantify consensus set of peaks

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/macs3/<PEAK_TYPE>/consensus/<ANTIBODY>/`
  - `*.bed`: Consensus peak-set across all samples in BED format.
  - `*.saf`: Consensus peak-set across all samples in SAF format. Required by featureCounts for read quantification.
  - `*.featureCounts.txt`: Read counts across all samples relative to consensus peak-set.
  - `*.annotatePeaks.txt`: HOMER peak-to-gene annotation file for consensus peaks.
  - `*.boolean.annotatePeaks.txt`: Spreadsheet representation of consensus peak-set across samples **with** gene annotation columns. The columns from individual peak files are included in this file along with the ability to filter peaks based on their presence or absence in multiple replicates/conditions.
  - `*.boolean.txt`: Spreadsheet representation of consensus peak-set across samples **without** gene annotation columns. Same as file above but without annotation columns.
  - `*.boolean.intersect.plot.pdf`, `*.boolean.intersect.txt`: [UpSetR](https://cran.r-project.org/web/packages/UpSetR/README.html) files to illustrate peak intersection.

</details>

In order to perform the differential binding analysis we need to be able to carry out the read quantification for the same intervals across **all** of the samples in the experiment. To this end, the individual peak-sets called per sample have to be merged together in order to create a consensus set of peaks.

Using the consensus peaks it is possible to assess the degree of overlap between the peaks from a set of samples e.g. _Which consensus peaks contain peaks that are common/unique to a given set of samples?_. This may be useful for downstream filtering of peaks based on whether they are called in multiple replicates/conditions. Please note that it is possible for a consensus peak to contain multiple peaks from the same sample. Unfortunately, this is sample-dependent but the files generated by the pipeline do have columns that report such instances and allow you to factor them into any further analysis.

![R - UpSetR peak intersection plot](images/r_upsetr_intersect_plot.png)

By default, the peak-sets are not filtered, therefore, the consensus peaks will be generated across the union set of peaks from all samples. However, you can increment the `--consensus_min_replicates_per_sample` parameter appropriately if you are confident you have good reproducibility amongst your replicates to create a "reproducible" set of consensus of peaks.

The [featureCounts](http://bioinf.wehi.edu.au/featureCounts/) tool is used to count the number of reads relative to the consensus peak-set across all of the samples. This essentially generates a file containing a matrix where the rows represent the consensus intervals, the columns represent all of the samples in the experiment, and the values represent the raw read counts.

![MultiQC - featureCounts consensus peak read assignment plot](images/mqc_featureCounts_assignment_plot.png)

### Read counting and differential binding analysis

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/macs3/<PEAK_TYPE>/consensus/<ANTIBODY>/deseq2/`
  - `*.sample.dists.txt`: Spreadsheet containing sample-to-sample distance across each consensus peak.
  - `*.plots.pdf`: File containing PCA and hierarchical clustering plots.
  - `*.dds.RData`: File containing R `DESeqDataSet` object generated by DESeq2, with either
    an rlog or vst `assay` storing the variance-stabilised data.
  - `*.rds`: Alternative version of the RData file suitable for
    `readRDS` to give user control of the eventual object name.
  - `*pca.vals.txt`: Matrix of values for the first 2 principal components.
  - `R_sessionInfo.log`: File containing information about R, the OS and attached or loaded packages.
  - `<aligner>/mergedLibrary/macs3/<PEAK_TYPE>/consensus/<ANTIBODY>/sizeFactors/`
  - `*.txt`, `*.RData`: Files containing DESeq2 sizeFactors per sample.

</details>

[DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) is more commonly used to perform differential expression analysis for RNA-seq datasets. However, it can also be used for ChIP-seq differential binding analysis, in which case you can imagine that instead of counts per gene for RNA-seq data we now have counts per bound region.

**This pipeline uses a standardised DESeq2 analysis script to get an idea of the reproducibility within the experiment, and to assess the overall differential binding. Please note that this will not suit every experimental design, and if there are other problems with the experiment then it may not work as well as expected.**

For larger experiments, it is recommended to use the `vst` transformation instead of the `rlog` option. This is the default behaviour and can be controlled with the `--deseq2_vst` parameter. See [DESeq2 docs](http://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#data-transformations-and-visualization) for a more detailed explanation.

![MultiQC - DESeq2 PCA plot](images/mqc_deseq2_pca_plot.png)

![MultiQC - DESeq2 sample similarity plot](images/mqc_deseq2_sample_similarity_plot.png)

## ENCODE-ChIP-seq-pipeline-like analysis

### Name-sorting BAM files

BAM files are name-sorted with SAMtools.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/1_nsort/`
  - `*.nsorted.bam`: Name-sorted BAM files.
  - `*.nsorted.bam.bai`: Index for name-sorted BAM files.
  </details>

### Converting BAM files to BEDPE format

Name-sorted BAM files are converted to BED format with [BEDTools bamtobed](https://bedtools.readthedocs.io/en/latest/content/tools/bamtobed.html).

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/2_bamtobed/`
  - `*.bed`: BED files generated from the name-sorted BAM files.
  </details>

### Converting BED files to tagAlign format

BED/BEDPE files are converted to tagAlign format using awk-based transformations following the ENCODE-style approach.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/3_bed_to_tagalign/`
  - `*.tagAlign`: tagAlign files generated from BED/BEDPE files.
  </details>

### Generating self-pseudoreplicates

For IP samples, tagAlign files are shuffled and split into two self-pseudoreplicates.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/4_self_pseudoreps/`
  - `*spr1.tagAlign`: First self-pseudoreplicate.
  - `*spr2.tagAlign`: Second self-pseudoreplicate.
  </details>

### Pooling tagAlign files

Replicates and pseudoreplicates are pooled as required for downstream SPP and IDR analyses.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/5_pooled/`
  - `*.pooled.tagAlign`: Pooled tagAlign files.
  </details>

### Calling peaks with SPP

Peaks are called with phantompeakqualtools (SPP). This step also generates cross-correlation QC metrics.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/6_spp/`
  - `*.ccscores`: Strand cross-correlation scores.
  - `*.pdf`: SPP QC plots.
  - `*.Rdata`: SPP R workspace output.
  - `*.narrowPeak.gz`: Compressed narrow peaks (when generated by SPP).
  - `*.regionPeak.gz`: Compressed region peaks (when generated by SPP).
  </details>

### Filtering SPP peaks

SPP peaks are filtered by blacklist regions and canonical chromosomes, and peak scores are capped at the configured maximum score.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/6_spp/`
  - `*.narrowPeak`, `*.broadPeak`, `*.bed`: Filtered peak files for the selected peak type.
  </details>

### IDR analysis

IDR is run on replicate/pseudoreplicate comparisons following ENCODE-style pairing logic.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/7_idr/<idr_pair_type>/`
  - `*.idrValues.txt`: IDR values and ranked peaks.
  - `*.log.txt`: IDR log output.
  - `*.png`: IDR diagnostic plot.
  </details>

### Filtering IDR peaks

IDR outputs are thresholded and then filtered with the same blacklist/chromosome logic used for SPP peaks.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/7_idr/<idr_pair_type>/`
  - `*.narrowPeak`, `*.broadPeak`, `*.bed`: IDR-filtered peak files.
  </details>

### Naive overlap (alternative to IDR)

As an alternative to IDR (particularly useful for broad marks), peaks can be filtered by reciprocal overlap thresholding.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/<exp_type>/<downsampled>/encode3_pipeline/7_naive_overlap/<idr_pair_type>/`
  - `*.narrowPeak`, `*.broadPeak`, `*.bed`: Overlap-thresholded peak files.
  </details>

## Partition, bias and replication fork directionality analysis

### Splitting of alignments by strand

SCAR-seq BAM files are split by strand based on the corresponding `strandedness` field in the input samplesheet.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/SCAR-seq/1_split_by_strand/`
  - `*.forward.bam`: Forward strand alignments.
  - `*.forward.bam.bai`: Index for forward strand alignments.
  - `*.reverse.bam`: Reverse strand alignments.
  - `*.reverse.bam.bai`: Index for reverse strand alignments.
  </details>

### Genome-wide coverage per strand

Genome-wide coverage in BEDGRAPH format is generated for the forward and reverse strand alignments.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/SCAR-seq/2_genomecov/`
  - `*.forward.genomecov.bdg`: Forward strand coverage in bedGraph format.
  - `*.forward.genomecov.bw`: Forward strand coverage in bigWig format.
  - `*.reverse.genomecov.bdg`: Reverse strand coverage in bedGraph format.
  - `*.reverse.genomecov.bw`: Reverse strand coverage in bigWig format.

</details>

### Average coverage over windows

Then, the average coverage score (from the bigWigs) over each genomic window is calculated.

First, non-overlapping genomic windows are generated. The size of the windows is determined with the `--scar_window_size` parameter. To be able to later parallelize the calculation of the average coverage, the genomic windows are split by chromosome.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/SCAR-seq/7_bwaob/`
  - `*.forward.bwaob.bed`: Average coverage over windows for the forward strand.
  - `*.reverse.bwaob.bed`: Average coverage over windows for the reverse strand.

</details>

### Normalization of the average coverage

The window coverage of each library is normalized so that it adds up to one million over all windows of both strands: one pseudocount is added to every window of each strand, and the values are divided by the total (`PARTITION_LIBRARY_SIZE`). The sample and its stranded input are then on the same scale, whatever their sequencing depth.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/SCAR-seq/3_bwaob/` (with `--save_partition_intermeds`)
  - `*.library_size.txt`: the total that the windows of a library are divided by.

</details>

### Correction for the stranded input signal

Samples with a stranded input are corrected for it in two ways, and each correction gives its own partitions, tables and plots:

- Subtraction (`*.smi.*` files): the normalized input is subtracted from the normalized sample in each window and strand, with the sample's normalized pseudocount as the lowest value.
- Ratio (`*.soi.*` files, `PARTITION_SIGNAL_OVER_INPUT`): the normalized sample is divided by the normalized input in each window and strand. A pseudocount is added to the input, so that windows with little input coverage do not give huge ratios. It is set with `--partition_ratio_pseudocount` relative to the mean normalized value of a window (default 0.5, half the mean).

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/SCAR-seq/4_soi/`
  - `*.soi.tab`: the sample to input ratio of each window, per strand.

</details>

### Partition formulas

The partitions are computed per window from these values:

- $w$: a window of `--partition_window_size` bp (default 1000), and $W$ the number of windows in the genome.
- $d$: a strand, forward ($F$) or reverse ($R$).
- $c_{x,d}(w)$: the coverage of library $x$ on strand $d$, summed over the base pairs of window $w$ (`*.bwaob.*` files). The library $x$ is the sample ($s$) or its stranded input ($i$). Single-end reads are extended to `--partition_fragment_size` bp (default 250) and paired-end reads cover their whole fragment, so one read adds about one fragment length to the sum.

**Normalization.** One pseudocount is added to every window and strand, and the values are divided by the library size $L_x$, so that the normalized values of a library add up to one million:

$$L_x = \sum_{w=1}^{W} \sum_{d \in \{F,R\}} \left( c_{x,d}(w) + 1 \right)$$

$$n_{x,d}(w) = 10^6 \times \frac{c_{x,d}(w) + 1}{L_x}$$

The mean of $n_{x,d}(w)$ over all windows and both strands is $10^6 / 2W$, whatever the depth of the library.

**Partition** of the sample, and **stranded input partition** of the input, from their own normalized values:

$$P_s(w) = \frac{n_{s,F}(w) - n_{s,R}(w)}{n_{s,F}(w) + n_{s,R}(w)} \qquad P_i(w) = \frac{n_{i,F}(w) - n_{i,R}(w)}{n_{i,F}(w) + n_{i,R}(w)}$$

$L_x$ cancels out, so these do not depend on the normalization: $P_s(w) = \frac{c_{s,F}(w) - c_{s,R}(w)}{c_{s,F}(w) + c_{s,R}(w) + 2}$.

**Input-corrected partition by subtraction** (`*.smi.*`). The normalized input is subtracted from the normalized sample on each strand, with the normalized pseudocount of the sample, $10^6 / L_s$, as the lowest value:

$$m_d(w) = \max\left( n_{s,d}(w) - n_{i,d}(w),\ \frac{10^6}{L_s} \right)$$

$$P_{\text{smi}}(w) = \frac{m_F(w) - m_R(w)}{m_F(w) + m_R(w)}$$

**Input-corrected partition by ratio** (`*.soi.*`). The normalized sample is divided by the normalized input plus a pseudocount $k$ on each strand. $k$ is `--partition_ratio_pseudocount` ($\kappa$, default 0.5) times the mean normalized value of a window and strand:

$$k = \kappa \times \frac{10^6}{2W}$$

$$r_d(w) = \frac{n_{s,d}(w)}{n_{i,d}(w) + k}$$

$$P_{\text{soi}}(w) = \frac{r_F(w) - r_R(w)}{r_F(w) + r_R(w)}$$

If the input has the same coverage on both strands ($n_{i,F}(w) = n_{i,R}(w)$), $P_{\text{soi}}(w) = P_s(w)$.

For OK-seq, the replication fork directionality is computed like the partition with the strands swapped: $\text{RFD}(w) = \frac{n_{R}(w) - n_{F}(w)}{n_{R}(w) + n_{F}(w)}$.

**Smoothing.** Each partition (or RFD) is averaged over the window and the $r$ = `--smooth_radius` (default 30) windows on each side, on the same chromosome:

$$\bar{P}(w) = \frac{1}{2r + 1} \sum_{j = w - r}^{w + r} P(j)$$

The $r$ windows at each end of a chromosome have no smoothed value (`NA`).

**Tables and filters.** The partition tables (`6_collect/*.collect.tsv`, without a header line) have one row per window, with the coordinates in columns 1 to 3 and then: the coverage $c_{F}(w)$ and $c_{R}(w)$ of the sample, or of the input for the stranded input partition (columns 4 and 5, `fwd_counts` and `rev_counts` in the plot scripts); the normalized values $n_{x,F}$ and $n_{x,R}$, or $m_F$ and $m_R$ for the subtraction-corrected partition (columns 6 and 7, `fwd_RPM` and `rev_RPM`; the ratio-corrected tables have the sample's $n_{s,F}$ and $n_{s,R}$ here, not the ratios); the partition $P(w)$ (column 8, `RFD_raw`); and the smoothed partition $\bar{P}(w)$ (column 9, `RFD_smooth`). The `*.flT_by_counts.*` tables keep the windows with $c_{F}(w) > 0$ or $c_{R}(w) > 0$. The plots and the OK-seq initiation zone calling use the windows where `fwd_RPM` + `rev_RPM` $\geq$ `--partition_rpm_cutoff` (default 0.3).

### Partition and RFD plots around initiation zones

Partition (SCAR-seq, eSPAN) and RFD (OK-seq) values are plotted around initiation zones, and the samples are compared with each other. The plots are made by `partition_or_rfd_plot.R` (`PARTITION_OR_RFD_PLOT`), in three kinds of runs:

- OK-seq: one run per sample, of its RFD around the initiation zones called from it (`7_rfd_to_iz/`).
- SCAR-seq and eSPAN, one run per sample: its partitions, and when it has an input control also its stranded input and input-corrected partitions, together with the RFD table given with `--okseq_rfd_file`, around the initiation zones of `--initiation_zones`.
  A sample with an input control has a second run (`*.soi.*` files), with the ratio-corrected partitions in place of the input-subtracted ones (see [Correction for the stranded input signal](#correction-for-the-stranded-input-signal)); the per-antibody runs below are made in the same two versions.
- SCAR-seq and eSPAN, one run per antibody with all its samples (`<exp_type>_<antibody>`), unless `--skip_partition_group_plot` is set. The tests between samples are only made in these runs, and between several RFD tables, since they need at least two samples of the same kind.

All plots use the windows within `--partition_plot_range` kb (default 100) of the initiation zone centres, after discarding initiation zones within `--partition_iz_rm_overlap_range` kb of each other and leaving out windows below `--partition_rpm_cutoff` RPM and blacklisted windows. Partition types (partition, input-corrected, stranded input) are shown as separate facets.

The example figures below are from mouse (mm39) SCAR-seq H3K27me3 of two clones (410 and 439), each at 0 and 8 h (one replicate, with stranded inputs), plotted with two versions of an OK-seq RFD table, with and without the final `flTbl` filtering, around 2249 initiation zones.

<details markdown="1" open>
    <summary>Output files</summary>

- `<aligner>/mergedLibrary/[<multimapper>/]<exp_type>/[downsampled/]7_plots/[bRep_average/]<id>/`, where `<id>` is the sample, or `<exp_type>_<antibody>` for the runs per antibody. The file names start with the name of the plotted table, ending in `.partition` or `.RFD`.
  - Profile plots (`profile/`), partition or RFD against the distance from the initiation zone centre, one line per sample. When partitions are plotted, the RFD tables are drawn in grey in every facet, with a different line type each. The distance of each bin is counted from the bin that contains the initiation zone, so that every initiation zone contributes to every point of the profile (`--align_dist_to_bins`).
    - `*_plot_raw.{pdf,png}`: mean of the raw values across initiation zones.

      ![Profile plot of the mean raw partition and RFD values](images/partition_rfd_profile_raw.png)

    - `*_plot_smoothed.{pdf,png}`: mean of the smoothed values across initiation zones.

      ![Profile plot of the mean smoothed partition and RFD values](images/partition_rfd_profile_smoothed.png)

    - `*_plot_raw.sd.{pdf,png}` and `*_plot_smoothed.sd.{pdf,png}`: the same, with a ribbon of +/- 1 SD across initiation zones. The ribbon shows how much the initiation zones vary, not the uncertainty of the mean, so overlapping ribbons do not mean that two samples are alike.

      ![Profile plot of the mean raw values with the SD ribbon](images/partition_rfd_profile_raw_sd.png)

      ![Profile plot of the mean smoothed values with the SD ribbon](images/partition_rfd_profile_smoothed_sd.png)

    - `*_plot_raw.iqr.{pdf,png}` and `*_plot_smoothed.iqr.{pdf,png}` (`quantile/`): median line with the interquartile range across initiation zones, which describes bounded and skewed values better than the SD. With few reads per window, raw values are often close to -1 or 1, so the raw interquartile range mostly shows counting noise, as in the input-corrected facet below.

      ![Profile plot of the median raw values with the interquartile range](images/partition_rfd_profile_raw_iqr.png)

      ![Profile plot of the median smoothed values with the interquartile range](images/partition_rfd_profile_smoothed_iqr.png)

    - `*_plot_smoothed.gam.{pdf,png}`: GAM fit of the mean smoothed values.

      ![GAM fit of the mean smoothed partition and RFD values](images/partition_rfd_profile_smoothed_gam.png)

    - `*_mean_values.tsv` (`profile/`) and `*_quantile_values.tsv` (`quantile/`): the plotted means and SDs, and medians and quartiles, per sample and distance.

  - Pooled profiles (`pooled/`). The mean profiles described above shrink when a sample has fewer reads, because the smoothing counts windows without reads as 0, so they should not be used to compare samples sequenced to different depths. Instead, the pooled profiles sum the coverage of all initiation zones in each distance bin (5 kb by default) and compute one partition (or RFD) from the sums. Their shape does not depend on depth and lower depth only widens the 95% confidence interval (bootstrap over the initiation zones).
    - `*_plot_pooled.{pdf,png}`: one facet per partition type, with the RFD tables in grey. In the input-corrected facet, each sample's pooled coverage is corrected with that of its stranded input, by subtraction in the `*.smi.*` plots and by ratio in the `*.soi.*` plots. Bins where a subtracted strand goes below 0 are left empty: this is common for marks depleted around the initiation zones, such as H3K27me3, for which the input ratio is the better correction.
    - `*_pooled_values.tsv`: per sample, partition type and bin, the pooled partition or RFD (`value`), its confidence interval, the pooled forward and reverse coverage, and the number of initiation zones with reads.
    - `*_pooled_amplitudes.tsv`: per sample and partition type, the amplitude, (downstream - upstream) / 2, with its confidence interval, from the windows on each side of the initiation zones (as in the violin plots).

  - `*.scatter_plot.{pdf,png}` (`scatter/`): smoothed RFD against smoothed partition per window, with a linear fit and the Spearman correlation, one panel per partition sample and type (`<prefix>.<rfd_name>.scatter_plot.*` when there are several RFD tables).

    ![Scatter plots of RFD against partition per window](images/partition_rfd_scatter.png)

  - Violin plots (`violin/`) of one value per initiation zone and sample:
    - `*_violin_plot_raw.{pdf,png}`: partition and RFD values change sign across an initiation zone, so each initiation zone gets (mean downstream - mean upstream raw value) / 2, from the windows on each side within the plotted range (windows overlapping the initiation zone left out). Each violin has a median line and a box plot. The RFD tables are in a subplot of their own, on the same y scale. Every pair of partition samples (within each type) and every pair of RFD tables is compared with a paired test over the initiation zones, shown as brackets with stars (`ns`, `*` p <= 0.05, `**` p <= 0.01, `***` p <= 0.001, `****` p <= 0.0001, Holm-adjusted over the pairs). The test is the Wilcoxon signed-rank test, or a test of the mean paired difference with a Newey-West standard error with `--violin_test newey_west` in the module's `ext.args`, which allows for correlation between neighbouring initiation zones. With thousands of initiation zones even small differences are significant, so read the stars together with the differences in `*_violin_stats.tsv`: the two OK-seq tables below differ by only 0.0025 (median paired difference), yet with p < 1e-100.

      ![Violin plots of one value per initiation zone and sample, with paired tests](images/partition_rfd_violin.png)

    - `*_violin_values.tsv`: the value of each initiation zone and sample, with the number of windows on each side.
    - `*_violin_stats.tsv`: for each pair, the number of initiation zones, the medians, the median and mean paired differences, and the p-values.

  - Profile difference plots (`profile_difference/`), comparing the whole profiles of each pair of samples:
    - `*_profile_difference_plot_raw.<set>.{pdf,png}`: mean paired difference between two samples (same initiation zone and distance) against the distance, with its 95% confidence interval, one panel per pair and one file per set of compared samples: each partition type (`partition`, `partition_input_corrected`, `stranded_input_partition`) and the RFD tables (`RFD`). Sets with more than 60 pairs are split into numbered parts of at most 60 pairs, `*_profile_difference_plot_raw.<set>.part<N>.{pdf,png}`. The raw values of each initiation zone are averaged in bins of the distance axis (5 kb by default). Shaded ranges are clusters of neighbouring bins where the samples differ, from a sign-flip cluster-based permutation test (Maris & Oostenveld, 2007): the p-value of each cluster is corrected over the whole distance axis by the test, and Bonferroni-adjusted over the pairs.

      ![Mean paired differences between the profiles of each pair of samples, with the significant ranges shaded](images/partition_rfd_profile_difference.png)

    - `*_profile_differences.tsv`: the difference, confidence interval and paired t statistic of each pair in each bin.
    - `*_profile_tests.tsv`: the clusters of each pair (distance range, direction, mass, p-value and adjusted p-value), or one row for a pair without clusters.

  - Window QC plots (`window_qc/`), of how many windows each sample loses and where:
    - `*_window_qc_plot.fates.{pdf,png}`: per sample, the windows within the plotted range of the initiation zones that are used, below the RPM cutoff, blacklisted, or without reads (counting the windows missing from the table). Input-corrected partitions often lose many windows to the RPM cutoff.

      ![Fate of the windows around the initiation zones per sample](images/partition_rfd_window_qc_fates.png)

    - `*_window_qc_plot.coverage.{pdf,png}`: per sample, the percentage of initiation zones with a used window at each distance. Losses that depend on the distance or the side could bias the profiles and the violin values.

      ![Initiation zones with a used window at each distance per sample](images/partition_rfd_window_qc_coverage.png)

    - `*_window_qc.tsv`: the number and percentage of windows of each fate per sample.

</details>

The tests and their settings can be changed through the module's `ext.args`: `--violin_test` and `--newey_west_lag` for the violin plots, and `--profile_test_bin_size` (kb, default 5), `--profile_test_permutations` (default 5000), `--profile_test_threshold` (cluster-forming p-value, default 0.05) and `--seed` for the profile difference tests. The pooled profiles take `--pooled_bin_size` (kb, default: `--profile_test_bin_size`) and `--pooled_bootstrap` (number of resamples, default 1000).

## Aggregate analysis

### Present QC for the raw read, alignment, peak and differential binding results

<details markdown="1" open>
    <summary>Output files</summary>

- `multiqc/<PEAK_TYPE>/`
  - `multiqc_report.html`: A standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: Directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: Directory containing static images from the report in various formats.

</details>

[MultiQC](https://multiqc.info/docs/) is a visualisation tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available within the report data directory.

Results generated by MultiQC collate pipeline QC from FastQC, TrimGalore, samtools flagstat, samtools idxstats, samtools stats, picard CollectMultipleMetrics, picard MarkDuplicates, Preseq, deepTools plotProfile, deepTools plotFingerprint, phantompeakqualtools and featureCounts. The default [`multiqc config file`](../assets/multiqc_config.yaml) also contains the provision for loading custom-content to report peak counts, FRiP scores, peak-to-gene annnotation proportions, spp NSC coefficient, spp RSC coefficient, PCA plots and sample-similarity heatmaps.

The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Create IGV session file

<details markdown="1" open>
    <summary>Output files</summary>

- `igv/<PEAK_TYPE>/`
  - `igv_session.xml`: Session file that can be directly loaded into IGV.
  - `igv_files.txt`: File containing a listing of the files used to create the IGV session.

</details>

An [IGV](https://software.broadinstitute.org/software/igv/UserGuide) session file will be created at the end of the pipeline containing the normalised bigWig tracks, per-sample peaks, consensus peaks and differential sites. This avoids having to load all of the data individually into IGV for visualisation.

The genome fasta file required for the IGV session will be the same as the one that was provided to the pipeline. This will be copied into `genome/` to overcome any loading issues. If you prefer to use another path or an in-built genome provided by IGV just change the `genome` entry in the second-line of the session file.

The file paths in the IGV session file will only work if the results are kept in the same place on your storage. If the results are moved or for example, if you prefer to load the data over the web then just replace the file paths with others that are more appropriate.

Once installed, open IGV, go to `File > Open Session` and select the `igv_session.xml` file for loading.

![IGV screenshot](images/igv_screenshot.png)

## Other results

### Reference genome files

<details markdown="1" open>
    <summary>Output files</summary>

- `genome/`

  A number of genome-specific files are generated by the pipeline in order to aid in the filtering of the data, and because they are required by standard tools such as BEDTools. These can be found in this directory along with the genome fasta file which is required by IGV.

- `genome/index/`
  - `bwa/`: Directory containing BWA indices.

  - `bowtie2/`: Directory containing Bowtie2 indices.

  - `chromap/`: Directory containing Chromap indices.

  - `star/`: Directory containing STAR indices.

  - If the `--save_reference` parameter is provided then the alignment indices generated by the pipeline will be saved in this directory. This can be quite a time-consuming process so it permits their reuse for future runs of the pipeline or for other purposes.

</details>

Reference genome-specific files can be useful to keep for the downstream processing of the results.

### Pipeline information

<details markdown="1" open>
    <summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - `provenance/`: [Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/) of the run, written by [nf-prov](https://github.com/nextflow-io/nf-prov): `ro-crate-metadata_<timestamp>.json`, with copies of the pipeline's `README.md`, `main.nf`, `nextflow_schema.json`, the run's resolved `nextflow.config` and the input samplesheet.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
