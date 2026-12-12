# grothlab/crepas: Usage

> [!IMPORTANT]
> Please read this documentation on the grothlab/crepas website: [https://crepas.grothlab.workers.dev/usage/](https://crepas.grothlab.workers.dev/usage/)

## Table of Contents

1. [Samplesheet input](#samplesheet-input)
2. [Reference genome files](#reference-genome-files)
3. [Region sets](#region-sets)
4. [Running the pipeline](#running-the-pipeline)
   1. [Parameters](#parameters)
   2. [Updating the pipeline](#updating-the-pipeline)
   3. [Reproducibility](#reproducibility)
   4. [Core Nextflow arguments](#core-nextflow-arguments)
   5. [Custom configuration](#custom-configuration)
   6. [Running in the background](#running-in-the-background)
   7. [Nextflow memory requirements](#nextflow-memory-requirements)

---

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use the `--input` parameter to specify its location:

```bash
--input <path_to_samplesheet_csv>
```

It has to be a comma-separated (`.csv`) file with with at least the `sample`, `biological_replicate`, `exp_type` and `fastq_1` columns, and a header row as explained below. The columns can be provided in any order:

| Column (header)                      | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | Type                   | Required |
| ------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------- | -------- |
| `sample`                             | Custom sample (or condition) name. This identifier must be the same for all biological and technical replicates of the same sample; just specify a `biological_replicate` appropriately. For output file naming purposes, the sequencing experiment type is parsed from the `exp_type` column and prepended to the `sample` identifier, so you should avoid including the experiment type as part of the `sample` name. It cannot contain spaces.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               | `string`               | true     |
| `biological_replicate`               | String or integer representing the biological replicate. This identifier should be identical for re-sequenced libraries (technical replicates). If you do not have biological replicates you can set the `biological_replicate` to any number or string for each of your samples. It cannot contain spaces.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | `string` or `integer`  | true     |
| `technical_replicate`                | Identifier representing the technical replicate. It cannot contain spaces.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      | `string` or `integer`  |          |
| `input_control`                      | This column should contain the `sample` identifier of the corresponding input control for that sample. It should be empty if an input control is not available or in the case of input control rows.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            | `string`               |          |
| `input_control_biological_replicate` | String or integer representing the biological replicate of the corresponding input control sample. It should be empty in the case of input control rows.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        | `string` or `integer`  |          |
| `input_control_technical_replicate`  | String or integer representing the technical replicate of the corresponding input control sample. It should be empty in the case of input control rows.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         | `string` or `integer`  |          |
| `exp_type`                           | One of `ChIP-seq`, `ATAC-seq`, `SCAR-seq`, `eSPAN`, `ChOR-seq`, `ChIP-exo`, `OK-seq`, `Repli-seq`, `CUTandRUN`, `CUTandTag` or `TIP-seq`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | `string`               | true     |
| `strandedness`                       | Either `forward` or `reverse`. `forward` means Read1 aligns to the original nascent forward strand and Read2 to the original nascent reverse strand (similar to FR/fr-secondstrand/ISF stranded libraries). See below for a [diagram of a library with `forward` strandedness](#example-of-a-library-with-forward-strandedness). `reverse` means Read1 aligns to the original nascent reverse strand and Read2 to the original nascent forward strand (similar to RF/fr-firststrand/ISR stranded libraries). <br><br><ul><li>If the library was prepared using NGS indexed PentAdapter™ adapters (PentaBase ApS, Denmark), as in the [SCAR-seq paper](https://doi.org/10.1038/s41596-021-00585-3), set this to `forward`.</li><li>If the library was prepared using [xGen™ UDI-UMI Adapters](https://eu.idtdna.com/page/products/next-generation-sequencing/ngs-adapters-indexing-primers) (Integrated DNA Technologies, Inc.), the [insert strandedness is flipped](https://eu.idtdna.com/pages/support/faqs/can-the-xgen-unique-dual-index-umi-adapters-be-used-for-rna-seq), so set this to `reverse`.</li></ul><br>This field is required for SCAR-seq and OK-seq and is optional for eSPAN, where it defaults to `forward`. Leave it empty for all other experiment types. | `string`               |          |
| `antibody`                           | This column is required to separate the downstream consensus peak merging for different antibodies. It is not advisable to generate a consensus peak set across different antibodies especially if their binding patterns are inherently different e.g. narrow transcription factors and broad histone marks. It should be empty in the case of input control rows.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | `string`               |          |
| `rt_fraction`                        | The cell-cycle fraction a `Repli-seq` sample was sorted into. Required for `Repli-seq` rows; must be empty otherwise. Two designs are supported, and one `sample` may carry both. **E/L Repli-seq** uses `early`, `late` and optionally `mid`: all `early` and `late` rows sharing the same `sample` (across biological and technical replicates) contribute to one E/L replication-timing track, and `mid` fractions are aligned, filtered and turned into coverage tracks like any other sample but do not contribute to the early/late ratio (they do contribute to the replication-timing index). **High-resolution Repli-seq** uses `S1` (earliest) to `S16` (latest), optionally alongside a `G1` whole-genome-sequencing control that is used to correct each S-phase fraction for mappability rather than being treated as a timing fraction itself. See the [Repli-seq analysis options](#repli-seq-analysis-options) for how biological replicates are combined.                                                                                                                                                                                                                                                                                                      | `string`               |          |
| `with_umi`                           | Must be set to `true` for samples that contain UMIs, either in the read sequence, in the read name, or in a separate FastQ file (`fastq_umi`). If your samples contain UMIs, but they are not in a separate FastQ file, set `with_umi` to `true` and leave the `fastq_umi` column empty.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        | `boolean`              |          |
| `extract_umi`                        | If the UMIs are contained in the read sequence, `extract_umi` must be set to `true` to move them to the read name. If the UMIs have already been extracted and moved to the read name, set `extract_umi` to `false`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            | `boolean`              |          |
| `fastq_1`                            | GZIP-compressed FastQ file for reads 1. Must have the extension `.fastq.gz` or `.fq.gz`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        | `string` (`file-path`) | true     |
| `fastq_2`                            | GZIP-compressed FastQ file for reads 2. Must have the extension `.fastq.gz` or `.fq.gz`. Leave empty for single-end data.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | `string` (`file-path`) |          |
| `fastq_umi`                          | GZIP-compressed FastQ file for UMI reads. Must have the extension `.fastq.gz` or `.fq.gz`. Leave empty if a separate UMI file is not available.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | `string` (`file-path`) |          |

### Example of a library with `forward` strandedness

The `strandedness` column in the input samplesheet records which read of a pair corresponds to the original nascent strand: `forward` means Read 1 aligns to the nascent forward strand and Read 2 to the nascent reverse strand, while `reverse` means Read1 aligns to the original nascent reverse strand and Read2 to the original nascent forward strand.

The diagram below illustrates the workflow from adapter ligation to read alignment for a library with `forward` strandedness:

<p align="center">
  <img src="images/samplesheet_strandedness.png" alt="Sequencing library with forward strandedness" width="500">
</p>

### Example samplesheet 1: Multiple biological replicates

This is an example of a samplesheet for a ChIP-seq experiment with one condition and two biological replicates for each antibody:

| sample              | biological_replicate | exp_type | antibody | input_control     | input_control_biological_replicate | fastq_1                                              | fastq_2                                              | fastq_umi                                            |
| ------------------- | -------------------- | -------- | -------- | ----------------- | ---------------------------------- | ---------------------------------------------------- | ---------------------------------------------------- | ---------------------------------------------------- |
| condition_1_H3K9me3 | 1                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_H3K9me3_R2.fastq.gz` |
| condition_1_H3K9me3 | 2                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_H3K9me3_R2.fastq.gz` |
| condition_1_H3K27ac | 1                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_H3K27ac_R2.fastq.gz` |
| condition_1_H3K27ac | 2                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_H3K27ac_R2.fastq.gz` |
| condition_1_INPUT   | 1                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep1_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep1_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep1_INPUT_R2.fastq.gz`   |
| condition_1_INPUT   | 2                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep2_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep2_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep2_INPUT_R2.fastq.gz`   |

> [!NOTE]
> You can download this example samplesheet [here](../assets/test-datasets/samplesheet/v1.0.0/ex1_multiBioRep_samplesheet.csv).

### Example samplesheet 2: Multiple runs of the same library (technical replicates)

Both the `sample` and `biological_replicate` identifiers have to be the same when you have sequenced the same sample more than once e.g. to increase sequencing depth. The pipeline will perform the alignments in parallel, and subsequently merge them before further analysis.

> [!NOTE]
> As shown below, the `technical_replicate` column is optional; if not provided for any specific biological replicate, the pipeline will assign an integer indentifier [1, 2, ...] to each technical replicate of that biological replicate. On the other hand, if you do want your technical-replicate-level output files to be named with a specific identifier, you should specify the `technical_replicate` column in the samplesheet.

This is an example of a samplesheet for a ChIP-seq experiment with one condition, two biological replicates for each antibody, and two technical replicates for each biological replicate:

| sample              | biological_replicate | exp_type | antibody | input_control     | input_control_biological_replicate | fastq_1                                                    | fastq_2                                                    | fastq_umi                                                  |
| ------------------- | -------------------- | -------- | -------- | ----------------- | ---------------------------------- | ---------------------------------------------------------- | ---------------------------------------------------------- | ---------------------------------------------------------- |
| condition_1_H3K9me3 | 1                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_tRep1_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep1_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep1_H3K9me3_R2.fastq.gz` |
| condition_1_H3K9me3 | 1                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_tRep2_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep2_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep2_H3K9me3_R2.fastq.gz` |
| condition_1_H3K9me3 | 2                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_tRep1_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep1_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep1_H3K9me3_R2.fastq.gz` |
| condition_1_H3K9me3 | 2                    | ChIP-seq | H3K9me3  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_tRep2_H3K9me3_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep2_H3K9me3_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep2_H3K9me3_R2.fastq.gz` |
| condition_1_H3K27ac | 1                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_tRep1_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep1_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep1_H3K27ac_R2.fastq.gz` |
| condition_1_H3K27ac | 1                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 1                                  | `/<full_path>/condition_1_bRep1_tRep2_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep2_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep1_tRep2_H3K27ac_R2.fastq.gz` |
| condition_1_H3K27ac | 2                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_tRep1_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep1_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep1_H3K27ac_R2.fastq.gz` |
| condition_1_H3K27ac | 2                    | ChIP-seq | H3K27ac  | condition_1_INPUT | 2                                  | `/<full_path>/condition_1_bRep2_tRep2_H3K27ac_R1.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep2_H3K27ac_R3.fastq.gz` | `/<full_path>/condition_1_bRep2_tRep2_H3K27ac_R2.fastq.gz` |
| condition_1_INPUT   | 1                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep1_tRep1_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep1_tRep1_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep1_tRep1_INPUT_R2.fastq.gz`   |
| condition_1_INPUT   | 1                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep1_tRep2_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep1_tRep2_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep1_tRep2_INPUT_R2.fastq.gz`   |
| condition_1_INPUT   | 2                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep2_tRep1_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep2_tRep1_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep2_tRep1_INPUT_R2.fastq.gz`   |
| condition_1_INPUT   | 2                    | ChIP-seq |          |                   |                                    | `/<full_path>/condition_1_bRep2_tRep2_INPUT_R1.fastq.gz`   | `/<full_path>/condition_1_bRep2_tRep2_INPUT_R3.fastq.gz`   | `/<full_path>/condition_1_bRep2_tRep2_INPUT_R2.fastq.gz`   |

> [!NOTE]
> You can download this example samplesheet [here](../assets/test-datasets/samplesheet/v1.0.0/ex2_multiTechRep_samplesheet.csv).

## Reference genome files

### Genome index, FASTA, GTF/GFF and gene BED files

The minimum reference genome requirements are a FASTA and a GTF file, all other files required to run the pipeline can be generated from these files. However, it is more storage and compute friendly if you are able to re-use reference genome files as efficiently as possible. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build new indices (e.g. those unavailable on [AWS iGenomes](https://nf-co.re/usage/reference_genomes)) so that you can save them somewhere locally. The index building step can be quite a time-consuming process and it permits their reuse for future runs of the pipeline to save disk space. You can then either provide the appropriate reference genome files on the command-line via the appropriate parameters (e.g. `--bwa_index '/path/to/bwa/index/'`) or via a [custom config file](https://nf-co.re/usage/configuration#custom-configuration-files).

<!-- - If `--genome` is provided then the FASTA and GTF files (and existing indices) will be automatically obtained from AWS-iGenomes unless these have already been downloaded locally in the path specified by `--igenomes_base`. -->

- If `--gene_bed` is not provided then it will be generated from the GTF file.

> **NB:** Compressed reference files are also supported by the pipeline i.e. standard files with the `.gz` extension and indices folders with the `tar.gz` extension.

### Genome blacklist regions

The blacklist bed files where obtained using the commands below:

```console
cd ..
mkdir -p v1.0
cd v1.0
wget -L https://www.encodeproject.org/files/ENCFF001TDO/@@download/ENCFF001TDO.bed.gz && gunzip ENCFF001TDO.bed.gz && mv ENCFF001TDO.bed hg19-blacklist.v1.bed

mkdir -p assets/blacklists/v2.0/
cd assets/blacklists/v2.0/
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/ce10-blacklist.v2.bed.gz && gunzip ce10-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/ce11-blacklist.v2.bed.gz && gunzip ce11-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/dm3-blacklist.v2.bed.gz && gunzip dm3-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/dm6-blacklist.v2.bed.gz && gunzip dm6-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg19-blacklist.v2.bed.gz && gunzip hg19-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz && gunzip hg38-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz && gunzip mm10-blacklist.v2.bed.gz

cd ..
mkdir -p v3.0
cd v3.0
wget -L https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz && gunzip ENCFF356LFX.bed.gz && mv ENCFF356LFX.bed hg38-blacklist.v3.bed
```

> **NB:** A detailed description of the different versions of the files can be found [here](https://sites.google.com/site/anshulkundaje/projects/blacklists). Also, to to see which blacklist bed files are assigned by default to the respective reference genome check the [igenomes.config](conf/igenomes.config).

## Region sets

By default the coverage tracks are profiled over genes (`--skip_genes_plotprofile` turns this off). With `--region_sets` you can profile them over any other regions too, for example the replication-timing domains of a Repli-seq run or the initiation zones of an OK-seq run, which lets you combine the results of different assays processed with crepas. Region sets are profiled with the coverage tracks of every sample, and also with the partition (SCAR-seq, eSPAN) and RFD (OK-seq) tracks.

`--region_sets` is a samplesheet with one row per BED file. Rows with the same `name` make up one region set, and each row is one class of it, so the classes are compared in the same plot, in row order:

```csv title="region_sets.csv"
name,class,bed,mode,upstream,downstream,body_length,bin_size
rt_domains,early,/path/to/Repli-seq_mESC.mLb.mkD.flT1.flT3.50000bp.pooled.qn.smooth.loess.RT_domains.early.bed,scale_regions,500000,500000,1000000,10000
rt_domains,late,/path/to/Repli-seq_mESC.mLb.mkD.flT1.flT3.50000bp.pooled.qn.smooth.loess.RT_domains.late.bed,,,,,
initiation_zones,,/path/to/OK-seq_SRR7535256_bRep_1.mLb.mkD.flT1.flT3.flTbl.rpm.RFD.w1000.s30.d30.z1.collect.flT_by_counts.init_zones.rm_overlaps.bed,reference_point,50000,50000,,1000
```

| Column            | Description                                                                                                                                                                                                                            |
| ----------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `name`            | Name of the region set, used in output file and directory names. Letters, digits, `_`, `.` and `-` only.                                                                                                                               |
| `class`           | Label of the class, shown in the plots. Can be left empty if the region set has a single row; it is then labelled with its name.                                                                                                       |
| `bed`             | BED file (optionally gzipped; narrowPeak and broadPeak files work too). Within a region set the BED files need different file names.                                                                                                   |
| `mode`            | `reference_point` (default) or `scale_regions`, as in deepTools computeMatrix.                                                                                                                                                         |
| `reference_point` | `center` (default), `TSS` or `TES`, in `reference_point` mode. `TSS` and `TES` follow the strand in column 6 of the BED file.                                                                                                          |
| `upstream`        | Distance upstream of the reference point or region start, in bp (default 5000).                                                                                                                                                        |
| `downstream`      | Distance downstream of the reference point or region end, in bp (default 5000).                                                                                                                                                        |
| `body_length`     | Length every region is scaled to in `scale_regions` mode, in bp (default 5000).                                                                                                                                                        |
| `bin_size`        | computeMatrix bin size, in bp (default `--coverage_bin_size`). Use a larger bin for large regions, such as replication-timing domains, to keep the matrices small. `upstream`, `downstream` and `body_length` must be multiples of it. |
| `boxplot`         | Whether to also plot the mean signal of each region as box plots per class (default `true`): over the scaled region body in `scale_regions` mode, over the whole window in `reference_point` mode.                                     |

The geometry columns (`mode` to `boxplot`) apply to the whole region set: give them on one of its rows, or the same value on every row. Regions on chromosomes without signal are skipped, so the BED files must use the chromosome names and assembly of the reference genome.

To split one set of regions by the classes of another, for example initiation zones into those in early- and late-replicating domains, intersect them before running the pipeline and give each part as a class:

```bash
bedtools intersect -u -f 0.5 -a initiation_zones.bed -b RT_domains.early.bed > initiation_zones.early.bed
bedtools intersect -u -f 0.5 -a initiation_zones.bed -b RT_domains.late.bed > initiation_zones.late.bed
```

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run grothlab/crepas --input ./samplesheet.csv --outdir ./results --genome GRCh37 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run grothlab/crepas -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
input: 'data'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Parameters

The pipeline parameters are documented on the [Parameters page](https://crepas.grothlab.workers.dev/parameters/) of the website, which is generated from the pipeline schema (`nextflow_schema.json`). The same descriptions are printed on the command line with `nextflow run grothlab/crepas --help` (`--help_full` lists all parameters, `--show_hidden` adds the hidden ones).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull grothlab/crepas
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [grothlab/crepas releases page](https://github.com/grothlab/crepas/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

- With a [release tag](https://github.com/grothlab/crepas/releases) from the pipeline's repository:

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

```bash
nextflow run grothlab/crepas \
  -r a6840348453bebe2cb49384f8522bbfb20d7087b
```

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

```bash
nextflow run grothlab/crepas \
  -r a684034
```

- With a [git branch](https://github.com/grothlab/crepas/branches) from the pipeline's repository:

  ```bash
  nextflow run grothlab/crepas \
    -r dev
  ```

> [!NOTE]
> In this last example, the pipeline will run with the latest **cached** version of the `dev` branch. Make sure to run `nextflow pull grothlab/crepas -r dev` before if you want to update the cached version.

The version number you use will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

#### Sharing and reusing parameter files (`-params-file`)

To further assist in reproducibility, you can use share and re-use [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

### Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen).

#### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

#### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

#### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

### Custom configuration

#### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

#### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

#### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

#### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.

Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs). For example, the nextflow head job can be submitted to `SLURM` by saving the following script:

```bash
#!/bin/bash

#SBATCH --job-name=crepas_job        # specify a name for the job
#SBATCH --mail-type=END,FAIL        # mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=NONE            # email address to receive the notifications
#SBATCH -c 1                        # number of requested cores for the Nextflow head job
#SBATCH --mem=4gb                   # total requested RAM for the Nextflow head job
#SBATCH --time=2-00:00:00           # max. running time of the pipeline job, format in D-HH:MM:SS
#SBATCH --output=crepas_job.%j.log   # standard output and error log, '%j' gives the job ID

# Create an output directory for the pipeline run if it does not exist
mkdir -p <path_to_output_directory>
cd <path_to_output_directory>

# Run the pipeline
nextflow run grothlab/crepas \
    -r main \
    -profile test_scarseq \
    --outdir <path_to_output_directory>
```

And then, submitting the job to the queue with:

```bash
sbatch crepas_job.sh
```

> [!TIP]
> We recommend providing 4 GB of RAM for the Nextflow head job. In the case of an `sbatch` script, this is specified with the `#SBATCH --mem=4gb` line. See [Optimizing Nextflow for HPC and cloud at scale](https://seqera.io/blog/optimizing-nextflow-for-hpc-and-cloud-at-scale/) for more details.

### Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

## Examples

### Setting the environment

Before analyzing any kind of data, we need to install or load Nextflow and a container runtime, as explained in the [Quick start section of the README](../README.md#quick-start).

> [!NOTE]
> In this case, we will use [_SBATCH (SLURM)_](https://slurm.schedmd.com/documentation.html) to schedule jobs and
> [_modules_](https://modules.readthedocs.io/en/latest/) to load Nextflow, and [_singularity_](https://sylabs.io/guides/3.0/user-guide/)
> to run the containerized software in the pipeline. However, these choices
> may vary depending on your specific computing environment, so should check your local documentation.

First, we create a directory structure for our project:

```bash
mkdir ${HOME}/projects/project1
```

### Analyzing OK-seq data

#### Downloading the data

For this example, we will replicate the initiation zone and fork directionality analyses from the following article:

> Petryk, N., Dalby, M., Wenger, A., Stromme, C. B., Strandsby, A., Andersson, R., & Groth, A. (2018). MCM2 promotes symmetric inheritance of modified histones during DNA replication. _Science_, _361_(6409), 1389–1392. [https://doi.org/10.1126/science.aau0294](https://doi.org/10.1126/science.aau0294)

First, we need to download the OK-seq data. We will do so using the [nf-core/fetchngs](https://nf-co.re/fetchngs/latest) pipeline, which works very well to fetch metadata and raw FastQ files from public databases, including the Gene Expression Omnibus (GEO).

We create a subdirectory for nf-core/fetchngs files:

```bash
mkdir -p ${HOME}/projects/project1/fetchngs/
```

##### Input IDs file

We then create a CSV file with the SRA IDs of the samples we want to download.
In this case, we want the OK-seq data from the Petryk et al. 2018 paper, which is available under accession [SRR7535256](https://trace.ncbi.nlm.nih.gov/Traces/index.html?view=run_browser&acc=SRR7535256&display=download). Therefore, the file CSV should look like this:

```csv
SRR7535256
```

And we save it as `project1.fetchngs.input.csv` in the `fetchngs` subdirectory.

##### SBATCH script

Now, we will create an **SBATCH script** to submit the job to the cluster queue. You can use the following template.

```bash
#!/bin/bash

#SBATCH --job-name=FETCHNGS            # specify a name for the job
#SBATCH --mail-type=END,FAIL           # mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=NONE               # email address to receive the notifications
#SBATCH -c 1                           # number of requested cores for the Nextflow head job
#SBATCH --mem=4gb                      # total requested RAM for the Nextflow head job
#SBATCH --time=2-00:00:00              # max. running time of the pipeline job, format in D-HH:MM:SS
#SBATCH --output=fetchngs_job.%j.log   # standard output and error log, '%j' gives the job ID

# Load the required modules
module load java/21.0.7 nextflow/25.10.4 singularity/3.8.7

# Create an output directory for the pipeline's output
mkdir -p ${HOME}/projects/project1/fetchngs/output/
cd ${HOME}/projects/project1/fetchngs/output/

# Run the pipeline
nextflow run nf-core/fetchngs \
    -r 1.11.0 \
    -profile ku_sund_danhead_mod \
    --input ${HOME}/projects/project1/fetchngs/project1.fetchngs.input.csv \
    --outdir ${HOME}/projects/project1/fetchngs/output/
```

Then place the script in your project directory, e.g., as `project1.fetchngs.sbatch.sh`.

Your folder structure should so far look something like this:

```
projects/
└── project1/
    └── fetchngs/
        ├── project1.fetchngs.input.csv
        └── project1.fetchngs.sbatch.sh
```

##### Submitting the job

We can then submit the job to the queue with:

```bash
cd ${HOME}/projects/project1/fetchngs/
sbatch project1.fetchngs.sbatch.sh
```

You can then monitor the job status using `squeue` or by looking at the `fetchngs_job.%j.log` file in the `fetchngs` directory. You can also check the `.nextflow.log` file in the `fetchngs/output/` directory for more detailed logs.

When this job is finished, you should have the raw FastQ file `SRX4403092_SRR7535256.fastq.gz` downloaded in the `fetchngs/output/fastq/` subdirectory.

#### Running crepas

Now that we have the data, we can run the _crepas_ pipeline to analyze it. We will create another subdirectory for the _crepas_ files:

```bash
mkdir -p ${HOME}/projects/project1/crepas/
```

##### Input samplesheet CSV

Then, we need to create a samplesheet CSV file for the _crepas_ pipeline. This file should contain information about the samples we want to analyze. For this example, we will create a file called `project1.crepas.samplesheet.csv` in the `crepas` subdirectory with the following content:

```csv
sample,fastq_1,biological_replicate,exp_type,strandedness
SRR7535256,<PATH>/projects/project1/fetchngs/output/fastq/SRX4403092_SRR7535256.fastq.gz,1,OK-seq,forward
```

> [!NOTE]
> Make sure to replace `<PATH>` with the actual **full path** to your project directory.

##### Parameter YAML file

Next, since the crepas pipeline has many more parameters, we will compile them into a parameter YAML file for easier management. The file should contain:

```yaml
input: OK_seq_SRR7535256.crepas.samplesheet.csv
outdir: output_mm10_bowtie2
bowtie2_index: /reference_files/GRCm38/bowtie2_2.5.4_index
fasta: /reference_files/GRCm38/GRCm38.primary_assembly.genome.fa.gz
gtf: /reference_files/GRCm38/gencode.vM25.primary_assembly.annotation.gtf.gz
blacklist: /reference_files/GRCm38/GRCm38.ENCODE_ENCFF999QPV.Kundaje.unified_Excludable.bed.gz
aligner: bowtie2
genome: GRCm38
seq_platform: ILLUMINA
read_length: 75
fragment_size: 200
partition_fragment_size: 200
skip_macs3: true
multiqc_title: OK_seq_SRR7535256
trim_full_length: false
trim_minimum_length: 10
trim_maximum_length: 70
trim_nextseq: 0
trim_stringency: 1
trim_error_rate: 0.1
trim_q_cutoff: 20
skip_flT3: true
skip_flTbl: false
save_partition_intermeds: true
skip_plot_profile: true
skip_plot_fingerprint: true
skip_spp: true
```

> [!NOTE]
> You can of course adjust any of these parameters or the other parameters of the pipeline, but in this case, since we want our results to be as similar as possible to those in the original Petryk et al. 2018 paper, we will set them as shown above.

Save this file as `project1.crepas.params.yaml` in the `crepas/` subdirectory.

##### SBATCH script

Now, we will create an **SBATCH script** to submit the _crepas_ job to the cluster queue. You can use the following template.

```bash

```

##### Submitting the job

### Analyzing ChIP-seq data

For this example, we will analyze a subset of the ChIP-seq data from the following article:

> Flury, V., Reverón-Gómez, N., Alcaraz, N., Stewart-Morgan, K. R., Wenger, A., Klose, R. J., & Groth, A. (2023). Recycling of modified H2A-H2B provides short-term memory of chromatin states. Cell, 186(5), 1050-1065.e19. https://doi.org/10.1016/j.cell.2023.01.007

#### Downloading the data

Now we need to download the ChIP-seq data. We will do so using the [nf-core/fetchngs](https://nf-co.re/fetchngs/latest) pipeline, which works very well to fetch metadata and raw FastQ files from public databases.

#### Running _crepas_

#### Relevant parameters

WIP

### Analyzing ChOR-seq data

WIP

### Analyzing SCAR-seq data

WIP

### Analyzing ATAC-seq data

WIP

### Analyzing ChIP-exo data

WIP
