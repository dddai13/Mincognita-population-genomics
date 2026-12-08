# SNP Calling and Filtering

This directory contains scripts and computational workflows used for genome-wide SNP identification and filtering in *Meloidogyne incognita* isolates.

## 1. Reference genome

- Species: *Meloidogyne incognita*
- Reference genome: WHF4-1
- Assembly accession: ASM3617294v1

## 2. Software requirements

| Software | Version | Purpose |
|---|---|---|
| NVIDIA Parabricks | 4.0.1 | Read alignment and variant calling |
| DeepVariant | Included in Parabricks v4.0.1 | Individual variant calling |
| GLnexus | 1.2.7 | Joint genotyping |
| Python | — | Custom variant filtering |

## 3. Analysis workflow

### Step 1. Read alignment

Raw Illumina paired-end reads from each isolate were mapped to the WHF4-1 reference genome using the `fq2bam` workflow implemented in NVIDIA Parabricks v4.0.1. Isolate-specific read-group information was assigned during alignment.

**Output:** Individual BAM files.

### Step 2. Individual variant calling

Variant calling was performed independently for each isolate using DeepVariant implemented in NVIDIA Parabricks v4.0.1 in gVCF mode.

**Output:** Individual gVCF files.

### Step 3. Joint genotyping

Individual gVCF files were jointly genotyped using GLnexus v1.2.7 with the `DeepVariantWGS` configuration.

**Output:** A joint variant dataset containing all isolates.

### Step 4. SNP filtering

The joint variant dataset was filtered using a custom Python script according to the following criteria:

- Maximum missing genotype rate: 5%.
- Minimum minor allele frequency (MAF): 0.03.
- Only SNPs passing both filtering criteria were retained.

**Output:** A filtered SNP dataset used for subsequent population genomic analyses.

## 4. Workflow summary

```text
Raw paired-end Illumina reads
            |
            v
Read alignment (Parabricks fq2bam)
            |
            v
Individual BAM files
            |
            v
Variant calling (DeepVariant)
            |
            v
Individual gVCF files
            |
            v
Joint genotyping (GLnexus)
            |
            v
Joint variant dataset
            |
            v
SNP filtering (custom Python script)
            |
            v
Filtered SNP dataset
```

## 5. Notes

Input file paths, reference genome paths, and computational resource settings should be adjusted according to the local computing environment.
