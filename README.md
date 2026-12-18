# Population genomics of *Meloidogyne incognita*

This repository contains the analysis scripts used in a population genomics study of the root-knot nematode *Meloidogyne incognita*. The scripts cover sample identification, SNP calling and filtering, population structure, pan-genome analysis, loss of heterozygosity (LOH), chromosome fusions, and genome-wide association studies (GWAS) of nematicide sensitivity.

## Repository structure

| Directory | Analysis |
| --- | --- |
| [`01_sample_identify`](01_sample_identify/) | Identify samples and verify isolate identities before downstream analysis. |
| [`02_snp_calling`](02_snp_calling/) | Map reads to the reference genome, call variants, perform joint genotyping, and filter the resulting SNP dataset. |
| [`03_population_structure`](03_population_structure/) | Analyze genetic relationships and population structure among isolates, including the L1 and L2 lineages. |
| [`04_pan_genome`](04_pan_genome/) | Compare gene content across isolates in the pan-genome analysis. |
| [`05_LOH`](05_LOH/) | Analyze loss of heterozygosity and compare its genomic distribution across isolates. |
| [`06_chromosome_Fusion`](06_chromosome_Fusion/) | Compare chromosome organization across isolates and summarize fusion patterns in L1 and L2. |
| [`07_GWAS`](07_GWAS/) | Prepare nematicide sensitivity phenotypes, test marker–trait associations, and inspect associated markers. |

## Running the analyses

Start with the directory for the analysis you want to reproduce. Before running a script, check its expected inputs, file paths, and software requirements against the corresponding Methods section of the manuscript. Match isolate identifiers across sequence, genotype, and phenotype files, and use the sample set and input files specified for each analysis.

The SNP-calling workflow uses the *M. incognita* WHF4-1 reference assembly (ASM3617294v1), NVIDIA Parabricks v4.0.1 for read alignment and per-isolate variant calling, and GLnexus v1.2.7 for joint genotyping.

The companion pipeline used to identify subgenomes and infer chromosome fusions is available in a separate repository: [PhaseSubGenome](https://github.com/dddai13/SiddiqueLab-PhaseSubGenome).

## Data availability and citation

See the Data Availability statement in the accompanying manuscript for data accessions and download information. If you use these scripts, please cite the accompanying manuscript.
