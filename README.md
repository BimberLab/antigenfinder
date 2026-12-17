# antigenfinder

[![Run Tests](https://github.com/BimberLab/antigenfinder/actions/workflows/tests.yml/badge.svg)](https://github.com/BimberLab/antigenfinder/actions/workflows/tests.yml)

## Overview

antigenfinder is a specialized tool designed to identify potentially immunogenetic variants between samples (e.g., the donor/recipient pair in transplantation). In addition to identifying variants unique to the source sample, it inspects each variant, identifies linked flanking variants, and reports the AA sequence within the local region. The result is a table of putative T cell epitopes, which can be further processed using HLA prediction tools or other analyses.

## Usage

antigenfinder expects a VCF with at least two samples. That VCF must be processed with both [SnpEff](https://pcingola.github.io/SnpEff/) to calculate AA consequences, and [whatshap](https://whatshap.readthedocs.io/) to provide read-backed phasing.

Basic usage requires two steps:

First, you can optionally prepare the FASTA/GTF. You can also skip this and go directly to the next step. This runs the initial steps to parse the CDS from the GTF and can store the resulting file on disk. Doing this will save time if you run the tool multiple times. You can optionally provide '--debug-output', in which case the tool will write a FASTA with the inferred CDS AA sequences for each transcript.
```
python -m antigenfinder prepare-gtf \
    --gtf-file myGtf.gtf \
    --fasta-file myFasta.fasta \
    --cache-dir /path/to/cachedFiles \
    --skip-processing-if-cached \
    --debug-output /optional/outputWithCds.fasta
```

Now run the tool against the VCF. Note: if you already cached the GTF/FASTA info to --cache-dir using 'prepare-gtf', then it will be re-used. Note, by default it will report AAs with a 10 AA window on either side; however, this is configurable with '--aa-flank-window'. The '--source-sample' argument refers to the sample in the VCF to test for potential neoantigens. See below for more information on variant processing.   
```
python -m antigenfinder process-vcf \
    --vcf-file /path/to/myVcf.vcf.gz \
    --source-sample TheSample \
    --output-file /path/to/myOutput.txt \
    --gtf-file myGtf.gtf \
    --fasta-file myFasta.fasta \
    --cache-dir /path/to/cachedFiles \
    --skip-processing-if-cached

```

## Epitope Prediction

You can optionally run 'predict-epitopes' on the 'process-vcf' output to predict MHC class I binding for AA peptides containing variant changes. The tool supports netMHCpan, MHCflurry and HLAthena.
```
python -m antigenfinder predict-epitopes \
    --input /path/to/myOutput.txt \
    --alleles 'HLA-A*02:01,HLA-B*07:02' \
    --predictors netmhcpan,mhcflurry,hlathena \
    --output-prefix /path/to/out/Sample1
```
This writes a table for each predictor, a merged table, and a table mapping peptides back to variants. The '--alleles' argument also accepts a file with one allele per line.

The selected predictors must be installed and available on PATH. Use '--skip-unavailable' to skip predictors that are not installed.

The Docker image (ghcr.io/bimberlab/antigenfinder:latest) includes MHCflurry and all 95 allele-specific HLAthena models. The 'nightly' image includes allele-specific models for A0201 and B0702 only. netMHCpan requires a separate licensed installation.

## Processing of Variants:
The tool follows the following logic:
- For each position, it will compare the variants in the --source-sample all other samples in the VCF. If you want to perform a pairwise contrast, only include two samples in the VCF.
- Filtered variants are ignored. Likewise, if the source-sample's genotype is no-call, that position will be skipped. Also, at least one sample besides the source sample must have a called genotype for that site to be included. 
- Any NT present in the source-sample and absent in all other samples is considered. This could include the wild-type allele.
- Per variant, the tool inspects the SnpEff annotation. It iterates all annotated protein consequences. In practice, this can mean a variant is reported more than once, when multiple isoforms exist for a given protein.
- If the variant alters protein coding, the tool builds the local AA sequence around this variant. The size of that region is defined by --aa-flank-window (if the window is 10AA, it will inspect +/-10 AA from the variant).
- When creating that AA sequence, it uses the whatshap annotations to find linked variants. If there is a linked variant, it will include this change in the resulting AA.
- It produces a tab-delimited file with one line for each protein change, and lots of information about that site. In this file, it reports the AA_Sequence, where any AAs altered by the variant are shown in lowercase  
- Because there are many reasons for redundant lines in the output (including overlapping isoforms), in many cases it will make sense to subset to the core columns (e.g., just GeneName and AA_Sequence) and remove duplicates.
- Note: there is a final column called 'Messages', which contains information about sites that it could not parse. This primarily occurs for complex INDELs. The tool always reports the SnpEff annotations as a column, in case there is question about the predicted AA.