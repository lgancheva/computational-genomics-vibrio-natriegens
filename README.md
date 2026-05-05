# Computational Genomics of *Vibrio natriegens*


## Overview

This repository contains the code developed for my Bachelor's thesis with title **"Computational Genomics of the Fast-Growing Bacterium *Vibrio natriegens*"**.

The project implements a computational pipeline for comparative genomic analysis between two genome assemblies of *Vibrio natriegens* ATCC 14048 (ASM145625v1 and ASM41790v1). It integrates locus tag mapping, read alignment comparison and functional enrichment analysis using KEGG pathways.


## Objectives

- Map genes of two genome assemblies of *Vibrio natriegens*
- Compare two genome assemblies of *Vibrio natriegens* at the read level
- Map sequencing reads to genomic features (locus tags)
- Perform functional interpretation using KEGG Enrichment Analysis


## Pipeline Overview

The analysis pipeline consists of four main steps:

**1. Locus Tag Mapping**

Generation of a mapping between locus tags of two genome assemblies to enable direct comparison of homologous genomic regions.
Converts locus tags between genome assemblies and genome assembly versions (e.g. mapping between updated and legacy annotations when applicable).

**2. Read Alignment Comparison**

Comparison of sequencing read alignments against both assemblies. Reads are categorized based on their mapping behavior (shared mappings vs. uniquely mapped reads).

**3. Functional Feature Assignment**

Assignment of sequencing reads to corresponding locus tags based on alignment information.

**4. KEGG Enrichment Analysis**

Functional enrichment analysis using KEGG pathway hierarchies (levels B and C) to identify overrepresented biological functions.

![Pipeline](pipeline_diagram.jpg)

## Technologies

- Python
- Bioinformatics tools (e.g. SAM processing)
- NumPy, Pandas
- KEGG database and enrichment tools (e.g. kegg_tools)

## Data

Genome assemblies used in this project:
- ASM145625v1
- ASM41790v1

Sequencing and annotation data were obtained from public genomic databases (NCBI Genomes, Gene Expression Omnibus (GEO)).

## Installation

```bash
git clone https://github.com/lgancheva/computational-genomics-vibrio-natriegens.git
cd computational-genomics-vibrio-natriegens
```

## Usage

Run the pipeline step by step:

```bash
python idmapping.py
python reads_comparison.py
python find_functionalities.py
python kegg_enrichment.py
```

## Results

The pipeline enables identification of differences between genome assemblies at the read level and links them to functional pathways via KEGG Enrichment Analysis.

## Thesis

This repository contains the implementation for my Bachelor's thesis on comparative genomic analysis and functional interpretation in *Vibrio natriegens*.
