# Goat GWAS Tutorial

This site presents a realistic, end-to-end tutorial for moving from public goat whole-genome `FASTQ` files to SNP discovery, genotype QC, population-structure assessment, and mixed-model GWAS. The pipeline is written as a practical research workflow rather than a simplified classroom outline: it starts from public paired-end sequencing reads, moves through raw-read quality assessment, trimming, alignment to the goat reference genome, joint SNP calling, filtering, PCA, and mixed-model association testing, and ends with biological interpretation of horned versus polled status in goats. The goal is to show not only what commands are run, but also what decisions matter, what quality checks should gate progress, and where interpretation needs caution.

## About the author

This tutorial site was prepared and published by **Raja Ishaq Nabi Khan** (`ishaaq34`), a veterinarian and researcher with training in molecular biology, biotechnology, animal genomics, and bioinformatics. My academic background includes a DVM, an MS in Molecular Biology and Biotechnology, and a PhD in Animal Biotechnology, followed by postdoctoral research at Boston Children's Hospital/Harvard University, Washington University in St. Louis, and Rutgers University.

My broader research interests span livestock genomics, RNA biology, functional genomics, host-pathogen biology, and reproducible computational workflows. I created this tutorial as a practical teaching resource for reviewers, students, and researchers who want to follow a realistic livestock-genomics workflow rather than a simplified cosmetic example. The goal is to make the full `FASTQ -> alignment -> SNP calling -> PCA -> GWAS` process understandable, reproducible, and biologically honest.

Links: [GitHub](https://github.com/ishaaq34) | [ORCID](https://orcid.org/0000-0003-1891-0654)  
For questions, comments, or feedback, contact: [ishaaq.raja@gmail.com](mailto:ishaaq.raja@gmail.com)

## What is included

- a full goat FASTQ-to-GWAS tutorial
- realistic metadata, environment, and QC structure
- MkDocs-ready rendering for local preview and GitHub publishing

Use the navigation menu to open the main tutorial.
