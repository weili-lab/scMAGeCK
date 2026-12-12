# scMAGeCK [![DOI](https://zenodo.org/badge/217109402.svg)](https://zenodo.org/badge/latestdoi/217109402)

## Introduction

scMAGeCK is a computational model to identify genes associated with multiple expression phenotypes from CRISPR screening coupled with single-cell RNA sequencing data (e.g., CROP-seq). The method is described in [Yang et al., Genome Biology 2020](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-020-1928-4).

This repository holds the scMAGeCK R package: its source code, documentation, issue tracker and the Bioconductor submission. Demos, the `cropseq_count.py` sgRNA counting program, additional pre-processing pipelines and the Docker image are in the [scMAGeCK Bitbucket repository](https://bitbucket.org/weililab/scmageck), whose README also explains the input and output files.

## Installation

scMAGeCK requires R (>= 4.6.0) and Seurat (>= 5.0.0). Install the current version from GitHub:

    install.packages("remotes")
    remotes::install_github("weili-lab/scMAGeCK")

scMAGeCK is being resubmitted to Bioconductor; once accepted it can also be installed with `BiocManager::install("scMAGeCK")`.

## Getting started

See the package vignette (`vignettes/scMAGeCK.Rmd`) and the help pages (`?scmageck_rra`, `?scmageck_lr`). Questions and bug reports: [GitHub issues](https://github.com/weili-lab/scMAGeCK/issues).
