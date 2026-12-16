\name{pre_processRDS}
\alias{pre_processRDS}
\title{
Integrate sgRNA information into a Seurat object for downstream analysis
}
\description{
Pre-process the sgRNA count from previous step, and generate the sgRNA expression matrix.
}
\usage{
pre_processRDS(BARCODE, RDS, normalize = TRUE, scale = TRUE)
}
\arguments{
    \item{BARCODE}{
A txt file to include cell identity information, generated from the cell
identity collection step.
}
    \item{RDS}{
A Seurat object or local RDS file path that contains the scRNA-seq dataset.
Note that the dataset has to be normalized and scaled. pre_processRDS
supports Seurat objects only; for a SingleCellExperiment, store the guide
counts in \code{altExp(sce, "sgRNA")} instead (see
\code{\link{scmageck_rra}}).
}
    \item{normalize}{
Whether to perform normalization on sgRNA count matrix
}
    \item{scale}{
Whether to scale the normalized sgRNA count matrix
}
}
\value{
The Seurat object, with:
\itemize{
    \item an assay \code{"sgRNA_guides"} with the guide (sgRNA) UMI counts of
    each cell, CLR-normalized if \code{normalize = TRUE} and scaled if
    \code{scale = TRUE};
    \item an assay \code{"sgRNA"} with the same counts summed over the guides of
    each target gene;
    \item metadata columns \code{gene}, \code{sgrna} and \code{umi_count} with
    the guide assigned to each cell (the guide with the most UMIs; see
    \code{\link{assign_cell_identity}} to change this).
}
}
\examples{
    ### BARCODE file contains cell identity information, generated from the cell identity collection step
    BARCODE <- system.file("extdata","barcode_rec.txt",package = "scMAGeCK")

    ### RDS can be a Seurat object or local RDS file path that contains the scRNA-seq dataset
    RDS <- system.file("extdata","singles_dox_mki67_v3.RDS",package = "scMAGeCK")

    Demo <- pre_processRDS(BARCODE = BARCODE, RDS = RDS)
}
