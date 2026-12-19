\name{guidematrix_to_triplet}
\alias{guidematrix_to_triplet}
\title{
Convert a guide matrix into a cell, barcode, read and UMI count data frame
}
\description{
Convert guide matrix into a dataframe, where columns include cell, barcode,
read count and UMI count.
}
\usage{
guidematrix_to_triplet(count_mat, RDS, guide_to_gene = NULL)
}
\arguments{
    \item{count_mat}{
A guide count matrix (dense or sparse) where columns are cell names and rows
are guide names.
}
    \item{RDS}{
A Seurat or SingleCellExperiment object, or the path of an .rds file that
holds one. Used to check that the column names of \code{count_mat} are cell
names.
}
    \item{guide_to_gene}{
The target gene of each guide: either a named character vector (names are
guide names, values are genes) or a data frame with the columns
\code{barcode} and \code{gene}. If \code{NULL} (default), each guide is
treated as its own target gene.
}
}
\value{
    A data frame with one row per cell and guide with a non-zero count, and the
    columns \code{cell}, \code{barcode} (guide), \code{gene} (target gene),
    \code{read_count} and \code{umi_count} (both the count from
    \code{count_mat}), in the format expected by \code{\link{scmageck_rra}},
    \code{\link{scmageck_lr}} and the other functions.
}
\examples{
    ### a guide-by-cell count matrix; column names must be cell names in the Seurat object
    RDS <- system.file("extdata", "singles_dox_mki67_v3.RDS", package = "scMAGeCK")
    obj <- readRDS(RDS)
    cells <- head(colnames(obj), 4)
    count_mat <- matrix(c(3, 0, 2, 0,
                            0, 5, 0, 1),
                        nrow = 2, byrow = TRUE,
                        dimnames = list(c("sgRNA_A", "sgRNA_B"), cells))
    triplets <- guidematrix_to_triplet(count_mat, obj,
        guide_to_gene = c(sgRNA_A = "GENE_A", sgRNA_B = "GENE_B"))
    head(triplets)
}
