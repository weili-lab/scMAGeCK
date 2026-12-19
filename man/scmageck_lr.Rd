\name{scmageck_lr}
\alias{scmageck_lr}
\title{
Use linear regression to test the association of gene knockout with all possible genes
}
\description{
Use linear regression to estimate the effect of each perturbation on the
expression of every gene in the dataset.
}
\usage{
scmageck_lr(BARCODE = NULL, RDS, NEGCTRL, SELECT_GENE=NULL, LABEL = NULL,
PERMUTATION = NULL, SIGNATURE = NULL, SAVEPATH = NULL, LAMBDA = 0.01,GENE_FRAC=0.01,SLOT='scale.data',
assay = NULL)
}
\arguments{
    \item{BARCODE}{
A txt file to include cell identity information, generated from the cell
identity collection step; or a corresponding data.frame. \code{NULL} (the
default) uses the guide assignments stored in the object: for a
SingleCellExperiment, the guide counts in assay \code{counts} of
\code{altExp(RDS, "sgRNA")}, with the target gene of each guide in its \code{rowData} column \code{gene};
otherwise the metadata (\code{colData}) columns \code{gene} and \code{sgrna}
(and \code{umi_count}) written by \code{\link{assign_cell_identity}}, one
guide per cell.
LR uses every guide of a cell, so for cells with several guides use a
table or \code{altExp(RDS, "sgRNA")}.
}
    \item{RDS}{
A Seurat or SingleCellExperiment object that contains the scRNA-seq
dataset, or the path of an .rds file that holds one. A Seurat object has to
be normalized (and, for the default \code{SLOT}, scaled); for a
SingleCellExperiment, see \code{assay}.
}
    \item{NEGCTRL}{
The name of the genes (separated by ",") served as negative controls.
}
    \item{SELECT_GENE}{
The list of genes for regression. By default, all genes in the table are
subject to regression.
}
    \item{LABEL}{
The label of the output file.
}
    \item{PERMUTATION}{
The number of permutations for p value calculation.
}
    \item{SAVEPATH}{
Directory to save the results to, created if needed. The default,
\code{NULL}, saves nothing and only returns the results.
}
    \item{LAMBDA}{
A parameter for the LR model for ridge regression. Default: 0.01.
}
    \item{GENE_FRAC}{
A parameter for filtering low expressed genes. By default, only genes
that have expressions in at least that fractions of cells (in raw count table) are kept.
If raw count table is not found, the expression values used for the regression
are checked instead: genes are kept when their value is above zero in at least
that fraction of cells, or, for scaled (centered) values, at least zero.
Default: 0.01.
}
    \item{SIGNATURE}{
A GMT text file. The format must be as follows: (1) Column 1: name of gene set;
(2) Column 2: empty, or information about the gene set, e.g. its source;
(3) Column 3 and onwards: ids of genes belonging to a particular gene set.
Note that this parameter for applying LR model for the gene set analysis.
Reference: http://software.broadinstitute.org/cancer/software/gsea/wiki/index.php/Data_formats
}
    \item{SLOT}{
Seurat objects only: the layer of the assay to use, \code{"scale.data"}
(default), \code{"data"} or \code{"counts"}. See \code{GetAssayData} in
Seurat. Ignored for a SingleCellExperiment, which uses \code{assay}.
}
    \item{assay}{
The assay to use. For a Seurat object, the name of the Seurat assay
(default: the default assay), read from layer \code{SLOT}. For a
SingleCellExperiment, the name of the assay (default \code{"logcounts"}).
Genes are filtered on the raw counts (the \code{"counts"} layer, or the
\code{"counts"} assay of a SingleCellExperiment if there is one). The
coefficients scale with the values used: log2 \code{logcounts} give
coefficients \eqn{1/\log 2} times those of Seurat's natural-log
\code{"data"} layer, with the same p values.
}
}
\value{
If SIGNATURE is set as NULL (default): returns a list  of lr results, including:
        beta score (as a data.frame),
        the associated p value (as a data.frame), and
        the regression matrix that is used for linear regression.

If SIGNATURE is set: returns a list of signature results, including:
        signature result (as a data.frame), and
        the regression matrix that is used for linear regression.
}
\examples{
    ### BARCODE file contains cell identity information, generated from the cell identity collection step
    BARCODE <- system.file("extdata","barcode_rec.txt",package = "scMAGeCK")

    ### RDS can be a Seurat object or local RDS file path that contains the scRNA-seq dataset
    RDS <- system.file("extdata","singles_dox_mki67_v3.RDS",package = "scMAGeCK")

    lr_result <- scmageck_lr(BARCODE=BARCODE, RDS=RDS, LABEL='dox_scmageck_lr', SIGNATURE = NULL,
            NEGCTRL = 'NonTargetingControlGuideForHuman', PERMUTATION = 1000, SAVEPATH=NULL, LAMBDA=0.01)
    lr_score <- lr_result[1]
    lr_score_pval <- lr_result[2]
    head(lr_score_pval)
}
