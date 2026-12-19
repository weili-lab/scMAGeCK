\name{scmageck_eff_estimate}
\alias{scmageck_eff_estimate}
\title{
Detect heterogeneous perturbation responses using the perturbation-response score (PS)
}
\description{
Use constrained linear least squares to calculate the perturbation-response
score (PS), which measures heterogeneous perturbation effects in single-cell
CRISPR screens (e.g., Perturb-seq, CROP-seq).
}
\usage{
scmageck_eff_estimate(
    rds_object,
    bc_frame = NULL,
    perturb_gene,
    non_target_ctrl,
    perturb_target_gene = NULL,
    scale_factor = 3,
    target_gene_min = 10,
    target_gene_max = 500,
    assay_for_cor = NULL,
    subset_rds = TRUE,
    scale_score = TRUE,
    perturb_gene_exp_id_list = NULL,
    lambda = 0,
    background_correction=FALSE,
    use_perturb_exp=TRUE,
    logfc.threshold=0.1,
    assay = NULL,
    log_base = 2
)

}
\arguments{
    \item{rds_object}{
    A Seurat or SingleCellExperiment object that contains the scRNA-seq
    dataset, or the path of an .rds file that holds one. The expression values
    have to be log-normalized (see \code{assay}).
    }
    \item{bc_frame}{
    A txt file to include cell identity information, generated from the cell
    identity collection step; or a corresponding data.frame. \code{NULL} (the
    default) uses the guide assignments stored in the object; see
    \code{BARCODE} in \code{\link{scmageck_rra}}.
    }
    \item{perturb_gene}{
    The list of perturbed genes. By default, all genes in the table are
    subject to regression.
    }
    \item{non_target_ctrl}{
    The list of genes (separated by ",") served as negative controls.
    }
    \item{perturb_target_gene}{
    The list of target genes for modeling.
    If null, will automatic search and identify the target genes.
    }
    \item{scale_factor}{
    The upper bound of the constraints. Must be a positive value.
    Default 3. Assign a higher value for a more continuous distribution
    of the signature scores.
    }
    \item{target_gene_min}{
    The minimum number of genes selected for target genes. If DEG analysis does not provide enough number of genes that reach this number, the algorithm will iteratively (at most 3 times) decrease LFC threshold to select more genes.
    }
    \item{target_gene_max}{
    The maximum number of genes selected for target genes.
    }
    \item{assay_for_cor}{
    Deprecated, with a warning: use \code{assay}.
    }
    \item{subset_rds}{
    Whether to return an R object that only contains cells that express guides
    targeting perturbed genes (or negative control genes).
    If TRUE, a gene column in metadata will be added (or updated) that assigns perturbed genes
    to single cells.
    Default: TRUE
    }
    \item{scale_score}{
    Whether to scale the scores for each gene to 1.
    Default: TRUE
    }
    \item{perturb_gene_exp_id_list}{
    If the perturbed_gene id is different from expression feature id,
    use this parameter to provide the corresponding expression features.
    Must be the same length as perturb_gene.
    Default: NULL
    }
    \item{lambda}{
    Sparse penalty (similar to the lambda value in LASSO regression). Must be non-negative.
    Default: 0
    }
    \item{background_correction}{
    Whether to extract background gene expression, which is estimated from negative control cells.
    Turn this option on will reduce false positives in datasets containing multiple cell types, where gene expressions may be largely different from different cell types.
    Default: False
    }
    \item{use_perturb_exp}{
    Whether to use the expression of perturbed gene in the estimation of efficiency score.
    If False, the perturbed gene (or the corresponding id in perturb_gene_exp_id_list) will be removed from estimating the score.
    Default: True
    }
    \item{logfc.threshold}{
    logfc threshold when determining the downstream targets of a perturbed gene.
    Default: 0.1
    }
    \item{assay}{
    The assay with log-normalized expression values. For a Seurat object, the
    Seurat assay (default: the default assay), whose \code{"data"} layer is
    used. For a SingleCellExperiment, the name of the assay (default
    \code{"logcounts"}).
    }
    \item{log_base}{
    SingleCellExperiment only: the base of the log-transformed values in
    \code{assay}, used for the fold changes of the target gene search. 2 (the
    default) for \code{scuttle::logNormCounts()}; \code{exp(1)} for values
    log-normalized by Seurat, e.g. after \code{Seurat::as.SingleCellExperiment()}.
    }

}
\value{
A list with the following elements:
    \item{eff_matrix}{The PS matrix, containing the PS of each cell for each
    perturbed gene.}
    \item{rds}{The input object with the PS added to its metadata (Seurat)
    or \code{colData} (SingleCellExperiment), in a column named
    \code{<perturbed gene>_eff}. If
    \code{subset_rds = TRUE}, it contains only cells that express guides
    targeting the perturbed genes or the negative controls.}
    \item{optimization_matrix}{The matrices used in the constrained
    optimization.}
    \item{target_gene_search_result}{The results of the target gene search for
    each perturbed gene.}
}
\section{Input objects}{
The target genes of a perturbed gene are the genes differentially expressed
between its cells and the negative-control cells. For a Seurat object they
are found with \code{Seurat::FindMarkers()}. For a SingleCellExperiment the
same test (Wilcoxon, with log2 fold changes computed as Seurat does) runs on
assay \code{assay}, so an object with the same data gives the same target
genes and scores; set \code{log_base} to match the log transformation.
Earlier versions switched a Seurat object to the RNA assay, with a warning;
the default assay is now used unless \code{assay} is given.
With \code{background_correction = TRUE}, the clusters come from
\code{Idents()} (Seurat) or \code{colLabels()} (SingleCellExperiment), and the
cluster distances from the UMAP embedding (\code{reducedDim(x, "UMAP")} for a
SingleCellExperiment).
}
\examples{
    # the barcode table and the Seurat object of the example data; a guide
    # matrix can be converted into a barcode table with
    # guidematrix_to_triplet(). If no cell names match, a 10x "-1" suffix is
    # removed from the cell names of the barcode table.
    BARCODE <- system.file("extdata", "barcode_rec.txt", package = "scMAGeCK")
    bc_frame <- read.table(BARCODE, header = TRUE, as.is = TRUE)
    RDS <- system.file("extdata", "singles_dox_mki67_v3.RDS",
        package = "scMAGeCK")

    set.seed(1)
    eff_object <- scmageck_eff_estimate(RDS, bc_frame, perturb_gene = "TP53",
        non_target_ctrl = "NonTargetingControlGuideForHuman")
    # the target genes found, and the scores of the TP53-perturbed cells
    eff_object$target_gene_search_result$TP53$target_gene_list
    summary(eff_object$rds$TP53_eff[eff_object$rds$gene == "TP53"])
}
