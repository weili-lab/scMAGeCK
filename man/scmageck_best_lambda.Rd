\name{scmageck_best_lambda}
\alias{scmageck_best_lambda}
\title{
Find the best lambda using negative controls
}
\description{
This function identifies the best value for lambda, a tuning parameter used in a modeling approach that uses negative controls. Negative controls are samples or features that should not have any meaningful association with the outcome of interest. This approach can be useful in situations where there may be confounding factors or batch effects that can affect the results of a model.
}
\usage{
scmageck_best_lambda(
  rds_object,
  bc_frame = NULL,
  non_target_ctrl = "NT",
  lambda_seq = 10^seq(-3, 3, length = 10),
  pseudogene_label = "PSEUDO_GENE",
  pseudogene_num = 250,
  assay = NULL,
  log_base = 2
)
}
\arguments{
  \item{rds_object}{
  A Seurat or SingleCellExperiment object that contains the scRNA-seq
  dataset, or the path of an .rds file that holds one.
  }
  \item{bc_frame}{
  A txt file or corresponding data.frame that includes cell identity
  information generated from the cell identity collection step. \code{NULL}
  (the default) uses the guide assignments stored in the object; see
  \code{BARCODE} in \code{\link{scmageck_rra}}.
  }
  \item{non_target_ctrl}{
  A character vector or string containing a comma-separated list of genes that serve as negative controls.
  }
  \item{lambda_seq}{
  A sequence of lambda values to test. Defaults to 10^seq(-3, 3, length = 10).
  }
  \item{pseudogene_label}{
  A character string to be used as a pseudogene to evaluate the false positive rate. The default value for pseudogene_label is PSEUDO_GENE.
  }
  \item{pseudogene_num}{
  The number of non-targeting control cells relabelled as a pseudogene for
  false positive rate evaluation. The default is 250. If there are no more
  control cells than this, half of them are used, with a warning.
  }
  \item{assay}{
  Passed to \code{\link{scmageck_eff_estimate}}: the assay with
  log-normalized values (default: the default Seurat assay, or
  \code{"logcounts"} for a SingleCellExperiment).
  }
  \item{log_base}{
  Passed to \code{\link{scmageck_eff_estimate}}. SingleCellExperiment only:
  the base of the log-transformed values in \code{assay}; 2 (the default) for
  \code{scuttle::logNormCounts()}, \code{exp(1)} for values log-normalized by
  Seurat, e.g. after \code{Seurat::as.SingleCellExperiment()}.
  }
}
\value{
A data frame with one row per lambda (row names: the lambda values) and the
columns \code{fp}, the fraction of pseudogene cells classified as perturbed
(effect > 0.5), and \code{log10(lambda)}. The function also plots the false
positive rate against \code{log10(lambda)}. The pseudogene cells are drawn at
random; call \code{set.seed()} first for reproducible results. The object
must have a \code{gene} metadata column, as added by
\code{\link{assign_cell_identity}} or \code{\link{pre_processRDS}}.
}
\seealso{
\code{\link{scmageck_eff_estimate}} \href{https://github.com/weili-lab/scMAGeCK}{scMAGeCK on GitHub}
}
\examples{
    RDS <- system.file("extdata", "singles_dox_mki67_v3.RDS", package = "scMAGeCK")
    BARCODE <- system.file("extdata", "barcode_rec.txt", package = "scMAGeCK")
    lambda_seq <- 10^seq(-2, 2, length = 5)

    # the cross-validation over lambda is time consuming
    \donttest{
      obj <- assign_cell_identity(BARCODE, readRDS(RDS))
      bc_frame <- read.table(BARCODE, header = TRUE, as.is = TRUE)
      lambda_df <- scmageck_best_lambda(obj, bc_frame,
                        non_target_ctrl = "NonTargetingControlGuideForHuman",
                        lambda_seq = lambda_seq, pseudogene_num = 100)
    }
}
