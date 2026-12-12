# scMAGeCK 0.99.2

Bioconductor review, round 2 (packaging, namespace and documentation; no
change in behaviour).

* `DESCRIPTION`: `Depends: R (>= 4.6.0)`; maintainer ORCID; `BiocStyle` added to
  Suggests; authors and copyright holders credited (Dana-Farber Cancer
  Institute for the RRA code from MAGeCK; Children's National Hospital and
  University of Maryland).
* Licensing: the bundled RRA C++ sources from MAGeCK (BSD-licensed) carried
  "All rights reserved" headers; they now state that they are distributed
  under the package's BSD 2-Clause License. `LICENSE` lists all copyright
  holders.
* `NAMESPACE`: blanket `import(Seurat)`, `import(ggplot2)` and `import(utils)`
  replaced with selective `importFrom()`. Added the previously missing
  `DefaultAssay<-` (Seurat) and `plot` (graphics) imports.
* Removed the build products `inst/doc/` and `vignettes/scMAGeCK.html` from
  version control.
* Vignette: uses `BiocStyle::html_document`; new Installation section; removed
  the instructions to build an external RRA executable (RRA is built in);
  hand-pasted RRA and LR result tables replaced by evaluated output; the LR
  output section now describes the returned list.
* Man pages: removed leftover `echo "..."` text and outdated `RRAPATH`
  instructions; `RRAPATH` documented as ignored; `scmageck_eff_estimate`
  `\value` uses `\item`; the `selectPlot` RRA example now runs; typo fixes.
* Added an R-universe GitHub Actions workflow that runs the Bioconductor
  build and checks (including BiocCheck) on every push and pull request.

# scMAGeCK 0.99.1

* BiocCheck cleanup for Bioconductor review: runnable examples added to
  `guidematrix_to_triplet`, `scmageck_best_lambda` and `scmageck_eff_estimate`;
  `\value` sections added to `assign_cell_identity`, `featurePlot`, `selectPlot`;
  `1:n` replaced with `seq_len()`/`seq_along()`; `biocViews: Sequencing` added;
  expanded package Description; vignette chunk labels + `sessionInfo()`.

# scMAGeCK 0.99.0

* Full compatibility with Seurat v5 / SeuratObject >= 5.
  - Seurat objects are updated with `UpdateSeuratObject()` on read, so
    objects saved by older Seurat versions no longer error with
    `no slot of name "images"`.
  - Replaced the defunct `slot=` argument of `GetAssayData()` and
    `FetchData()` with `layer=` (defunct in SeuratObject >= 5.4).
  - The bundled example object is now stored in the Seurat v5 format.
* `DESCRIPTION` now requires `Seurat (>= 5.0.0)`.
* Compiled code (RRA) now writes diagnostics to the R console via
  `Rcpp::Rcout`/`Rcpp::Rcerr`/`Rprintf` instead of `std::cout`/`printf`.
* R CMD check / BiocCheck clean-up (dead code, namespace, docs, examples).
* Version reset to 0.99.0 for Bioconductor resubmission.
