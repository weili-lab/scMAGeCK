# scMAGeCK 0.99.6

* Vignette: new section "Guide counts in a SingleCellExperiment" that
  documents the layout of `altExp(sce, "sgRNA")` (guide IDs as row names, a
  `counts` assay, the target gene of each guide in `rowData()$gene`), which
  functions read it, and that it takes precedence over the `colData`
  assignments written by `assign_cell_identity()`.
* `scmageck_best_lambda()` read the `gene` metadata column with `$`, which
  also matches a column whose name starts with "gene" (such as `geneID`), so
  an object without a `gene` column could silently use another column as the
  guide assignments. It now requires the exact `gene` column, as documented.
* Vignette: the comparison with Mixscape and sceptre no longer calls them
  Bioconductor or CRAN packages (sceptre is installed from GitHub) and says
  where each is available.
* New `inst/CITATION` file: `citation("scMAGeCK")` now cites the scMAGeCK
  paper (Yang et al., Genome Biology 2020).

# scMAGeCK 0.99.5

Bioconductor review, round 2: vignette, examples and wrap-up.

* Vignette rewritten as a narrative workflow: the input data (barcode table
  format, expected state of the Seurat or SingleCellExperiment object,
  storing guide assignments in the object), RRA and LR with their output,
  gene signatures, `pre_processRDS()` and `featurePlot()`, `selectPlot()`,
  the perturbation-response score (`scmageck_eff_estimate()`,
  `scmageck_best_lambda()`) and SingleCellExperiment input; and a comparison
  with Mixscape and sceptre.
* Examples: no more `\donttest{}`; the examples of `featurePlot()`,
  `selectPlot()`, `scmageck_eff_estimate()` and `scmageck_best_lambda()` run
  on the example data in a few seconds. The `scmageck_eff_estimate()`
  example no longer uses the deprecated `assay_for_cor`.
* `selectPlot(TYPE = "lr")` found no gene in a `scmageck_lr()` result (the
  columns were read with a `score.` prefix), and would have plotted the
  `NegCtrl` intercept as a perturbation. Both fixed; the single-gene plot no
  longer triggers a ggplot2 warning.
* `read_gmt_file()` splits lines on tabs only (descriptions may contain
  spaces), keeps a matrix for a single gene set, no longer prints "Read N
  items", and stops with a clear error for an empty file.
* Seurat objects are passed to `UpdateSeuratObject()` only when they were
  saved with an older SeuratObject version, which avoids repeated, verbose
  updates.
* The package help page cites the scMAGeCK paper (Genome Biology 2020).
* BiocCheck style notes: R code restyled with 4-space indents and `<-`
  assignment; no `paste()` in conditions, no `1:n`, no tabs. Remaining
  notes: 13 functions longer than 50 lines and long lines.

# scMAGeCK 0.99.4

Bioconductor review, round 2: SingleCellExperiment support.

* `scmageck_rra()`, `scmageck_lr()`, `scmageck_eff_estimate()`,
  `scmageck_best_lambda()`, `assign_cell_identity()` and
  `guidematrix_to_triplet()` accept a SingleCellExperiment as well as a
  Seurat object. All reads and writes of the object go through one internal
  layer (`R/accessors.R`); Seurat objects are handled exactly as before.
  `featurePlot()` and `pre_processRDS()` remain Seurat-only and say so.
* New argument `assay`: the Seurat assay (default: the default assay, read
  from layer `SLOT`), or the SingleCellExperiment assay (default
  `"logcounts"`). `SLOT` applies to Seurat objects only; for a
  SingleCellExperiment it is ignored, so `SLOT = "counts"` cannot override
  `assay`.
* Guide assignments can be stored in the object: with `BARCODE = NULL` (now
  the default) the functions use the guide counts in assay `counts` of
  `altExp(sce, "sgRNA")`,
  with each guide's target gene in its `rowData` column `gene`; otherwise
  the metadata / `colData` columns `gene` and `sgrna` written by
  `assign_cell_identity()`.
* `scmageck_eff_estimate()`: for a SingleCellExperiment, the target genes
  are found with the same test as Seurat's `FindMarkers()` (Wilcoxon, with
  Seurat's log2 fold changes), run on the expression matrix; the new
  argument `log_base` (default 2, for `scuttle::logNormCounts()`) gives the
  log base of the values. On the same data, Seurat and SingleCellExperiment
  input give the same target genes and scores. Background correction uses
  `colLabels()` and `reducedDim(x, "UMAP")` for a SingleCellExperiment. The
  scores are returned in `colData`.
* `scmageck_eff_estimate()` no longer switches a Seurat object to the RNA
  assay (it used to, with a warning): it uses the default assay, or `assay`.
  `assay_for_cor` is deprecated, with a warning, in favour of `assay`.
  `scmageck_best_lambda()` gains `assay` and `log_base`, passed on to
  `scmageck_eff_estimate()`, and no longer forces RNA either.
* `scmageck_lr()`: when the object has no raw counts (e.g. a
  SingleCellExperiment with only `logcounts`), the `GENE_FRAC` filter on
  nonnegative values now keeps genes above 0 in enough cells; it used to
  keep every gene, including all-zero genes, which got p-values of 0.
  Centered (scaled) values are filtered as before.
* Removed the correlation-based target gene search in `select_target_gene()`,
  which had been switched off (`& FALSE`), with its helper
  `get_exp_cor_frame()`, and `getscaledata()`, replaced by the accessors.
* Imports SingleCellExperiment, SummarizedExperiment and Matrix.
* DESCRIPTION: removed the authors of `rngs.*` and `rvgs.*` and the mention
  of `words.*`, whose files were deleted in 0.99.3.
* Tests compare Seurat and SingleCellExperiment input for RRA, LR, effect
  estimation (with and without background correction) and
  `scmageck_best_lambda()`, check `BARCODE = NULL` and pin the Seurat target
  genes found by 0.99.3.

# scMAGeCK 0.99.3

Bioconductor review, round 2 (R code). In progress.

* RRA now runs in memory. The bundled MAGeCK RRA code was called as if it were
  the standalone RRA program: R wrote the ranking and control lists to
  temporary files in the working directory, the C++ code parsed a
  command-line-style argument vector, wrote a result file, and R read it back
  and deleted the files with `system("rm")`. It is now called through a
  single Rcpp function that takes R vectors and returns the results, with no
  files and no console output.
* The RRA permutation null now draws from R's random number generator
  instead of a private generator with a fixed seed, so results follow
  `set.seed()`. RRA scores (`lo_value`) are unchanged; p-values and FDRs
  differ from 0.99.2 within Monte Carlo error (on the package's example data,
  by at most 0.006 in p). Before this switch, the new code was checked to
  give results identical to 0.99.2.
* Fixed a crash (or, at best, wrong p-values) when one R session ran RRA with a
  negative control gene and later without one: the old C++ code kept the
  control list in global state between calls. A control gene with no cells
  now falls back to a uniform null with a warning instead of reading invalid
  memory.
* `scmageck_rra()`: `RRAPATH` and `KEEPTMP` are deprecated and ignored, with a
  warning when set.
* Removed unused C++ code (file parsing, command-line handling, the
  probability-weighted score, a second permutation scheme, the separate
  random-number library and `rcpp_hello_world()`): about 2,700 lines of C++
  down to under 600.
* `scmageck_rra()` with several genes in `GENE` (for example
  `"MKI67,TP53"`) returned after the first gene; it now tests every gene and
  returns one table, with the gene tested in a new first column,
  `target_gene`. With `SIGNATURE` it returned the working directory (the
  value of `setwd()`); it now returns the results, with the gene set in a
  first column `gene_set`, and no longer changes the working directory. A
  missing pathway gene now gives an error instead of calling `quit()`; a
  missing gene in `GENE` gives a warning.
* `scmageck_rra()` and `scmageck_lr()` no longer write files by default:
  `SAVEPATH` now defaults to `NULL` (was `"./"`). `scmageck_lr()` with
  `SIGNATURE` wrote its result even with `SAVEPATH = NULL`.
* `scmageck_lr()` failed on Seurat v5 objects created with Seurat 5 or later
  ("GetAssayData doesn't work for multiple layers in v5 assay").
* `ASSIGNMETHOD` in `scmageck_rra()` is checked with `match.arg()`.
* `pre_processRDS()` returned nothing (or `NULL`); it now returns the
  updated Seurat object, as documented. The documentation now gives the
  correct assay names, `sgRNA` and `sgRNA_guides`.
* `selectPlot()` compared the number of cells passing the cutoff
  (`goodsgrna`) with `CUTOFF` instead of `QUALITY` for the first RRA table.
* `featurePlot(TYPE = "Den")` returned `NULL`, and failed with current Seurat,
  which names the UMAP columns `umap_1`/`umap_2`; it now returns the plot.
* `featurePlot()` and `selectPlot()` had default `TYPE` values that were
  undefined variables (`plot.type`, `select.type`); `TYPE` now defaults to
  the first allowed value and is checked with `match.arg()`.
* Messages from `scmageck_eff_estimate()` and target-gene selection used
  `warnings()`, which prints the last warnings instead of raising one; they
  are now warnings.
* `scmageck_best_lambda()` failed with "No cells found" on the package's
  example data, as did `assign_cell_identity()` silently (every cell got
  `NA`): barcode files from 10x Genomics name cells with a trailing `-1` that
  the Seurat object may not use. All functions now share one cell-name
  matching step that removes the suffix when no names match.
* `scmageck_best_lambda()` drew its pseudogene cells from all cells instead
  of the non-targeting control cells, as described; it now samples control
  cells only, uses `message()` instead of `print()`, and stops with a clear
  error if the object has no `gene` metadata.
* `ASSIGNMETHOD` in `assign_cell_identity()` is checked with `match.arg()`.
* `guidematrix_to_triplet()` returned a table without the `gene` column that
  every other function requires; a new argument `guide_to_gene` gives the
  target gene of each guide (by default each guide is its own target). It
  also referred to the input path instead of the loaded object when checking
  cell names, and used the deprecated `dgTMatrix` class.
* `scmageck_lr()` assigned guides to cells by row position in the guide
  matrix, which shifted the assignments when the guide table contained cells
  missing from the expression layer; it now matches cells by name.
* `selectPlot()` gains `TARGET` to choose one gene or gene set from the
  stacked results that `scmageck_rra()` now returns for several targets.
* Removed eight unused internal functions (`plot_gi_genes`,
  `plot_single_genes`, `sel_lr`, `sel_rra`, `violin_plot`, `dis_grna`,
  `prepare_matrix_for_pair_reg`, `prepare_matrix_for_pair_reg_indmat`).
* Added unit tests (testthat) for RRA, including a pure-R reference for the
  RRA scores, and for `scmageck_rra()`, `scmageck_lr()`,
  `pre_processRDS()`, `featurePlot()` and `selectPlot()` on a simulated
  Seurat v5 object.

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
