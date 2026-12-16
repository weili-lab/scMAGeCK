\name{scMAGeCK-package}
\alias{scMAGeCK-package}
\alias{scmageck}
\docType{package}
\title{
\packageTitle{scMAGeCK}
}
\description{
\packageDescription{scMAGeCK}
}
\details{

The DESCRIPTION file:
\packageDESCRIPTION{scMAGeCK}
\packageIndices{scMAGeCK}
    scMAGeCK is a computational model to identify genes associated with 
    multiple expression phenotypes from CRISPR screening coupled with 
    single-cell RNA sequencing data (CROP-seq).scMAGeCK is based on our 
    previous MAGeCK and MAGeCK-VISPR models for pooled CRISPR screens. 
    
    The scMAGeCK paper: Yang L, Zhu Y, Yu H, et al. scMAGeCK links
    genotypes with multiple phenotypes in single-cell CRISPR screens.
    Genome Biology 21, 19 (2020). \doi{10.1186/s13059-020-1928-4}.
}
\author{
\packageAuthor{scMAGeCK}

Maintainer: \packageMaintainer{scMAGeCK}
}

\keyword{ package }
\examples{
    ### BARCODE file contains cell identity information, generated from 
    ### the cell identity collection step
    BARCODE <- system.file("extdata","barcode_rec.txt",package = "scMAGeCK")
    ### RDS can be a Seurat object or local RDS file path that contains 
    ### the scRNA-seq dataset
    RDS <- system.file("extdata","singles_dox_mki67_v3.RDS",package = "scMAGeCK")
    
    target_gene <- "MKI67"
    
    rra_result <- scmageck_rra(BARCODE=BARCODE, RDS=RDS, GENE=target_gene,
                               LABEL='dox_mki67', NEGCTRL=NULL, KEEPTMP=FALSE,
                               PATHWAY=FALSE, SAVEPATH=NULL)
    head(rra_result)
    
    lr_result <- scmageck_lr(BARCODE=BARCODE, RDS=RDS, LABEL='dox_scmageck_lr', 
            NEGCTRL = 'NonTargetingControlGuideForHuman', PERMUTATION = 1000,
            SAVEPATH=NULL, LAMBDA=0.01)
    lr_score <- lr_result[1]
    lr_score_pval <- lr_result[2]
    head(lr_score_pval)
}
