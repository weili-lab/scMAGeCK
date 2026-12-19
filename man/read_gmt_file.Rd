\name{read_gmt_file}
\alias{read_gmt_file}
\title{
Read a gene set file in GMT format
}
\description{
Read a gene set file in the Broad Institute GMT format, where each line
describes one gene set (name, description, followed by its member genes,
tab-separated), and return it as a character matrix.
}
\usage{
read_gmt_file(gmt_path)
}
\arguments{
    \item{gmt_path}{
Path to a gene set file in GMT format.
}
}
\value{
    A character matrix with one column per gene set, named after the set,
    and one row per member position (\code{V3}, \code{V4}, ...). Sets with
    fewer genes are padded with empty strings. The description field of the
    GMT file is dropped.
}
\examples{
    gmt <- system.file("extdata", "test_symbols.gmt.txt", package = "scMAGeCK")
    gene_sets <- read_gmt_file(gmt)
}
