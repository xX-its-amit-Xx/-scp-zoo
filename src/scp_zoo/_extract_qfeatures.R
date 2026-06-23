#!/usr/bin/env Rscript
# Extract one assay (+ colData) from an scpdata QFeatures .Rda into CSVs.
#
# Usage:
#   Rscript _extract_qfeatures.R <in.Rda> <assay_name> <out_matrix.csv> <out_coldata.csv>
#
# The scpdata objects are S4 `QFeatures` containers. We deliberately access the
# slots directly (obj@ExperimentList@listData[[assay]]@assays@data@listData[[1]])
# so that this works with only base R + S4Vectors installed -- it does NOT
# require the QFeatures/SummarizedExperiment Bioconductor stack. This keeps the
# scp-zoo R dependency minimal.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("usage: Rscript _extract_qfeatures.R <in.Rda> <assay_name> <out_matrix.csv> [<out_coldata.csv>]")
}
infile     <- args[[1]]
assay_name <- args[[2]]
out_matrix <- args[[3]]
out_col    <- if (length(args) >= 4L) args[[4]] else NA_character_

e <- new.env()
load(infile, envir = e)              # handles xz-compressed RDX3 transparently
obj <- get(ls(e)[[1]], envir = e)

el <- obj@ExperimentList@listData
if (!assay_name %in% names(el)) {
  stop(sprintf("assay '%s' not found. Available: %s",
               assay_name, paste(names(el), collapse = ", ")))
}

se <- el[[assay_name]]
m  <- se@assays@data@listData[[1]]   # the quantitative matrix (features x cells)
write.csv(as.matrix(m), out_matrix)

if (!is.na(out_col)) {
  cd <- tryCatch(as.data.frame(obj@colData), error = function(err) NULL)
  if (!is.null(cd) && nrow(cd) > 0L) {
    write.csv(cd, out_col)
  } else {
    # No usable colData; write an empty placeholder so the caller can proceed.
    write.csv(data.frame(row.names = colnames(m)), out_col)
  }
}

cat(sprintf("extracted '%s': %d x %d\n", assay_name, nrow(m), ncol(m)))
