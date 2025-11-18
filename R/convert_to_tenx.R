##
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}
if (file.exists("renv")) {
  renv::load()
}
if (file.exists("renv.lock")) {
  renv::restore()
} else {
  message("No renv.lock file found!")
}
##
set.seed(42)
##
library(Seurat)
library(dplyr)
library(readr)
library(purrr)
library(DropletUtils)
source(file.path("R", "auxiliary.R"))
## ---------------------------------------------------------------------
check_n_download(downloadables)
## ---------------------------------------------------------------------
purrr::map2(
  list.files(file.path("data"), pattern="rds", full.names=TRUE),
  c("celltype", "celltype", "cluster"),
  convert_to_tenx(
    path_to_rds = .x,
    path_to_gtf_tsv = file.path("data", "annot", "GRCh38_geneAnn.tsv"),
    outdir_prefix = "data",
    cell_type_col = .y
  )
)