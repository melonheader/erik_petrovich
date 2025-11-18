# Do not need to run this, renv is already specified in the lockfile
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}
##
renv::init()
options(
  repos = c(
    r_universe = "https://satijalab.r-universe.dev",
    CRAN = "https://cran.rstudio.com"
  ),
  timeout = 1e6,
  download.file.method = "libcurl",
  BioC_mirror = "https://bioconductor.org"
)
##
renv::install("jsonlite")
renv::install("readr")
renv::install("purrr")
renv::install("HDF5Array")
renv::install("dplyr@1.1.4")
renv::install("SeuratObject@4.1.4",
              repos = c("https://satijalab.r-universe.dev", getOption("repos")))
renv::install("Seurat@4.4.0",
              repos = c("https://satijalab.r-universe.dev", getOption("repos")))
##
if (!require("BiocManager", quietly = TRUE)){
  install.packages("BiocManager")
}
##
options(repos = BiocManager::repositories())
BiocManager::install("GenomeInfoDb", force=TRUE)
BiocManager::install("DropletUtils")
##
#BiocManager::install("org.Hs.eg.db") <- PIECE OF SHIT DOESN'T WORK STILL
renv::snapshot()



