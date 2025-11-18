downloadables <- list(
    list(
      url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE198864&format=file&file=GSE198864%5Falveolar%5Forganoids%2Erds%2Egz",
      dest = file.path("data", "GSE198864_alveolar_organoids.rds.gz"),
      type = "https"
    ),
    list(
      url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE198864&format=file&file=GSE198864%5Fbronchial%5Forganoids%2Erds%2Egz",
      dest = file.path("data", "GSE198864_bronchial_organoids.rds.gz"),
      type = "https"
    ),
    list(
      url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE198864&format=file&file=GSE198864%5Flung%5Fcombined%5Fall%2Erds%2Egz",
      dest = file.path("data", "data\GSE198864_bronchial_organoids.rds.gz"),
      type = "https"
    ),
    list(
      url = "https://drive.google.com/file/d/1Z9b9NX_AL72DOAxYm2-MCGTa5pE7THq1/view?usp=sharing",
      dest = file.path("data", "annot", "GRCh38_geneAnn.tsv"),
      type = "gdrive"
    )
  )

check_n_download <- function(files_to_download) {
  if (!dir.exists(file.path("data", "annot"))) dir.create(file.path("data", "annot"), recursive = TRUE)
  pb <- txtProgressBar(min = 0, max = length(files_to_download), style = 1)
  
  for (i in seq_along(files_to_download)) {
    file_info <- files_to_download[[i]]
    
    if (!file.exists(file_info$dest)) {
      tryCatch({
        if (requireNamespace("curl", quietly = TRUE)) {
          curl::curl_download(
            file_info$url, 
            file_info$dest, 
            quiet = FALSE
          )
        } else {
          download.file(
            file_info$url, 
            file_info$dest, 
            mode = "wb", 
            quiet = FALSE
          )
        }
      }, error = function(e) {
        message(sprintf("Error with %s: %s", file_info$dest, e$message))
      })
    }
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  message("Download process completed!")
}



bundleOutputs <- function(
  out_dir,
  data,
  barcodes = colnames(data),
  cell_type = "cell_type",
  subset = 1:length(barcodes)
) {

  if (require("data.table", quietly = TRUE)) {
    data.table::fwrite(
      data.table::data.table(
        barcode = barcodes,
        annotation = unlist(data[[cell_type]])
      )[subset, ],
      file.path(out_dir, "annotations.csv")
    )
  } else {
    write.table(
      data.frame(
        barcode = barcodes,
        annotation = unlist(data[[cell_type]])
      )[subset, ],
      file.path(out_dir, "annotations.csv"),
      sep = ",", row.names = FALSE
    )
  }

  bundle <- file.path(out_dir, paste0(basename(out_dir), ".zip"))

  utils::zip(
    bundle,
    list.files(out_dir, full.names = TRUE),
    zip = "zip"
  )

  if (file.info(bundle)$size / 1e6 > 2000) {
    warning(
      "The output file is more than 2G and will need to be subset further."
    )
  }
}


convert_to_tenx <- function(
  path_to_rds,
  path_to_gtf_tsv,
  outdir_prefix = "",
  cell_type_col = "celltype"
) {
  experiment_name = tools::file_path_sans_ext(basename(file.path(path_to_rds)))
  seurat_obj <- readRDS(file.path(path_to_rds))
  ## check the all counts are ... counts
  all.equal(
    GetAssayData(
      object = seurat_obj, assay = "RNA", slot = "counts"
    )@x,
    as.integer(
      GetAssayData(object = seurat_obj, assay = "RNA", slot = "counts")@x
    )
  )
  ## Check for gene_names/ids --> only gene names provided
  head(rownames(seurat_obj))
  ## Are there gene_ids in meta? --> no
  dplyr::glimpse(GetAssay(seurat_obj)@meta.features)
  ## 10x require both --> append
  gene_annot <- read_tsv(
    file.path(path_to_gtf_tsv)
  )
  gene_annot <- gene_annot %>% dplyr::filter(type == "gene")
  gene_lookup <- setNames(gene_annot$gene_id, gene_annot$gene_name)
  ensembl_ids <- gene_lookup[rownames(seurat_obj)]
  seurat_obj[["RNA"]]@meta.features$ensembl_gene_id <- ensembl_ids
  ## appended succesfully
  dplyr::glimpse(GetAssay(seurat_obj)@meta.features)

  ## downsample if needed
  sset <- seq_len(ncol(seurat_obj))
  if (length(sset) >= 50000) {
    message("subsetting...")
    ssample_rate <- 49900 / length(sset)
    message(paste0(length(sset), "-->", ssample_rate * length(sset)))
    sset <- sample(sset, ssample_rate * length(sset))
  }

  # write the xenium version
  write10xCounts(
    file.path(outdir_prefix, experiment_name),
    GetAssayData(seurat_obj, assay = "RNA", slot = "counts"),
    gene.id = GetAssay(seurat_obj)@meta.features[["ensembl_gene_id"]],
    gene.symbol = rownames(seurat_obj),
    barcodes = colnames(seurat_obj),
    type = "sparse",
    version = "3"
  )
  bundleOutputs(
    out_dir = file.path(outdir_prefix, experiment_name),
    data = seurat_obj,
    cell_type = cell_type_col,
    subset = sset
  )
}
