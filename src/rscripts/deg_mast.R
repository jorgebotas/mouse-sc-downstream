#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(stringr)
})

# ---------- Global knobs ----------
batch_col     <- "orig.ident"  # batch / sample / replicate
celltype_col  <- "celltype"    # will be created from Idents() if missing
condition_col <- "exp"         # expected levels: "control", "IH"
# ----------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript deg_mast_seurat.R <input_rds_or_RData> <output_tsv>")
}
infile  <- args[1]
outfile <- args[2]

message("Reading Seurat object from: ", infile)
if (grepl("\\.rds$", infile, ignore.case = TRUE)) {
  obj <- readRDS(infile)
} else {
  load(infile)
  if (!exists("seuratObj")) stop("Loaded file did not define 'seuratObj'")
  obj <- seuratObj
}
stopifnot(inherits(obj, "Seurat"))
DefaultAssay(obj) <- "RNA"

# ---- Ensure celltype column (from Idents if absent) ----
if (!celltype_col %in% colnames(obj@meta.data)) {
  if (is.null(Idents(obj))) stop("Idents(obj) is NULL; set Idents to your cell types.")
  obj[[celltype_col]] <- as.character(Seurat::Idents(obj))
}
# Refresh metadata snapshot
md <- obj@meta.data

# ---- Sanity/required columns ----
if (!batch_col %in% colnames(md)) stop(paste0("Missing batch_col '", batch_col, "' in metadata."))
if (!celltype_col %in% colnames(md)) stop(paste0("Missing celltype_col '", celltype_col, "' in metadata."))
if (!condition_col %in% colnames(md)) stop(paste0("Missing condition_col '", condition_col, "' in metadata."))

# ---- Factors & QC covariates ----
obj[[batch_col]]     <- factor(obj[[batch_col]])
obj[[celltype_col]]  <- as.character(obj[[celltype_col]])
obj[[condition_col]] <- factor(obj[[condition_col]])
# Reference: control
if (any(levels(obj[[condition_col]]) %in% c("control","IH"))) {
  obj[[condition_col]] <- stats::relevel(obj[[condition_col]], ref = "control")
}

obj$detected <- Matrix::colSums(obj[["RNA"]]@counts > 0)
if (!"nCount_RNA" %in% colnames(obj@meta.data)) {
  obj$nCount_RNA <- Matrix::colSums(obj[["RNA"]]@counts)
}
if (!"percent.mt" %in% colnames(obj@meta.data)) {
  obj$percent.mt <- NA_real_
}

celltypes <- sort(unique(obj[[celltype_col]]))
message("condition_col: ", condition_col, " | batch_col: ", batch_col, " | celltype_col: ", celltype_col)
message("Cell types: ", paste(celltypes, collapse = ", "))

run_one_ct <- function(ct) {
  Idents(obj) <- obj[[celltype_col]]
  obj_ct <- subset(obj, idents = ct)

  levs <- levels(droplevels(obj_ct[[condition_col]][,1]))
  if (length(levs) < 2) {
    message("Skipping ", ct, " (fewer than 2 condition levels).")
    return(NULL)
  }
  # With ref="control", first level should be "control"
  ident1 <- levs[1]  # control
  ident2 <- levs[2]  # IH

  suppressWarnings({
    res <- FindMarkers(
      obj_ct,
      ident.1 = ident2,                 # IH
      ident.2 = ident1,                 # control
      group.by = condition_col,
      test.use = "MAST",
      latent.vars = c(batch_col,"detected","nCount_RNA","percent.mt"),
      logfc.threshold = 0,
      min.pct = 0
    )
  })
  if (nrow(res) == 0) return(NULL)

  res %>%
    rownames_to_column("gene") %>%
    mutate(
      celltype = ct,
      group1   = ident2,  # IH
      group2   = ident1   # control
    ) %>%
    relocate(celltype, gene, group1, group2)
}

all_res <- bind_rows(lapply(celltypes, run_one_ct))

if (is.null(all_res) || nrow(all_res) == 0) {
  warning("No DE results produced; writing empty file.")
  write.table(data.frame(), file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  # Seurat/MAST returns: p_val, avg_log2FC (here IH - control), pct.1, pct.2, p_val_adj, etc.
  write.table(all_res, file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
}
message("Done. Wrote: ", outfile)

