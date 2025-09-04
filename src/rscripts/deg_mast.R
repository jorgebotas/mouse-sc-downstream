#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(stringr)
})

# =======================
# Global configuration
# =======================
batch_col     <- "orig.ident"  # sample/batch column (default)
celltype_col  <- "celltype"    # will be created from Idents() if missing
condition_col <- "exp"         # expected levels: "control", "IH" (we set control as reference)

# =======================
# CLI args
# =======================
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
  load(infile)  # should create 'seuratObj'
  if (!exists("seuratObj")) stop("Loaded file did not define 'seuratObj'")
  obj <- seuratObj
}
stopifnot(inherits(obj, "Seurat"))
DefaultAssay(obj) <- "RNA"

# =======================
# Ensure required metadata (use vectors, not 1-col data.frames)
# =======================

# 1) Cell type column; pull from Idents() if missing
if (!celltype_col %in% colnames(obj@meta.data)) {
  idv <- Idents(obj)
  if (is.null(idv)) stop("Idents(obj) is NULL; set Idents to your cell types.")
  obj@meta.data[[celltype_col]] <- as.character(idv)
  obj[[celltype_col]] <- obj@meta.data[[celltype_col]]
}

# 2) Required columns present?
if (!batch_col %in% colnames(obj@meta.data)) {
  stop(paste0("Missing batch_col '", batch_col, "' in metadata."))
}
if (!condition_col %in% colnames(obj@meta.data)) {
  stop(paste0("Missing condition_col '", condition_col, "' in metadata."))
}

# 3) Coerce to correct types (operate on vectors!)
obj@meta.data[[batch_col]]     <- factor(obj@meta.data[[batch_col]])
obj@meta.data[[celltype_col]]  <- as.character(obj@meta.data[[celltype_col]])
obj@meta.data[[condition_col]] <- factor(obj@meta.data[[condition_col]])

# Set reference so control is baseline
if (all(c("control","IH") %in% levels(obj@meta.data[[condition_col]]))) {
  obj@meta.data[[condition_col]] <- stats::relevel(obj@meta.data[[condition_col]], ref = "control")
}

# Mirror back through $ accessor (convenience; keeps Seurat consistent)
obj[[batch_col]]     <- obj@meta.data[[batch_col]]
obj[[celltype_col]]  <- obj@meta.data[[celltype_col]]
obj[[condition_col]] <- obj@meta.data[[condition_col]]

# =======================
# QC covariates
# =======================
obj$detected <- Matrix::colSums(obj[["RNA"]]@counts > 0)
if (!"nCount_RNA" %in% colnames(obj@meta.data)) {
  obj@meta.data[["nCount_RNA"]] <- Matrix::colSums(obj[["RNA"]]@counts)
  obj[["nCount_RNA"]] <- obj@meta.data[["nCount_RNA"]]
}
if (!"percent.mt" %in% colnames(obj@meta.data)) {
  obj@meta.data[["percent.mt"]] <- rep(NA_real_, ncol(obj))
  obj[["percent.mt"]] <- obj@meta.data[["percent.mt"]]
}

# =======================
# Per-celltype MAST via Seurat::FindMarkers
# =======================
celltypes <- sort(unique(obj@meta.data[[celltype_col]]))
message("condition_col: ", condition_col, " | batch_col: ", batch_col, " | celltype_col: ", celltype_col)
message("Cell types (n=", length(celltypes), "): ", paste(celltypes, collapse = ", "))

run_one_ct <- function(ct) {
  # Set identities explicitly with a VECTOR (avoid data.frame pitfalls)
  Idents(obj) <- obj@meta.data[[celltype_col]]
  obj_ct <- subset(obj, idents = ct)

  # Determine condition levels in this cell type subset
  levs <- levels(droplevels(obj_ct@meta.data[[condition_col]]))
  if (length(levs) < 2) {
    message("Skipping ", ct, " (fewer than 2 condition levels).")
    return(NULL)
  }

  # Default: IH vs control if both present; otherwise fall back to levs[2] vs levs[1]
  if (all(c("control","IH") %in% levs)) {
    ident1 <- "IH"
    ident2 <- "control"
  } else {
    # Warn and choose a deterministic order
    warning("Cell type '", ct, "': unexpected condition levels {", paste(levs, collapse=","),
            "}. Using ", levs[2], " vs ", levs[1], ".")
    ident1 <- levs[2]
    ident2 <- levs[1]
  }

  suppressWarnings({
    res <- FindMarkers(
      object = obj_ct,
      ident.1 = ident1,                  # numerator (e.g., IH)
      ident.2 = ident2,                  # denominator (e.g., control)
      group.by = condition_col,
      test.use = "MAST",
      latent.vars = c(batch_col, "detected", "nCount_RNA", "percent.mt"),
      logfc.threshold = 0,               # unfiltered
      min.pct = 0                        # unfiltered
    )
  })

  if (nrow(res) == 0) return(NULL)

  res %>%
    rownames_to_column("gene") %>%
    mutate(
      celltype = ct,
      group1   = ident1,    # numerator (e.g., IH)
      group2   = ident2     # denominator (e.g., control)
    ) %>%
    relocate(celltype, gene, group1, group2)
}

all_res <- bind_rows(lapply(celltypes, run_one_ct))

# =======================
# Write output
# =======================
if (is.null(all_res) || nrow(all_res) == 0) {
  warning("No DE results produced; writing empty file.")
  write.table(data.frame(), file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  # Seurat/MAST columns include:
  # p_val, avg_log2FC (group1 - group2), pct.1, pct.2, p_val_adj, ...
  # Here, with IH vs control, avg_log2FC > 0 => up in IH.
  write.table(all_res, file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
}
message("Done. Wrote: ", outfile)
