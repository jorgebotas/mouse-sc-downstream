#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
})

# =======================
# Global configuration
# =======================
batch_col     <- "orig.ident"  # sample/batch column
celltype_col  <- "celltype"    # created from Idents() if missing
condition_col <- "exp"         # expected levels: "control", "IH" (control as ref)

# =======================
# Helpers (Seurat v5-safe)
# =======================
get_layer <- function(obj, assay = "RNA", layer = c("counts","data")) {
  layer <- match.arg(layer)
  out <- tryCatch(GetAssayData(obj, assay = assay, layer = layer), error = function(e) NULL)
  out
}

# Return counts-like matrix if available; otherwise derive from log1p(data)
get_counts_like <- function(obj, assay = "RNA") {
  cm <- get_layer(obj, assay = assay, layer = "counts")
  if (!is.null(cm)) return(cm)
  dm <- get_layer(obj, assay = assay, layer = "data")
  if (is.null(dm)) stop("Neither 'counts' nor 'data' layer found in assay '", assay, "'.")
  # Seurat LogNormalize uses natural log1p; invert to get approx counts
  # Keep as double; we only need col sums and >0 detection
  Matrix::expm1(dm)
}

get_data <- function(obj, assay = "RNA") {
  dm <- get_layer(obj, assay = assay, layer = "data")
  if (is.null(dm)) stop("'data' layer not found in assay '", assay, "'.")
  dm
}

# Percent mitochondrial (optional; robust to missing counts)
compute_percent_mt <- function(counts_like, features) {
  # Mouse often "mt-"; human often "MT-"
  mt_idx <- grepl("^MT-", features, ignore.case = TRUE)
  if (!any(mt_idx)) return(rep(NA_real_, ncol(counts_like)))
  total <- Matrix::colSums(counts_like)
  mt    <- if (any(mt_idx)) Matrix::colSums(counts_like[mt_idx, , drop = FALSE]) else rep(0, length(total))
  pct   <- ifelse(total > 0, 100 * (mt / total), NA_real_)
  as.numeric(pct)
}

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
# Ensure required metadata (vectors, not data.frames)
# =======================
# cell type from Idents if missing
if (!celltype_col %in% colnames(obj@meta.data)) {
  idv <- Idents(obj)
  if (is.null(idv)) stop("Idents(obj) is NULL; set Idents to your cell types.")
  obj@meta.data[[celltype_col]] <- as.character(idv)
  obj[[celltype_col]] <- obj@meta.data[[celltype_col]]
}

if (!batch_col %in% colnames(obj@meta.data)) {
  stop(paste0("Missing batch_col '", batch_col, "' in metadata."))
}
if (!condition_col %in% colnames(obj@meta.data)) {
  stop(paste0("Missing condition_col '", condition_col, "' in metadata."))
}

# Coerce types (operate on vectors)
obj@meta.data[[batch_col]]     <- factor(obj@meta.data[[batch_col]])
obj@meta.data[[celltype_col]]  <- as.character(obj@meta.data[[celltype_col]])
obj@meta.data[[condition_col]] <- factor(obj@meta.data[[condition_col]])

# Set reference so control is baseline
if (all(c("control","IH") %in% levels(obj@meta.data[[condition_col]]))) {
  obj@meta.data[[condition_col]] <- stats::relevel(obj@meta.data[[condition_col]], ref = "control")
}

# Mirror via $ for Seurat’s convenience
obj[[batch_col]]     <- obj@meta.data[[batch_col]]
obj[[celltype_col]]  <- obj@meta.data[[celltype_col]]
obj[[condition_col]] <- obj@meta.data[[condition_col]]

# =======================
# QC covariates (v5-safe)
# =======================
counts_like <- get_counts_like(obj, assay = "RNA")
obj$detected <- Matrix::colSums(counts_like > 0)

if (!"nCount_RNA" %in% colnames(obj@meta.data)) {
  obj@meta.data[["nCount_RNA"]] <- Matrix::colSums(counts_like)
  obj[["nCount_RNA"]] <- obj@meta.data[["nCount_RNA"]]
}

if (!"percent.mt" %in% colnames(obj@meta.data)) {
  obj@meta.data[["percent.mt"]] <- compute_percent_mt(counts_like, rownames(counts_like))
  obj[["percent.mt"]] <- obj@meta.data[["percent.mt"]]
}

# =======================
# Per-celltype MAST
# =======================
celltypes <- sort(unique(obj@meta.data[[celltype_col]]))
message("condition_col: ", condition_col, " | batch_col: ", batch_col, " | celltype_col: ", celltype_col)
message("Cell types (n=", length(celltypes), "): ", paste(celltypes, collapse = ", "))

run_one_ct <- function(ct) {
  # set identities with a vector
  Idents(obj) <- obj@meta.data[[celltype_col]]
  obj_ct <- subset(obj, idents = ct)

  # in this subset, determine condition levels
  levs <- levels(droplevels(obj_ct@meta.data[[condition_col]]))
  if (length(levs) < 2) {
    message("Skipping ", ct, " (fewer than 2 condition levels).")
    return(NULL)
  }

  # Prefer IH vs control if available
  if (all(c("control","IH") %in% levs)) {
    ident1 <- "IH"
    ident2 <- "control"
  } else {
    warning("Cell type '", ct, "': unexpected condition levels {", paste(levs, collapse=","),
            "}. Using ", levs[2], " vs ", levs[1], ".")
    ident1 <- levs[2]
    ident2 <- levs[1]
  }

  # Seurat will use the assay's "data" layer for MAST (log1p normalized), which we ensured exists
  res <- suppressWarnings(FindMarkers(
    object = obj_ct,
    ident.1 = ident1,                 # numerator (IH)
    ident.2 = ident2,                 # denominator (control)
    group.by = condition_col,
    test.use = "MAST",
    latent.vars = c(batch_col, "detected", "nCount_RNA", "percent.mt"),
    logfc.threshold = 0,              # unfiltered
    min.pct = 0                       # unfiltered
  ))

  if (is.null(res) || nrow(res) == 0) return(NULL)

  res %>%
    rownames_to_column("gene") %>%
    mutate(celltype = ct, group1 = ident1, group2 = ident2) %>%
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
  # Columns include p_val, avg_log2FC (IH - control), pct.1, pct.2, p_val_adj, ...
  write.table(all_res, file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
}
message("Done. Wrote: ", outfile)
