#!/usr/bin/env Rscript

# -------------------------------
# Clean and Export Seurat Object
# -------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SeuratDisk)
  library(tools)
})

# ---- Parse argument ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript clean_export_seurat.R path_to_input.rds output_dir/")
}

input_rds <- args[1]
input_basename <- file_path_sans_ext(basename(input_rds))

# ---- Define output paths ----
outdir <- args[2]

# Ensure directories exist
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

h5seurat_path <- file.path(outdir, paste0(input_basename, ".h5Seurat"))
h5ad_path     <- file.path(outdir, paste0(input_basename, ".h5ad"))

# ---- Load Seurat object ----
cat("📦 Reading Seurat object from:", input_rds, "\n")
# obj <- readRDS(input_rds)
load(input_rds)
obj <- seuratObj

# ---- Clean the RNA assay ----
cat("🧹 Cleaning RNA assay (removing scale.data)...\n")
counts <- GetAssayData(obj[["RNA"]], layer = "counts")
data   <- GetAssayData(obj[["RNA"]], layer = "data")

rna_clean <- CreateAssayObject(counts = counts)
rna_clean <- SetAssayData(rna_clean, layer = "data", new.data = data)

obj[["RNA"]] <- rna_clean
DefaultAssay(obj) <- "RNA"

obj$celltype <- as.character(Seurat::Idents(obj))

# ---- Export to h5Seurat ----
cat("💾 Saving to:", h5seurat_path, "\n")
SaveH5Seurat(obj, filename = h5seurat_path, overwrite = TRUE)

# ---- Convert to h5ad ----
cat("🔄 Converting to:", h5ad_path, "\n")
Convert(h5seurat_path, dest = "h5ad", filename = h5ad_path, overwrite = TRUE)

cat("✅ Done.\n")
