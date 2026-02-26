################################################################################
# read in stellarscope output and create seurat object
################################################################################

library(Seurat)

# Read Stellarscope output using Seurat's ReadMtx function  
# This automatically removes duplicates
counts <- Seurat::ReadMtx(
  mtx = "results/stellarscope/hSAT/pseudobulk-TE_counts.exclusive.CGTE_counts.mtx",
  cells = "results/stellarscope/hSAT/pseudobulk-TE_counts.exclusive.CGTE_barcodes.tsv",
  features = "results/stellarscope/hSAT/pseudobulk-TE_counts.exclusive.CGTE_features.tsv",
  feature.column = 2
)

# Create Seurat object with standard filtering parameters
seurat_obj <- Seurat::CreateSeuratObject(
  counts = counts, 
  project = "hSAT_3399", 
  min.cells = 3,
  min.features = 200
)

# Read features and convert underscores to dashes  
features <- read.table("results/stellarscope/hSAT/pseudobulk-TE_counts.exclusive.CGTE_features.tsv",  
                       header = FALSE, stringsAsFactors = FALSE, sep = "\t")  
features$V2 <- gsub("_", "-", features$V2)

# Add feature metadata with informative column names  
features <- features[match(rownames(seurat_obj), features$V2), ]  
colnames(features) <- c("gene_id", "gene_name", "feature_class", "feature_type")  
seurat_obj[["RNA"]]@meta.data <- features  


# Save the object  
saveRDS(seurat_obj, file = "results/downstream/hSAT_stellarscope_seurat.rds")  

