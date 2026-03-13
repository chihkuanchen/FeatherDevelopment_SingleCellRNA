#http://htmlpreview.github.io/?https://github.com/KrishnaswamyLab/phateR/blob/master/inst/examples/bonemarrow_tutorial.html
#https://github.com/KrishnaswamyLab/phateR?tab=readme-ov-file
#https://www.biostars.org/p/463053/
#https://gist.github.com/jebard/cea2d161879203ca6e2aa05f32a031bf
#https://www.bioinformatics.babraham.ac.uk/training/10XRNASeq/seurat_workflow.html

clustree(data,prefix = "Clust")
#https://www.bioinformatics.babraham.ac.uk/training/10XRNASeq/seurat_workflow.html

library(SoupX)

library(dplyr)
library(Seurat)
library(SeuratWrappers)
library(DropletUtils)

setwd("/home/miller/Desktop/Feather_Development_project")
getwd()

###soupX ambient RNA removal###
# Define a list of single-cell matrix file paths
matrix_list <- list(
  E5F = list(
    filt = "/home/miller/Desktop/Feather_Development_project/E5_outs/filtered_feature_bc_matrix.h5",
    raw = "/home/miller/Desktop/Feather_Development_project/E5_outs/raw_feature_bc_matrix.h5"
  ),
  E6F = list(
    filt = "/home/miller/Desktop/Feather_Development_project/E6_outs/filtered_feature_bc_matrix.h5",
    raw = "/home/miller/Desktop/Feather_Development_project/E6_outs/raw_feature_bc_matrix.h5"
  ),
  E8F = list(
    filt = "/home/miller/Desktop/Feather_Development_project/E8_outs/filtered_feature_bc_matrix.h5",
    raw = "/home/miller/Desktop/Feather_Development_project/E8_outs/raw_feature_bc_matrix.h5"
  ),
  E10F = list(
    filt = "/home/miller/Desktop/Feather_Development_project/E10_outs/filtered_feature_bc_matrix.h5",
    raw = "/home/miller/Desktop/Feather_Development_project/E10_outs/raw_feature_bc_matrix.h5"
  )
)

# Loop over each dataset
for (sample_name in names(matrix_list)) {
  cat("Processing", sample_name, "\n")
  
  # Load filtered and raw matrices
  filt.matrix <- Read10X_h5(matrix_list[[sample_name]]$filt, use.names = TRUE)
  raw.matrix <- Read10X_h5(matrix_list[[sample_name]]$raw, use.names = TRUE)
  
  # Create Seurat object
  srat <- CreateSeuratObject(counts = filt.matrix)
  
  # Create SoupChannel object
  soup.channel <- SoupChannel(raw.matrix, filt.matrix)
  
  # Clean up memory
  rm(filt.matrix, raw.matrix)
  
  # Perform clustering and dimensional reduction
  srat <- SCTransform(srat, verbose = FALSE) %>% 
    RunPCA() %>% 
    RunUMAP(dims = 1:30) %>% 
    FindNeighbors(dims = 1:30) %>% 
    FindClusters(verbose = TRUE)
  
  # Add cluster info and UMAP to SoupChannel
  meta <- srat@meta.data
  umap <- srat@reductions$umap@cell.embeddings
  soup.channel <- setClusters(soup.channel, setNames(meta$seurat_clusters, rownames(meta)))
  soup.channel <- setDR(soup.channel, umap)
  
  # Estimate contamination fraction
  soup.channel <- autoEstCont(soup.channel, soupQuantile = 0.5)
  
  # Check top ambient genes
  cat("Top ambient genes for", sample_name, ":\n")
  print(head(soup.channel$soupProfile[order(soup.channel$soupProfile$est, decreasing = TRUE), ], n = 20))
  
  # Adjust counts
  adj.matrix <- adjustCounts(soup.channel, roundToInt = TRUE)
  
  # Write corrected counts to directory
  output_dir <- paste0("soupX_", sample_name, "_RNA_filt")
  DropletUtils:::write10xCounts(output_dir, adj.matrix)
  
  cat("Completed processing for", sample_name, "\n\n")
}

#claen up everything and restart
rm(list = ls())
.rs.restartR()

###start seurat analysis###
# Define a list of directories containing adjusted matrices with associated metadata
adjusted_matrix_info <- list(
  E5F = list(
    path = "./soupX_E5F_RNA_filt",
    stage = "E5"
  ),
  E6F = list(
    path = "./soupX_E6F_RNA_filt",
    stage = "E6"
  ),
  E8F = list(
    path = "./soupX_E8F_RNA_filt",
    stage = "E8"
  ),
  E10F = list(
    path = "./soupX_E10F_RNA_filt",
    stage = "E10"
  )
)

# Loop over each dataset
for (sample_name in names(adjusted_matrix_info)) {
  cat("Processing", sample_name, "\n")
  
  # Read adjusted matrix
  adj.matrix <- Read10X(adjusted_matrix_info[[sample_name]]$path)
  
  # Create Seurat object
  srt.obj <- CreateSeuratObject(counts = adj.matrix, assay = "RNA", project = sample_name)
  
  # Add barcodes to metadata
  srt.obj@meta.data$Barcodes <- rownames(srt.obj@meta.data)
  
  # Add stage metadata
  srt.obj$stage <- adjusted_matrix_info[[sample_name]]$stage
  
  # Save Seurat object to file
  saveRDS(srt.obj, file = paste0(sample_name, ".soup.obj.RDS"))
  
  cat("Completed processing for", sample_name, "\n\n")
}

#claen up everything and restart
rm(list = ls())
.rs.restartR()

###start QC###
seurat_list <- list(
  E5F = "./E5F.soup.obj.RDS",
  E6F = "./E6F.soup.obj.RDS",
  E8F = "./E8F.soup.obj.RDS",
  E10F = "./E10F.soup.obj.RDS"
)

for (i in names(seurat_list)) {
  # Load the Seurat object from the file
  seurat.object <- readRDS(seurat_list[[i]])
  
  # Calculate mitochondrial percentage
  mt_genes <- grep(pattern = '(^ND1$|^MT-|^ND3$|^ND4$|^ND4L$|^ND5$|^ND6$|^CYTB$|^COX3$|^ATP6$|^ATP8$)', 
                   rownames(seurat.object@assays$RNA@counts), value = TRUE)
  seurat.object[["percent.mt"]] <- PercentageFeatureSet(seurat.object, pattern = '(^ND1$|^MT-|^ND3$|^ND4$|^ND4L$|^ND5$|^ND6$|^CYTB$|^COX3$|^ATP6$|^ATP8$)')
  
  # Calculate ribosomal percentage
  ribo_genes <- grep(pattern = '(^RPL|^RPS|^MRP)', 
                     rownames(seurat.object@assays$RNA@counts), value = TRUE)
  seurat.object[["percent.ribo"]] <- PercentageFeatureSet(seurat.object, pattern = '(^RPL|^RPS|^MRP)')
  
  # Visualize QC metrics
  print(VlnPlot(seurat.object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"), 
                ncol = 2, pt.size = 0))
  
  # Save the modified Seurat object back into the list
  seurat_list[[i]] <- seurat.object
}

names(seurat_list)

##filter out percent.mt one by one
# Get cell IDs for cells with percent.mt > ?
E5F_ids <- rownames(seurat_list$E5F@meta.data[seurat_list$E5F@meta.data$percent.mt > 10, ])
E6F_ids <- rownames(seurat_list$E6F@meta.data[seurat_list$E6F@meta.data$percent.mt > 30, ])
E8F_ids <- rownames(seurat_list$E8F@meta.data[seurat_list$E8F@meta.data$percent.mt > 25, ])
E10F_ids <- rownames(seurat_list$E10F@meta.data[seurat_list$E10F@meta.data$percent.mt > 15, ])

# filter them out
seurat_list$E5F <- seurat_list$E5F[,!colnames(seurat_list$E5F) %in% E5F_ids]
seurat_list$E6F <- seurat_list$E6F[,!colnames(seurat_list$E6F) %in% E6F_ids]
seurat_list$E8F <- seurat_list$E8F[,!colnames(seurat_list$E8F) %in% E8F_ids]
seurat_list$E10F <- seurat_list$E10F[,!colnames(seurat_list$E10F) %in% E10F_ids]

length(colnames(seurat_list$E5F))
length(colnames(seurat_list$E6F))
length(colnames(seurat_list$E8F))
length(colnames(seurat_list$E10F))

names(seurat_list)

##next QC##
# Initialize an empty list to store filtered Seurat objects
filtered_objects <- list()

for (i in names(seurat_list)) {
  # Access the current Seurat object
  seurat_object <- seurat_list[[i]]
  
  # Calculate RNA feature thresholds
  RNA.max <- round(mean(seurat_object$nFeature_RNA) + 2 * sd(seurat_object$nFeature_RNA), digits = -2)
  RNA.min <- round(mean(seurat_object$nFeature_RNA) - 2 * sd(seurat_object$nFeature_RNA), digits = -2)
  
  # Ensure RNA.min is non-negative
  if (RNA.min < 0) {
    RNA.min <- 0
  }
  
  # Access metadata
  Cell.QC.Stat <- seurat_object@meta.data
  
  # Calculate nCount_RNA threshold
  max.nCount_RNA.thr <- median(Cell.QC.Stat$nCount_RNA) + 3 * mad(Cell.QC.Stat$nCount_RNA)
  
  # Subset the Seurat object
  seurat_object_subset <- subset(seurat_object, subset = nFeature_RNA < RNA.max & 
                                   nFeature_RNA > RNA.min &
                                   nCount_RNA < max.nCount_RNA.thr)
  
  # Add the filtered object to the list
  filtered_objects[[i]] <- seurat_object_subset
  
  # Visualize QC metrics
  print(VlnPlot(seurat_object_subset, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"), 
                ncol = 2, pt.size = 0))
}

# Save the "list" of filtered objects
setwd("/home/miller/Desktop/Feather_Development_project")
getwd()

saveRDS(filtered_objects, file = "ALL_list_filtered.soup.obj.RDS")

#claen up everything and restart
rm(list = ls())
.rs.restartR()


####doublet removal####
filtered_objects<- readRDS('/home/miller/Desktop/Feather_Development_project/ALL_list_filtered.soup.obj.RDS')

library(Seurat)
library(DoubletFinder)
library(dplyr)

#(optional) If you haven’t optimized the pK parameter, add the following steps before running doubletFinder (need runPCA in advance)
sweep_res <- paramSweep(seurat_object, PCs = 1:10, sct = FALSE)
sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
test <- find.pK(sweep_stats)
View(test)
optimal_pK <- find.pK(sweep_stats)$pK[which.max(find.pK(sweep_stats)$BCmetric)]


##start here##
# Initialize an empty list to store Seurat objects with doublets removed
doublet_objects <- list()

# Iterate through the list of Seurat objects
for (i in names(filtered_objects)) {
  #Access the current Seurat object
  seurat_object <- filtered_objects[[i]]
  
  seurat_object <- NormalizeData(seurat_object) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA(npcs = 10) %>%
    RunUMAP(dims = 1:10) %>%
    FindNeighbors(dims = 1:10, verbose = F) %>%
    FindClusters(verbose = F)
  
  #Calculate expected number of doublets
  n_cells <- ncol(seurat_object)
  homotypic_prop <- modelHomotypic(seurat_object@meta.data$seurat_clusters)  # Adjust if clusters are not present
  n_expected_doublets <- round(0.085 * n_cells)  # Assuming 8.5% doublet rate
  
  #Run DoubletFinder
  seurat_object <- doubletFinder(
    seurat_object, 
    PCs = 1:10, 
    pN = 0.25, 
    pK = 0.22,  # Adjust `pK` based on optimization
    nExp = n_expected_doublets, 
    reuse.pANN = FALSE
  )
  
  gc()
  
  #Identify and remove doublets
  # change name of metadata column with Singlet/Doublet information
  colnames(seurat_object@meta.data)[grepl('DF.classifications.*', colnames(seurat_object@meta.data))] <- "doublet_col"
  seurat_object <- subset(seurat_object, subset = doublet_col == "Singlet")
  
  #Add the filtered object to the list
  doublet_objects[[i]] <- seurat_object
}

doublet_objects$E10F
unique(doublet_objects$E10F@meta.data$doublet_col)

setwd("/home/miller/Desktop/Feather_Development_project")
getwd()

# Save the filtered Seurat objects list
saveRDS(doublet_objects, file = "ALL_list_scrublet.filtered.soup.obj.RDS")

####visualizations####
library(ggplot2)

##raw##
# Define the list of Seurat object file paths
seurat_list <- list(
  E5F = "./E5F.soup.obj.RDS",
  E6F = "./E6F.soup.obj.RDS",
  E8F = "./E8F.soup.obj.RDS",
  E10F = "./E10F.soup.obj.RDS"
)

# Initialize an empty list to store raw Seurat objects
raw_seurat_list <- list()

# Iterate through the list of Seurat object file paths
for (i in names(seurat_list)) {
  # Load the Seurat object from the file
  seurat_object <- readRDS(seurat_list[[i]])
  
  # Process the Seurat object using a standard workflow
  seurat_object <- seurat_object %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA(npcs = 10) %>%
    RunUMAP(dims = 1:10) %>%
    FindNeighbors(dims = 1:10, verbose = FALSE) %>%
    FindClusters(verbose = FALSE)
  
  # Add the raw object to the new list
  raw_seurat_list[[i]] <- seurat_object
}

# Optional: Check the names of the raw list
names(raw_seurat_list)

# Loop through the list and generate UMAP plots
for (i in names(raw_seurat_list)) {
  # Access the Seurat object
  seurat_obj <- raw_seurat_list[[i]]
  
  # Generate a UMAP plot
  print(DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters", 
                label = TRUE, repel = TRUE) + ggtitle(paste("UMAP -", i)))
}

