# 04_convertToAnnData
# Convert each species Seurat object into an AnnData object for UCE
# Hailey Napier
# September 10, 2026
# Updated December 7, 2026

# Note: all datasets from Tan et al. (2026): https://figshare.com/articles/dataset/Cross-species_insights_into_placental_evolution_and_diseases_at_the_single-cell_resolution/32261112

# 0.0 Setup ----
## 0.1 Load packages ----
.libPaths(c("~/R/packages/4.6.0/"))
options(repos = c(CRAN = "https://cloud.r-project.org"))
library(SeuratObject)
library(Seurat)
library(dplyr)
library(scCustomize)
message("----- PACKAGES LOADED -----")

## 0.2 Load data ----
### Set up species Seurat objects ----
setwd("/work/hcn4/260630_vertCons_wd/scTrx/rObjs/")
speciesnames <- c("human", "mouse", "rat", "rabbit", "guineaPig", "cow", "dog", "macaque", "goat", "pig")
speciesnames <- sort(speciesnames)
speciesList <- list()
for(currSpecies in speciesnames){
  if(currSpecies == "human"){
    # message("reading human_list.rds")
    # human_list <- readRDS("human_list.rds")
    # human <- CreateSeuratObject(counts = human_list$counts,
    #                             meta.data = human_list$metadata)
    # human[["umap"]] <- CreateDimReducObject(embeddings = human_list$umap, key = "UMAP_", assay = "RNA")
    # speciesList[[currSpecies]] <- human
    filename <- paste(currSpecies, "rds", sep = ".")
    message(paste("reading", filename))
    speciesList[[currSpecies]] <- readRDS(filename)
    speciesList
    message("done")
  }else{
    filename <- paste(currSpecies, "rds", sep = ".")
    message(paste("reading", filename))
    speciesList[[currSpecies]] <- readRDS(filename)
    speciesList
    message("done")
  }
}
### Set useful celltype ident ----
celltype_merge <- c("dog", "goat", "cow", "guineaPig", "macaque", "pig", "rabbit", "human")
celltypes_merge <- c("mouse")
celltype <- c("rat")
cellNames <- c("CTB", "EVT", "STB", "UNC", "BNC", "Stro", "Endo", "Mac", "Epi", "DC", "Invasive tro", "Bcell", "Tcell", "NKcell", "Mono", "GC", "Mes", "Leu", "Neu")
for(currSpecies in speciesnames){
  speciesList[[currSpecies]]$species <- currSpecies
  DefaultAssay(speciesList[[currSpecies]]) <- "RNA"
  if(currSpecies %in% celltype_merge){
    Idents(speciesList[[currSpecies]]) <- "celltype_merge"
  }else if(currSpecies %in% celltypes_merge){
    Idents(speciesList[[currSpecies]]) <- "celltypes_merge"
  }else if(currSpecies %in% celltype){
    Idents(speciesList[[currSpecies]]) <- "celltype"
  }
  newnames <- gsub("-", "", speciesList[[currSpecies]]@active.ident)
  matchedIdx <- grepl(tolower("STGC"), tolower(newnames))
  newnames[matchedIdx] <- "giantCell"
  for(currCellType in cellNames){
    matchedIdx <- grepl(tolower(currCellType), tolower(newnames))
    newnames[matchedIdx] <- currCellType
  }
  matchedIdx <- grepl(tolower("SynT"), tolower(newnames))
  newnames[matchedIdx] <- "STB"
  matchedIdx <- grepl(tolower("NK"), tolower(newnames))
  newnames[matchedIdx] <- "NKcells"
  matchedIdx <- grepl(tolower("SpT"), tolower(newnames))
  newnames[matchedIdx] <- "SpT"
  matchedIdx <- grepl(tolower("ST"), tolower(newnames))
  newnames[matchedIdx] <- "STB"
  matchedIdx <- grepl(tolower("giantCell"), tolower(newnames))
  newnames[matchedIdx] <- "s-TGC"
  
  speciesList[[currSpecies]]$napierCellTypes <- newnames
  Idents(speciesList[[currSpecies]]) <- "napierCellTypes"
}
message("----- TAN DATASETS LOADED -----")

### Subset to cell types of interest ----
#keepCellTypes <- c("Mac", "Endo", "EVT", "Invasive tro", "CTB", "STB")
keepCellTypes <- c("Mac", "Endo", "STB")
for(currSpecies in speciesnames){
  presentCellTypes <- intersect(keepCellTypes, unique(as.character(Idents(speciesList[[currSpecies]]))))
  # skip the subset (and warn) if none of the cell types are present, since subset() errors on empty idents
  if(length(presentCellTypes) == 0){
    warning(paste("no cell types of interest found in", currSpecies, "- skipping subset"))
    next
  }
  missingCellTypes <- setdiff(keepCellTypes, presentCellTypes)
  if(length(missingCellTypes) > 0){
    message(paste(currSpecies, "is missing:", paste(missingCellTypes, collapse = ", ")))
  }
  speciesList[[currSpecies]] <- subset(speciesList[[currSpecies]], idents = presentCellTypes)
  message(paste(currSpecies, "subset to", ncol(speciesList[[currSpecies]]), "cells"))
  print(table(Idents(speciesList[[currSpecies]])))
}
message("----- DATASETS SUBSET TO CELL TYPES OF INTEREST -----")


# 1.0 Convert to AnnData ----
require(reticulate)
#Sys.setenv(RETICULATE_CONDA = "/hpc/group/vertgenlab/hailey/software/miniconda3/bin/conda")
use_condaenv("/hpc/group/vertgenlab/hailey/software/miniconda3/envs/rEnv", conda = "/hpc/group/vertgenlab/hailey/software/miniconda3/bin/conda", required = TRUE)
# note that this requires python 3.10, the newer anndata api isn't compatible with reticulate

for(currSpecies in speciesnames){
  message("Converting ", currSpecies, "...", sep = "")
  filename <- paste(currSpecies, ".h5ad", sep = "")
  #as.anndata(x = speciesList[[currSpecies]], file_path = "/work/hcn4/260630_vertCons_wd/scTrx/annDataObjs_MacEndoTrophSubset", file_name = filename, main_layer = "counts", other_layers = NULL)
  as.anndata(x = speciesList[[currSpecies]], file_path = "/work/hcn4/260630_vertCons_wd/scTrx/annDataObjs_MacEndoStbSubset", file_name = filename, main_layer = "counts", other_layers = NULL)
}