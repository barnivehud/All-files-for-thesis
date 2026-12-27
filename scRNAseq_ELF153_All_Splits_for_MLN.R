# Seurat tutorial:
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("dittoSeq")
remotes::install_github("mojaveazure/seurat-disk")
#remotes::install_github("https://cran.r-project.org/bin/windows/Rtools/")
devtools::install_github("satijalab/seurat-data")
install.packages("RPresto")
devtools::install_github("satijalab/azimuth")
install.packages("Rtools")
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("AUCell")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::version()
# If your bioconductor version is previous to 4.0, see the section bellow
## Required
BiocManager::install(c("AUCell", "RcisTarget"))
BiocManager::install(c("GENIE3")) # Optional. Can be replaced by GRNBoost
## Optional (but highly recommended):
# To score the network on cells (i.e. run AUCell):
BiocManager::install(c("zoo", "mixtools", "rbokeh"))
# For various visualizations and perform t-SNEs:
BiocManager::install(c("DT", "NMF", "ComplexHeatmap", "R2HTML", "Rtsne"))
# To support paralell execution (not available in Windows):
BiocManager::install(c("doMC", "doRNG"))
# To export/visualize in http://scope.aertslab.org
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("aertslab/SCopeLoomR", build_vignettes = TRUE)
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("aertslab/SCENIC") 
packageVersion("SCENIC")
dbFiles <- c("https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-500bp-upstream-7species.mc9nr.feather",
             "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-tss-centered-10kb-7species.mc9nr.feather")
# mc9nr: Motif collection version 9: 24k motifs
for(featherURL in dbFiles)
{
  download.file(featherURL, destfile=basename(featherURL)) # saved in current dir
}

if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("aertslab/SCENIC") 
packageVersion("SCENIC")

install.packages("remotes")
remotes::install_github("chuiqin/irGSEA")

###
# For irGSEA:
###
# install packages from Bioconductor
bioconductor.packages <- c("AUCell", "BiocParallel", "ComplexHeatmap", "decoupleR", "fgsea",
                           "ggtree", "GSEABase", "GSVA", "Nebulosa", "scde", "singscore",
                           "SummarizedExperiment", "UCell", "viper")
if (!requireNamespace(bioconductor.packages, quietly = TRUE)) { 
  BiocManager::install(bioconductor.packages, ask = F, update = F)
}

# install packages from Github
if (!requireNamespace("VISION", quietly = TRUE)) { 
  devtools::install_github("YosefLab/VISION", force =T)
}
if (!requireNamespace("gficf", quietly = TRUE)) { 
  devtools::install_github("gambalab/gficf", force =T)
}
if (!requireNamespace("SeuratDisk", quietly = TRUE)) { 
  devtools::install_github("mojaveazure/seurat-disk", force =T)
}

if (!requireNamespace("irGSEA", quietly = TRUE)) { 
  BiocManager::install(bioconductor.packages, ask = F, update = F)
  devtools::install_github("chuiqin/irGSEA", force =T)
}
###
###
install.packages('Seurat')
install.packages('SeuratObject')
library(Seurat)
setRepositories(ind = 1:3, addURLs = c('https://satijalab.r-universe.dev', 'https://bnprks.r-universe.dev/'))
install.packages(c("BPCells", "presto", "glmGamPoi"))
remotes::install_github("satijalab/seurat", "seurat5", quiet = TRUE)
remotes::install_github("satijalab/azimuth", "seurat5", quiet = TRUE)
if (!requireNamespace('remotes', quietly = TRUE)) {
  install.packages('remotes')
}
remotes::install_github('satijalab/azimuth', ref = 'master')
remotes::install_github('satijalab/azimuth', ref = 'master')

###
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")
install.packages("viridis")


# Load libraries:
library(remotes)
library(dplyr)
library(Seurat)
library(patchwork)
library(SeuratDisk)
library(Azimuth) 
library(SeuratData) 
library(SeuratObject)
library(ggplot2)
library(dittoSeq) #
# library(AUCell) #
# library(SCENIC) #
# library(irGSEA) #
library(readr) 
# library(clusterProfiler) #
# library(GSEABase) #
# library(AUCell) #
# library(viper) #
# library(org.Hs.eg.db) #
# library(GOSemSim) #
# library(GO.db) #
# library(msigdbr) #
# library(enrichplot) #
library(viridis)
library(ggplot2)
library(ggtext)

packageVersion("Seurat")
packageVersion("Azimuth")
packageVersion("SeuratObject")

###
# Save and load R session with all Seurat objects:
###
# save.session("scRNAseqTemp.Rda")
# save.session("scRNAseq_NT_DTP.Rda")
save.image("scRNAseqTemp.RData")
load("scRNAseqTemp.RData")
save.image("scRNAseq_NT_DTP.RData")
load("scRNAseq_NT_DTP.RData")
save.image("scRNAseq_NT_RES.RData")
load("scRNAseq_NT_RES.RData")
###

###
# Visualization globals:
###

ggplotColours <- function(n = 6, h = c(0, 360) + 15){
  if ((diff(h) %% 360) < 1) h[2] <- h[2] - 360/n
  hcl(h = (seq(h[1], h[2], length = n)), c = 100, l = 65)
}

poster_theme_feature <- theme(plot.title = element_text(size = 28,
                                                        hjust = 0.5),
                              # plot.subtitle = element_text(size = 22,
                              #                              hjust = 0.5),
                              plot.subtitle = element_blank(),
                              axis.title.x = element_text(size = 20),
                              axis.title.y = element_blank(),
                              axis.text.x = element_blank(),
                              axis.text.y = element_blank(),
                              axis.ticks = element_blank(),
                              legend.title = element_text(size = 20),
                              legend.text = element_text(size = 20))

gsea_aggregated_theme <- theme(plot.title = element_text(size = 22,
                                                        hjust = 0.5),
                              plot.subtitle = element_text(size = 22,
                                                           hjust = 0.5),
                              axis.title.x = element_text(size = 16),
                              axis.title.y = element_blank(),
                              axis.text.x =  element_text(size = 16),
                              axis.text.y =  element_text(size = 16),
                              legend.title = element_text(size = 18),
                              legend.text = element_text(size = 18))

# labs(title = "LSC_MARKERS",
#      subtitle = lsc_markers_string)
poster_xlab <- xlab(label = "UMAP")
brown_green = c("#040200", "#221100", "#442200", "#444411", "#224400", "#008800", "#009944", "#009977")
custom_feature_grid = c("#000000", "#000055", "#110080", "#3710a3", "#3836a0", "#3940ad", "#4070b0", "#46bac2","#b3eebe", "#80faa0", "#87fe40", "#ddff00")
feature_plot_grid = c("#cccccc", "#aabfdd", "#99aadd", "#4455dd", "#2222aa", "#111188", "#000066", "#000044")
five_cellTypes_cols = c("red" ,"purple", "orange", "green", "blue4")
five_cellTypes_cols_lexi = c("red4", "purple", "blue4", "green", "orange")
pointsize <- 4

# custom_feature_grid + poster_theme_feature + poster_xlab
###

# Load supplementary datasets:

ligand_receptor_genes <- readr::read_tsv("D:\\user\\Documents\\scRNAseq\\LigandReceptorTableHuman.tsv")
plasma_membrane_genes <- readr::read_csv("D:\\user\\Documents\\scRNAseq\\PlasmaMembraneGenes.csv")
TF_genes <- readr::read_csv("D:\\user\\Documents\\scRNAseq\\TranscriptionFactorGenes.csv")

rank_DTP_cluster_G1 <- readr::read_tsv("D:\\user\\Documents\\DE_cluster1_G1_large.rnk")
rank_RES_all_G1 <- readr::read_tsv("D:\\user\\Documents\\DE_RES_all_clusters_G1.rnk")
rank_RES_clusetr0_HSC_G1 <- readr::read_tsv("D:\\user\\Documents\\DE_clusetr0_HSC_NT_RES_G1.rnk")
rank_RES_clusetr4_HSC_G1 <- readr::read_tsv("D:\\user\\Documents\\DE_clusetr4_HSC_NT_RES_G1.rnk")
rank_DTP_clusetr0_HSC_G1 <- readr::read_tsv("D:\\user\\Documents\\DE_clusetr0_HSC_NT_DTP_G1.rnk")
rank_G1_temp <- rank_DTP_clusetr0_HSC_G1


# Load the amkl_merged dataset

# *** For my own scRNAseq data:

seq_files_dirs = c("D:\\user\\Documents\\scRNAseq\\LIQ_NT_exp53\\outs\\filtered_feature_bc_matrix\\",
                   "D:\\user\\Documents\\scRNAseq\\EXP2\\NT2_exp71\\outs\\filtered_feature_bc_matrix\\",
                   "D:\\user\\Documents\\scRNAseq\\LIQ_0_3_exp53\\outs\\filtered_feature_bc_matrix\\",
                   "D:\\user\\Documents\\scRNAseq\\LIQ_5_exp53\\outs\\filtered_feature_bc_matrix\\",
                   "D:\\user\\Documents\\scRNAseq\\EXP2\\D80_exp71\\outs\\filtered_feature_bc_matrix\\",
                   "D:\\user\\Documents\\scRNAseq\\LIQ_ALS_exp53\\outs\\filtered_feature_bc_matrix\\")
expression_matrices <- c()
amkl_data_vec = c()
cell_ids <- c("NT", "NT2", "diMF0.3uM", "diMF_DTP", "diMF_resistant", "MLN0.5uM")
for (i in c(1,2, 3, 4, 5, 6)) {
  seq_files_dir = seq_files_dirs[[i]]
  expression_matrix <- Read10X(data.dir = seq_files_dir)
  expression_matrices <- append(expression_matrices, expression_matrix)
  amkl_data = CreateSeuratObject(counts = expression_matrix)
  Idents(object = amkl_data) <- cell_ids[[i]]
  amkl_data_vec <- append(amkl_data_vec, amkl_data)
}
amkl_data <- merge(amkl_data_vec[[1]], y = amkl_data_vec[-1], add.cell.ids = cell_ids, project = "ELF153")

unique(sapply(X = strsplit(colnames(amkl_data), split = "_"), FUN = "[", 1))
table(amkl_data$orig.ident)

# Initialize dataset to fine tune parameters with, without need to recreate original Seurat object for reset:
amkl_merged <- amkl_data

# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
amkl_merged[["percent.mt"]] <- PercentageFeatureSet(amkl_merged, pattern = "^MT-")
amkl_data[["percent.mt"]] <- PercentageFeatureSet(amkl_data, pattern = "^MT-")
amkl_data$Treatment <- Idents(amkl_merged)
amkl_merged$Treatment <- Idents(amkl_merged)


# Visualize QC metrics as a violin plot
VlnPlot(amkl_merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(amkl_merged, features = "percent.mt") + geom_hline(yintercept = 6, color = "red", size = 0.5)
VlnPlot(amkl_merged, features = "nFeature_RNA") + geom_hline(yintercept = 1500, color = "red", size = 0.5) + 
  geom_hline(yintercept = 10000, color = "blue", size = 0.5)

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.
plot1 <- FeatureScatter(amkl_merged, feature1 = "nCount_RNA", feature2 = "percent.mt") + geom_hline(yintercept = 7, color = "red", size = 0.5)
plot2 <- FeatureScatter(amkl_merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2
FeatureScatter(amkl_merged, feature1 = "percent.mt", feature2 = "nFeature_RNA") + 
  geom_vline(xintercept = 7, color = "blue", size = 0.5) + 
  geom_hline(yintercept = 2500, color = "red", size = 0.5) + 
  geom_hline(yintercept = 10000, color = "purple", size = 0.5)
FeatureScatter(amkl_data, feature1 = "percent.mt", feature2 = "nFeature_RNA") + 
  geom_vline(xintercept = 6.5, color = "red", size = 0.5)
FeatureScatter(amkl_data, feature1 = "percent.mt", feature2 = "nCount_RNA") + 
  geom_vline(xintercept = 6.5, color = "red", size = 0.5)


amkl_merged <- subset(amkl_merged, subset = 
                        (Treatment == "NT2" & nFeature_RNA > 2500 & nFeature_RNA < 10000 & percent.mt < 6) |
                        (Treatment == "diMF_resistant" & nFeature_RNA > 2500 & nFeature_RNA < 10000 & percent.mt < 7) |
                        (Treatment == "NT" & nFeature_RNA > 1500 & nFeature_RNA < 9000 & percent.mt < 6) |
                        (Treatment == "diMF_DTP" & nFeature_RNA > 1500 & nFeature_RNA < 7500 & percent.mt < 6.5) |
                        (Treatment == "diMF0.3uM" & nFeature_RNA > 1500 & nFeature_RNA < 8000 & percent.mt < 6) |
                        (Treatment == "MLN0.5uM" & nFeature_RNA > 1500 & nFeature_RNA < 8000 & percent.mt < 6.5))

###
# Save Seurat object without any analyses products:
###

load("scRNAseqTemp.RData")
SaveH5Seurat(amkl_merged, filename = "scRNAseq_All_basic_step1", overwrite = TRUE)
# Error in guess_dtype(x = x, ...) : unknown type
amkl_merged <- LoadH5Seurat("scRNAseq_All_basic_step1.h5seurat")


###
# Splits:
###
amkl_NT_DTP <- subset(amkl_merged, subset = (Treatment == "NT" | Treatment == "diMF_DTP"))
amkl_NT_res <- subset(amkl_merged, subset = (Treatment == "NT2" | Treatment == "diMF_resistant"))
amkl_NT_MLN <- subset(amkl_merged, subset = (Treatment == "NT" | Treatment == "MLN0.5uM"))
amkl_DTP_MLN <- subset(amkl_merged, subset = (Treatment == "MLN0.5uM" | Treatment == "diMF_DTP"))

# Set the working dataset for the analysis:
amkl_current <- amkl_NT_DTP
current_tag <- "NT vs. DTP"
table_tag <- "NT_DTP"
amkl_current_G1 <- amkl_NT_DTP_G1
amkl_current <- amkl_NT_res
amkl_current_G1 <- amkl_NT_res_G1
current_tag <- "NT vs. Resistant"
table_tag <- "NT_RES"
amkl_current <- amkl_NT_MLN
current_tag <- "NT vs. MLN"
table_tag <- "NT_MLN"
amkl_current_G1 <- amkl_NT_MLN_G1


current_subtitle_G1 <- paste0(current_tag, " experiment, G0/G1 Phases")

###
# For quick side-by-side analyses:
# (Run these after running the analyses)
# Either:
amkl_NT_DTP <- amkl_current
amkl_NT_DTP_G1 <- amkl_current_G1
# Or:
amkl_NT_res <- amkl_current
amkl_NT_res_G1 <- amkl_current_G1
# Or:
amkl_NT_MLN <- amkl_current
amkl_NT_MLN_G1 <- amkl_current_G1
###

# "Cell type"-ish annotations:
amkl_current <- RunAzimuth(amkl_current, reference = "bonemarrowref")

# Normalizing the data:
amkl_current <- NormalizeData(amkl_current, normalization.method = "LogNormalize", scale.factor = 10000)

# Identification of highly variable features (feature selection):
amkl_current <- FindVariableFeatures(amkl_current, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(amkl_current), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(amkl_current)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2

# Scaling the data:

# Shifts the expression of each gene, so that the mean expression across cells is 0
# Scales the expression of each gene, so that the variance across cells is 1
# This step gives equal weight in downstream analyses, so that highly-expressed genes do not dominate
# The results of this are stored in amkl_current[["RNA"]]@scale.data

all.genes <- rownames(amkl_current)
amkl_current <- ScaleData(amkl_current, features = all.genes)

# Perform linear dimensional reduction:
amkl_current <- RunPCA(amkl_current, features = VariableFeatures(object = amkl_current))

###
# To look deeper into a certain PC (such as PC_5 in the NTvsRES dataset):
# bob = as.data.frame(amkl_current@reductions[["pca"]]@feature.loadings)["PC_5"]
pca_table_NT_RES <- pca_table
pca_table_NT_DTP <- pca_table
pca_table = as.data.frame(amkl_current@reductions[["pca"]]@feature.loadings)

# Examine and visualize PCA results a few different ways
print(amkl_current[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(amkl_current, dims = 1:2, reduction = "pca")

# Interesting PCs in NT_DTP: 4, 5, 7, 8, 9
# Interesting PCs in NT_RES: 3, 5, 10
DimPlot(amkl_current, reduction = "pca")
DimPlot(amkl_current, reduction = "pca", dims = c(34, 5))
DimPlot(amkl_current, reduction = "pca", dims = c(3, 10))
cells_to_highlight <- list(WhichCells(amkl_current, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Early Eryth'))
cols_highlight = c("red" ,"purple", "orange", "green", "blue4")
# cells_to_highlight <- list(WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Prog Mk'))
# cols_highlight = c("orange")
DimPlot(amkl_current, reduction = "pca", dims = c(2, 6), group.by = c("predicted.celltype.l2"), 
        pt.size = 2, sizes.highlight = 2,
        cells.highlight= cells_to_highlight,
        cols.highlight = cols_highlight) +
  scale_color_manual(labels=c('Other', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("grey", "red" ,"purple", "orange", "green", "blue4")) +
  labs(title = paste0("Azimuth cell type annotations\n All cell cycle phases\n", current_tag))
  
DimPlot(amkl_current, reduction = "pca", dims = c(3, 10), group.by = c("predicted.celltype.l2"), pt.size = 2, 
        cells.highlight= cells_to_highlight,
        cols.highlight = cols_highlight)

###

ElbowPlot(amkl_current) + geom_hline(yintercept = 2, color = "red", linewidth = 0.5)

###

# Cluster the cells:
# Exp1:
amkl_current <- FindNeighbors(amkl_current, dims = 1:14, k.param = 50)
# Exp2 / MLN:
amkl_current <- FindNeighbors(amkl_current, dims = 1:16, k.param = 50)

# amkl_current <- FindClusters(amkl_current, resolution = 0.45, group.singletons = FALSE)
# Exp1 / MLN:
amkl_current <- FindClusters(amkl_current, resolution = 0.5, group.singletons = FALSE, cluster.name = "unintegrated_clusters")
# Exp2:
amkl_current <- FindClusters(amkl_current, resolution = 0.3, group.singletons = FALSE, cluster.name = "unintegrated_clusters")

# Exp1 / MLN:
amkl_current <- RunUMAP(amkl_current, dims = 1:14,
                        min.dist = 0.001, spread = 0.4,
                        n.neighbors = 50,
                        negative.sample.rate = 15)
# Exp2:
amkl_current <- RunUMAP(amkl_current, dims = 1:15,
                        min.dist = 0.1, spread = 0.5,
                        n.neighbors = 50,
                        negative.sample.rate = 15)
# Join layers:
amkl_current <- JoinLayers(amkl_current)

# Figures:
DimPlot(amkl_current, reduction = "umap", label = TRUE, pt.size = 2, label.size = 8) +
  labs(title = paste0("Seurat clusters\n", current_tag)) + 
  poster_theme_feature + poster_xlab

DimPlot(amkl_current, reduction = "umap", 
        group.by = c("Treatment"), 
        label = FALSE, pt.size = 2)+
  scale_color_manual(labels=c('N.T', 'MLN'),
                     values=c("blue4", "tomato3")) +
  labs(title = paste0("Cells highlighted by treatment\n", current_tag)) + 
  poster_theme_feature + poster_xlab

DimPlot(amkl_current, reduction = "umap", 
        group.by = c("predicted.celltype.l2"), 
        label = FALSE, pt.size = 2)
# Exp1:
# cells_to_highlight <- list(WhichCells(amkl_current, expression = predicted.celltype.l2 == 'HSC'),
#                            WhichCells(amkl_current, expression = predicted.celltype.l2 == 'LMPP'),
#                            WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Prog Mk'),
#                            WhichCells(amkl_current, expression = predicted.celltype.l2 == 'EMP'),
#                            WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Early Eryth'),
#                            WhichCells(amkl_current, expression = predicted.celltype.l2 == 'CD4 Naive'))
# cols_highlight = c("orange4", "red" ,"purple", "orange", "green", "blue4")
# p1_merged <- DimPlot(amkl_current, reduction = "umap",
#                      group.by = "predicted.celltype.l2", 
#                      cells.highlight= cells_to_highlight,
#                      cols.highlight = cols_highlight, cols= "grey",
#                      label = FALSE, label.size = 1, repel = TRUE, sizes.highlight = 2) +
#   scale_color_manual(labels=c('Other', 'CD4 Naive', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
#                      values=c("grey", "orange4", "red" ,"purple", "orange", "green", "blue4")) +
#   labs(title = paste0("Azimuth cell type annotations\n All cell cycle phases\n", current_tag))
# amkl_celltypes = subset(amkl_current, subset = (predicted.celltype.l2 == 
#                                                   c('CD4 Naive', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC')))
###
# Exp2:
cells_to_highlight <- list(WhichCells(amkl_current, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(amkl_current, expression = predicted.celltype.l2 == 'Early Eryth'))
cols_highlight = c("red" ,"purple", "orange", "green", "blue4")
p1_merged <- DimPlot(amkl_current, reduction = "umap",
                     group.by = "predicted.celltype.l2", 
                     cells.highlight= cells_to_highlight,
                     cols.highlight = cols_highlight, cols= "grey",
                     label = FALSE, label.size = 1, pt.size = 2, repel = TRUE, sizes.highlight = 2) +
  scale_color_manual(labels=c('Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("red" ,"purple", "orange", "green", "blue4")) +
  # scale_color_manual(labels=c('Other', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
  #                    values=c("grey", "red" ,"purple", "orange", "green", "blue4")) +
  labs(title = paste0("Azimuth cell type annotations\n All cell cycle phases\n", current_tag)) + 
  poster_theme_feature + poster_xlab


###
# Cell cycle scoring:
###
amkl_current <- CellCycleScoring(
  object = amkl_current,
  g2m.features = cc.genes$g2m.genes,
  s.features = cc.genes$s.genes
)
head(x = amkl_current@meta.data)

DimPlot(amkl_current, reduction = "umap", 
        group.by = c("Phase"), 
        label = FALSE, pt.size = 2) +
  labs(title = paste0("Cell cycle phases\n", current_tag)) + 
  poster_theme_feature + poster_xlab

# Subsets by cell cycle phases:
amkl_current_G1 <- subset(amkl_current, subset = (Phase == "G1"))
amkl_current_G2M <- subset(amkl_current_test, subset = (Phase == "G2M"))
amkl_current_S <- subset(amkl_current_test, subset = (Phase == "S"))

###
# After clustering and dimensionality reduction and after generating G1 subset,
# filter out the few cells that were assigned irrelevant cell types by Azimouth,
# iff it's a small enough number of cells!
# Later, after clustering and dim. reduction, do the same for the G1 subset.
###
amkl_celltypes <- subset(amkl_current, subset = (predicted.celltype.l2 == "HSC" |
                                                 predicted.celltype.l2 == "EMP" |
                                                 predicted.celltype.l2 == "Early Eryth" |
                                                 predicted.celltype.l2 == "LMPP" |
                                                 predicted.celltype.l2 == "Prog Mk"))
amkl_current_all <- amkl_current # Backup before the filtered one takes over...
amkl_current <- amkl_celltypes
###

###
# Bar Plots - percents and counts:
###

cols_highlight = c("red" ,"purple", "orange", "green", "blue4")
dittoBarPlot(
  object = amkl_current,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "predicted.celltype.l2",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell types \n All cell cycle phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = amkl_current,
  var = "predicted.celltype.l2",
  group.by = "seurat_clusters",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by cluster \n All cell cycle phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))
dittoBarPlot(
  object = amkl_current,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "seurat_clusters",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by cluster \n All cell cycle phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = amkl_current,
  var = "predicted.celltype.l2",
  group.by = "Treatment",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by treatment \n All cell cycle phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))
dittoBarPlot(
  object = amkl_current,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "Treatment",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by treatment \n All cell cycle phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = amkl_current,
  var = "Phase",
  group.by = "Treatment",
  color.panel = c("#F8766D", "#00BA38", "#619CFF")) +
  labs(title = paste0("Cell cycle phase distribution by treatment\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(angle = 0, size = 16),
        legend.text = element_text(size = 12))
dittoBarPlot(
  object = amkl_current,
  scale = "count",
  var = "Phase",
  group.by = "Treatment") +
  labs(title = paste0("Cell cycle phase distribution by treatment\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 22),
        axis.text.x = element_text(angle = 0, size = 16),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = amkl_current,
  var = "Phase",
  group.by = "predicted.celltype.l2") +
  labs(title = paste0("Cell cycle phase distribution by annotated cell type\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))
dittoBarPlot(
  object = amkl_current,
  var = "predicted.celltype.l2",
  group.by = "Phase",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by cell cycle phase\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))

###
# Markers:
###
amkl_current.markers <- FindAllMarkers(amkl_current, only.pos = FALSE, min.pct = 0.05, logfc.threshold = 0.25)
amkl_current.markers <- amkl_current.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))
mostDiffMarkers <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_max(n = 100, order_by = avg_log2FC)
mostAltDiffMarkers <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_max(n = 100, order_by = pct_ratio)
mostDiffMarkers_NEG <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_min(n = 100, order_by = avg_log2FC)
mostAltDiffMarkers_NEG <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_min(n = 100, order_by = pct_ratio)

write.csv(mostDiffMarkers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkers_NEG, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_NEG_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkers_NEG, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_NEG_", table_tag, ".csv"), 
          row.names=TRUE)

membrane_prots <- plasma_membrane_genes$GeneSymbol
mostDiffMarkers_membrane <- mostDiffMarkers[mostDiffMarkers$gene %in% membrane_prots,]
mostAltDiffMarkers_membrane <- mostAltDiffMarkers[mostAltDiffMarkers$gene %in% membrane_prots,]
mostDiffMarkers_NEG_membrane <- mostDiffMarkers_NEG[mostDiffMarkers_NEG$gene %in% membrane_prots,]
mostAltDiffMarkers_NEG_membrane <- mostAltDiffMarkers_NEG[mostAltDiffMarkers_NEG$gene %in% membrane_prots,]

write.csv(mostDiffMarkers_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_membrane_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkers_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_membrane_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkers_NEG_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_NEG_membrane_", table_tag, ".csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkers_NEG_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_NEG_membrane_", table_tag, ".csv"), 
          row.names=TRUE)

###
# Next block not generalized!!!!
###
amkl_current_DTP.markers <- FindMarkers(object = amkl_current, 
                                             only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                                             ident.1 = 'MLN0.5uM', group.by = 'Treatment')
amkl_current_DTP.markers <- amkl_current_DTP.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))
amkl_current_NT.markers <- FindMarkers(object = amkl_current, 
                                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                                       ident.1 = 'NT', group.by = 'Treatment')
amkl_current_NT.markers <- amkl_current_NT.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))

write.csv(amkl_current_DTP.markers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_MLN_vs_NT", ".csv"), 
          row.names=TRUE)
write.csv(amkl_current_NT.markers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_NT_vs_MLN", ".csv"), 
          row.names=TRUE)
# G1:
# (Make sure to generate the G1 subset first...)
amkl_current_DTP_G1.markers <- FindMarkers(object = amkl_current_G1, 
                                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                                        ident.1 = 'MLN0.5uM', group.by = 'Treatment')
amkl_current_DTP_G1.markers <- amkl_current_DTP_G1.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))
amkl_current_NT_G1.markers <- FindMarkers(object = amkl_current_G1, 
                                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                                       ident.1 = 'NT', group.by = 'Treatment')
amkl_current_NT_G1.markers <- amkl_current_NT_G1.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))

write.csv(amkl_current_DTP_G1.markers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_MLN_vs_NT_G1", ".csv"), 
          row.names=TRUE)
write.csv(amkl_current_NT_G1.markers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_NT_vs_MLN_G1", ".csv"), 
          row.names=TRUE)



###
# Save Seurat object without any analyses products:
###
SaveH5Seurat(amkl_current, filename = paste0("scRNAseq_", table_tag), overwrite = TRUE)


###
# Load H5 Seurat objects: 
###
amkl_current <- amkl_NT_DTP
current_tag <- "NT vs. DTP"
table_tag <- "NT_DTP"
amkl_current <- LoadH5Seurat(paste0("scRNAseq_", table_tag, ".h5seurat"))
amkl_current_G1 <- LoadH5Seurat(paste0("scRNAseq_", table_tag, "_G1.h5seurat"))

hfile <- Connect(paste0("scRNAseq_", table_tag, "_G1.h5seurat"))
hfile
hfile$index()
###

###
# TODO:
# ANK2 overexpressed in resistant cells, NCAM1 slightly more highlighted in DTPs.
# Look for surface antigens that are coexpressed with ANK2! (it's not necessarily on the surface)
# Differential expression analysis for Treatment groups? See what else is overexpressed in resistant cells
# and cross reference that with overexpression in the less differentiated clusters?
# 
###
stemness_resistant <- list(c("ANK2", "HLF"))
amkl_current_test <- AddModuleScore(
  object = amkl_current_test,
  features = stemness_resistant,
  pool = NULL,
  nbin = 24,
  ctrl = 100,
  k = FALSE,
  assay = NULL,
  name = "ANK2_HLF_coexpression",
  seed = 1,
  search = FALSE,
  slot = "data")
FeaturePlot(amkl_current_test, features = c("ANK2_HLF_coexpression1"), reduction = "umap.cca")

cols_highlight = c("purple")
cells_to_highlight <- list(WhichCells(amkl_current_test, expression = (ANK2 > 0.3 & HLF > 0.2 &
                                                                        CD53 < 1)))
p_test_ANK <- DimPlot(amkl_current_test, reduction = "umap.cca", cells.highlight= cells_to_highlight,
                     cols.highlight = cols_highlight, cols= "grey",
                     label = TRUE, label.size = 1, repel = TRUE)

###
# Run the basic analysis (PCA, Neighbors, clustering, UMAP) on the G1 subset:
###
amkl_current_G1 <- RunPCA(amkl_current_G1, features = VariableFeatures(object = amkl_current_G1))
DimPlot(amkl_current_G1, reduction = "pca")

pca_table_NT_DTP_G1 <- pca_table_G1
pca_table__NT_RES_G1 <- pca_table_G1
pca_table_G1 = as.data.frame(amkl_current_G1@reductions[["pca"]]@feature.loadings)
cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'Early Eryth'))
cols_highlight = c("red" ,"purple", "orange", "green", "blue4")
# cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'Prog Mk'))
# cols_highlight = c("orange")
DimPlot(amkl_current_G1, reduction = "pca", dims = c(2, 4), group.by = c("predicted.celltype.l2"), 
        pt.size = 2, sizes.highlight = 2,
        cells.highlight= cells_to_highlight,
        cols.highlight = cols_highlight) +
  scale_color_manual(labels=c('Other', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("grey", "red" ,"purple", "orange", "green", "blue4")) +
  labs(title = paste0("Azimuth cell type annotations\n G0/G1\n", current_tag))


DimHeatmap(amkl_current_G1, dims = 1:12, balanced = TRUE)
ElbowPlot(amkl_current_G1)

amkl_current_G1 <- FindNeighbors(amkl_current_G1, dims = 1:14, k.param = 50)

# Exp1:
amkl_current_G1 <- FindClusters(amkl_current_G1, resolution = 0.5, group.singletons = FALSE)
# Exp2 / MLN:
amkl_current_G1 <- FindClusters(amkl_current_G1, resolution = 0.3, group.singletons = FALSE)

# Exp1 / MLN:
amkl_current_G1 <- RunUMAP(amkl_current_G1, dims = 1:12,
                           min.dist = 0.001, spread = 0.4,
                           n.neighbors = 50,
                           negative.sample.rate = 15)
# Exp2:
amkl_current_G1 <- RunUMAP(amkl_current_G1, dims = 1:12,
                           min.dist = 0.1, spread = 0.4,
                           n.neighbors = 50,
                           negative.sample.rate = 15)

cluster_plot_G1 <- DimPlot(amkl_current_G1, reduction = "umap", label = FALSE, repel = TRUE, 
                           pt.size = pointsize, label.size = 1) +
  poster_theme_feature + poster_xlab + guides(colour = guide_legend(override.aes = list(size=pointsize))) +
  labs(title = paste0("ELF-153 cells by clusters"),
       subtitle = current_subtitle_G1)

VlnPlot(amkl_current_G1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

DimPlot(amkl_current_G1, reduction = "umap", label = FALSE, group.by="Treatment", pt.size = 3) +
  scale_color_manual(labels=c('N.T', 'MLN'),
                     values=c("blue4", "tomato3")) +
  poster_theme_feature + poster_xlab + guides(colour = guide_legend(override.aes = list(size=pointsize))) +
  labs(title = "ELF-153 cells by treatment",
       subtitle = current_subtitle_G1,
       color = "Treatment")

table(amkl_current_G1@meta.data[["predicted.celltype.l2"]])
amkl_current_G1 <- subset(amkl_current_G1, subset = (predicted.celltype.l2 == 'HSC' | predicted.celltype.l2 == 'LMPP' |
                                                       predicted.celltype.l2 == 'Prog Mk' | predicted.celltype.l2 == 'EMP' |
                                                       predicted.celltype.l2 == 'Early Eryth'))
table(amkl_current_G1@meta.data[["predicted.celltype.l2"]])

cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(amkl_current_G1, expression = predicted.celltype.l2 == 'Early Eryth'))
cols_highlight = c("red", "purple", "orange", "green", "blue4")
p1_merged_G1 <- DimPlot(amkl_current_G1, reduction = "umap",
                        group.by = "predicted.celltype.l2", 
                        cells.highlight= cells_to_highlight,
                        cols.highlight = cols_highlight, cols= "grey",
                        label = FALSE, label.size = 1, repel = TRUE, sizes.highlight = pointsize) +
  scale_color_manual(labels=c('Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("red" ,"purple", "orange", "green", "blue4")) +
  poster_theme_feature + poster_xlab + guides(colour = guide_legend(override.aes = list(size=pointsize))) +
  labs(title = "Azimuth cell type annotations",
       subtitle = current_subtitle_G1)

cluster_colors <- ggplotColours(n = nrow(as.data.frame(table(Idents(amkl_current_G1)))))
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "seurat_clusters",
  group.by = "seurat_clusters",
  color.panel = cluster_colors) +
  labs(title = paste0("Number of cells per cluster \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))


# Bar plots:
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "predicted.celltype.l2",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
# ) +
  labs(title = paste0("Annotated cell types \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = amkl_current_G1,
  var = "predicted.celltype.l2",
  group.by = "seurat_clusters",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by cluster \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "seurat_clusters",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by cluster \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))

dittoBarPlot(
  object = amkl_current_G1,
  var = "predicted.celltype.l2",
  group.by = "Treatment",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by treatment \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "predicted.celltype.l2",
  group.by = "Treatment",
  color.panel = c("red4", "purple", "blue4", "green", "orange")) +
  labs(title = paste0("Annotated cell type distribution by treatment \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))

dittoBarPlot(
  object = amkl_current_G1,
  var = "Treatment",
  group.by = "seurat_clusters",
  color.panel = c("tomato3", "blue4")) +
  labs(title = paste0("Treatment distribution by cluster \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "Treatment",
  group.by = "seurat_clusters",
  color.panel = c("tomato3", "blue4")) +
  labs(title = paste0("Treatment distribution by cluster \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))

dittoBarPlot(
  object = amkl_current_G1,
  var = "seurat_clusters",
  group.by = "Treatment",
  color.panel = cluster_colors) +
  labs(title = paste0("Cluster distribution by treatment \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))
dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "seurat_clusters",
  group.by = "Treatment",
  color.panel = cluster_colors) +
  labs(title = paste0("Cluster distribution by treatment \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_text(size = 20),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))


write.csv(mostDiffMarkersmerged_NT_MLN, "D:\\user\\Documents\\scRNAseq Analyses\\20230904 Parameters\\mostDiffMarkersmerged_NT_MLN.csv", row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_NT_MLN, "D:\\user\\Documents\\scRNAseq Analyses\\20230904 Parameters\\mostAltDiffMarkersmerged_NT_MLN.csv", row.names=TRUE)

# mostDiffMarkersmerged_MLN_NT
# mostAltDiffMarkersmerged_MLN_NT
# mostDiffMarkersmerged_diMF_NT
# mostAltDiffMarkersmerged_diMF_NT
# mostDiffMarkersmerged_NT_MLN
# mostAltDiffMarkersmerged_NT_MLN
# mostDiffMarkersmerged_NT_diMF
# mostAltDiffMarkersmerged_NT_diMF

##

###
# Save Seurat object without any analyses products:
###
SaveH5Seurat(amkl_current_G1, filename = paste0("scRNAseq_", table_tag, "_G1"), overwrite = TRUE)

###
###

amkl_current_G1.markers <- FindAllMarkers(amkl_current_G1, only.pos = FALSE, min.pct = 0.05, logfc.threshold = 0.25)
amkl_current_G1.markers <- amkl_current_G1.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))
mostDiffMarkersmerged_G1 <- amkl_current_G1.markers %>%
  group_by(cluster) %>%
  slice_max(n = 1000, order_by = avg_log2FC)
mostAltDiffMarkersmerged_G1 <- amkl_current_G1.markers %>%
  group_by(cluster) %>%
  slice_max(n = 1000, order_by = pct_ratio)
mostDiffMarkersmerged_NEG_G1 <- amkl_current_G1.markers %>%
  group_by(cluster) %>%
  slice_min(n = 1000, order_by = avg_log2FC)
mostAltDiffMarkersmerged_NEG_G1 <- amkl_current_G1.markers %>%
  group_by(cluster) %>%
  slice_min(n = 1000, order_by = pct_ratio)

write.csv(amkl_current_G1.markers, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\clusterDE_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkersmerged_G1, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_G1, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkersmerged_NEG_G1, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_NEG_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_NEG_G1, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_NEG_", table_tag, "_G1.csv"), 
          row.names=TRUE)

###
#
###

###

# Genes in bulk RNA seq DE in ERG+85 high:
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ACTN1"), pt.size = pointsize, reduction = "umap") # cor
FeaturePlot(amkl_current_G1, features = c("ATG4A"), pt.size = pointsize, reduction = "umap") # some cor
FeaturePlot(amkl_current_G1, features = c("ATG9B"), pt.size = pointsize, reduction = "umap") # irrelevant
FeaturePlot(amkl_current_G1, features = c("ARRDC4"), pt.size = pointsize, reduction = "umap") # maybe weak cor
FeaturePlot(amkl_current_G1, features = c("ALDH5A1"), pt.size = pointsize, reduction = "umap") # cor
FeaturePlot(amkl_current_G1, features = c("ALOX12-AS1"), pt.size = pointsize, reduction = "umap") # weak anti-cor
FeaturePlot(amkl_current_G1, features = c("AASDHPPT"), pt.size = pointsize, reduction = "umap") # cor
FeaturePlot(amkl_current_G1, features = c("ABCC1"), pt.size = pointsize, reduction = "umap") # cor
RidgePlot(amkl_current_G1, features = c("ABCC1"))
FeaturePlot(amkl_current_G1, features = c("ADARB2"), pt.size = pointsize, reduction = "umap") # weak cor, only in NT
RidgePlot(amkl_current_G1, features = c("ADARB2"))
FeaturePlot(amkl_current_G1, features = c("ACTN1"), pt.size = pointsize, reduction = "umap")

FeaturePlot(amkl_current_G1, features = c("CD48"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("CD86"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("CD109"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("CD109"), pt.size = pointsize, reduction = "umap")
bob <- RidgePlot(amkl_current_G1, features = c("CD109"), group.by = "predicted.celltype.l2", y.max = c(1))
RidgePlot(amkl_current_G1, features = c("CD109"), group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD109", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD109", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("CD180"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("HLX"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("GPR82"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "GPR82", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "GPR82", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current, features = c("GPR82"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("FGF2"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("FGF2"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("IGF1R"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("GATA1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("GATA1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("NCAM1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("NCAM1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("HLF"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "HLF", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "HLF", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("SERPINE1"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "SERPINE1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "SERPINE1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("GPR135"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "GPR135", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "GPR135", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("LINC01515"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "LINC01515", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "LINC01515", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("AL450384.2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "AL450384.2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "AL450384.2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("HELLPAR"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "HELLPAR", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "HELLPAR", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("SLC16A1-AS1"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "NCAM1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "NCAM1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("NCAM1"), pt.size = pointsize, reduction = "umap")
RidgePlot(amkl_current_G1, features = c("NCAM1"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("NCAM1"), group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "NCAM1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "NCAM1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("SYNDIG1"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "SYNDIG1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "SYNDIG1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("ANK2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "ANK2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "ANK2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("DLG2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "DLG2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "DLG2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("CD53"), pt.size = pointsize, reduction = "umap")
RidgePlot(amkl_current_G1, features = c("CD53"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("CD53"), group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD53", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD53", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "ERG", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "ERG", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("PLEK"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "PLEK", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "PLEK", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("NCAM2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "NCAM2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "NCAM2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("TMEM200A"), pt.size = pointsize, reduction = "umap")
RidgePlot(amkl_current_G1, features = c("TMEM200A"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("TMEM200A"), group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "TMEM200A", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "TMEM200A", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("ADARB2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "ADARB2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "ADARB2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("FLT3"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("FLT3LG"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "FLT3", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "FLT3", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("FLT3"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("FLT3"), group.by = "Treatment")
FeaturePlot(amkl_current_G1, features = c("MGAM"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "MGAM", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "MGAM", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("MKI67"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "MKI67", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "MKI67", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("JCHAIN"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "JCHAIN", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "JCHAIN", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_NT_DTP_G1, features = c("IGHM"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_NT_DTP_G1, features = "IGHM", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_NT_DTP_G1, features = "IGHM", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("IGHM"), pt.size = pointsize, reduction = "umap")
RidgePlot(amkl_current_G1, features = c("IGHM"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("IGHM"), group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "IGHM", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "IGHM", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("CRYBG1"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "CRYBG1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CRYBG1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("CD180"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "CD180", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD180", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("BEX3"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "TMEM109", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "OSBPL6", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("GPR82"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "CD9", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD9", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_G1, features = c("CD9"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("CD63"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("ADAMTS6"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("CD9"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current, features = c("CD63"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current, features = "CD9", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current, features = "CD9", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current, features = c("predicted.celltype.l2"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_NT_DTP, features = c("ADAMTS6"), pt.size = pointsize, reduction = "umap")
RidgePlot(amkl_current, features = c("CD9"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current, features = c("CD9"), group.by = "Treatment")
RidgePlot(amkl_current, features = c("CD63"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current, features = c("CD63"), group.by = "Treatment")
RidgePlot(amkl_current_G1, features = c("CD63"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("CD9"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_DTP, features = c("CD9"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_DTP, features = c("CD9"), group.by = "Treatment")
RidgePlot(amkl_NT_DTP, features = c("CD63"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_DTP, features = c("CD63"), group.by = "Treatment")
RidgePlot(amkl_NT_DTP_G1, features = c("FLT3"), group.by = "Treatment")

# For MLN analysis:
FeaturePlot(amkl_current_G1, features = c("ABCB1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
RidgePlot(subset(amkl_current_G1, subset = (Treatment == 'MLN0.5uM')), features = c("ABCB1"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("ABCB1"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("ABCB1"), group.by = "Treatment")
RidgePlot(amkl_current_G1, features = c("ABCB1"))


# Generate surface markers list of marker genes:
surface_prots <- ligand_receptor_genes$to
mostDiffMarkersmerged_surface <- mostDiffMarkersmerged[mostDiffMarkersmerged$gene %in% surface_prots,]
mostAltDiffMarkersmerged_surface <- mostAltDiffMarkersmerged[mostAltDiffMarkersmerged$gene %in% surface_prots,]
mostDiffMarkersmerged_NEG_surface <- mostDiffMarkersmerged_NEG[mostDiffMarkersmerged_NEG$gene %in% surface_prots,]
mostAltDiffMarkersmerged_NEG_surface <- mostAltDiffMarkersmerged_NEG[mostAltDiffMarkersmerged_NEG$gene %in% surface_prots,]

ligands <- ligand_receptor_genes$from
mostDiffMarkersmerged_ligands <- mostDiffMarkersmerged[mostDiffMarkersmerged$gene %in% ligands,]
mostAltDiffMarkersmerged_ligands <- mostAltDiffMarkersmerged[mostAltDiffMarkersmerged$gene %in% ligands,]
mostDiffMarkersmerged_NEG_ligands <- mostDiffMarkersmerged_NEG[mostDiffMarkersmerged_NEG$gene %in% ligands,]
mostAltDiffMarkersmerged_NEG_ligands <- mostAltDiffMarkersmerged_NEG[mostAltDiffMarkersmerged_NEG$gene %in% ligands,]

membrane_prots <- plasma_membrane_genes$GeneSymbol
mostDiffMarkersmerged_G1_membrane <- mostDiffMarkersmerged_G1[mostDiffMarkersmerged_G1$gene %in% membrane_prots,]
mostAltDiffMarkersmerged_G1_membrane <- mostAltDiffMarkersmerged_G1[mostAltDiffMarkersmerged_G1$gene %in% membrane_prots,]
mostDiffMarkersmerged_NEG_G1_membrane <- mostDiffMarkersmerged_NEG_G1[mostDiffMarkersmerged_NEG_G1$gene %in% membrane_prots,]
mostAltDiffMarkersmerged_NEG_G1_membrane <- mostAltDiffMarkersmerged_NEG_G1[mostAltDiffMarkersmerged_NEG_G1$gene %in% membrane_prots,]

write.csv(mostDiffMarkersmerged_G1_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_membrane_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_G1_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_membrane_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkersmerged_NEG_G1_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_NEG_membrane_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_NEG_G1_membrane, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_NEG_membrane_", table_tag, "_G1.csv"), 
          row.names=TRUE)
# For tramscription factor encoding genes:
TF_prots <- TF_genes$GeneSymbol
mostDiffMarkersmerged_G1_TF <- mostDiffMarkersmerged_G1[mostDiffMarkersmerged_G1$gene %in% TF_prots,]
mostAltDiffMarkersmerged_G1_TF <- mostAltDiffMarkersmerged_G1[mostAltDiffMarkersmerged_G1$gene %in% TF_prots,]
mostDiffMarkersmerged_NEG_G1_TF <- mostDiffMarkersmerged_NEG_G1[mostDiffMarkersmerged_NEG_G1$gene %in% TF_prots,]
mostAltDiffMarkersmerged_NEG_G1_TF <- mostAltDiffMarkersmerged_NEG_G1[mostAltDiffMarkersmerged_NEG_G1$gene %in% TF_prots,]

write.csv(mostDiffMarkersmerged_G1_TF, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_TF_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_G1_TF, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_TF_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostDiffMarkersmerged_NEG_G1_TF, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostDiffMarkers_NEG_TF_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(mostAltDiffMarkersmerged_NEG_G1_TF, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\mostAltDiffMarkers_NEG_TF_", table_tag, "_G1.csv"), 
          row.names=TRUE)

FeaturePlot(amkl_current_test, features = c("MARKERS0"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("MARKERS0"), pt.size = pointsize)
VlnPlot(amkl_current_G1, features = c("MARKERS0"))
VlnPlot(amkl_current_G1, features = "MARKERS0", split.by = "Treatment", group.by = "Treatment")
FeaturePlot(amkl_current_G1, features = c("ASS1"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("ANK2"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("VLDLR-AS1"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("OSBPL6"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("DST"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("DDIT4"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("GATA3"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("IGHM"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("DST"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("DST"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("JCHAIN"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("HTR7"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("GATA1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("CD48"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("FTX"), pt.size = pointsize)
FeaturePlot(amkl_current_test, features = c("CD33"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize)
VlnPlot(amkl_current_G1, features = c("ERG"))
VlnPlot(amkl_current_G1, features = "ERG", split.by = "Treatment", group.by = "Treatment")
FeaturePlot(amkl_current_G1, features = c("HLF"), pt.size = pointsize)
VlnPlot(amkl_current_G1, features = c("HLF"))
VlnPlot(amkl_current_G1, features = "HLF", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD33", split.by = "Treatment", group.by = "Treatment")
FeaturePlot(amkl_current_G1, features = c("FLT3"))
VlnPlot(amkl_current_G1, features = c("FLT3"))
FeaturePlot(amkl_current_G1, features = c("ACTB"))
VlnPlot(amkl_current_G1, features = c("PFN1"))
FeaturePlot(amkl_current_G1, features = c("KIT"))
VlnPlot(amkl_current_G1, features = c("KIT"))
FeaturePlot(amkl_current_G1, features = c("ITGA2B"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ITGA4"), pt.size = pointsize)
VlnPlot(amkl_current_G1, features = c("ITGA4"))
FeaturePlot(amkl_current_G1, features = c("PELI1"))
VlnPlot(amkl_current_G1, features = c("PELI1"))
FeaturePlot(amkl_current_G1, features = c("GAPDH"))
VlnPlot(amkl_current_G1, features = c("GAPDH"))
FeaturePlot(amkl_current_G1, features = c("PROCR"))
VlnPlot(amkl_current_G1, features = c("PROCR"))
FeaturePlot(amkl_current_test, features = c("ITGA2B"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("SYNDIG1"), pt.size = pointsize)
VlnPlot(amkl_current_G1, features = c("PROCR"))
VlnPlot(amkl_current_G1, features = c("ERG"))
FeaturePlot(amkl_current_G1, features = c("CD9"), pt.size = pointsize)
FeaturePlot(amkl_current_G1, features = c("CD109"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("SERPINE1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ADM"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("HSPA1B"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("TNFRSF10D"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("TNFRSF10D"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("NCAM1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("FLT3"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("ERG"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("GATA2"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("RUNX1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("LMO2"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("LYL1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("TAL1"), pt.size = pointsize, reduction = "umap")
FeaturePlot(amkl_current_G1, features = c("NECTIN2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current_G1, features = "NECTIN2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "NECTIN2")
VlnPlot(amkl_current_G1, features = "NECTIN2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current, features = c("NECTIN2"), pt.size = pointsize, reduction = "umap")
VlnPlot(amkl_current, features = "NECTIN2", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current, features = "NECTIN2")
VlnPlot(amkl_current, features = "NECTIN2", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(amkl_current_test, features = c("FLT3"))
VlnPlot(amkl_current_test, features = c("CD109"))
FeaturePlot(amkl_current_G1, features = c("CXCL8"))
FeaturePlot(amkl_current_test, features = c("CXCL8"))
VlnPlot(amkl_current_test, features = c("CXCL8"))
VlnPlot(amkl_current_test, features = "CXCL8", split.by = "Phase", group.by = "Phase")
VlnPlot(amkl_current_G1, features = "TNFRSF10D", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "SYNDIG1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "FLT3", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "FLT3")
VlnPlot(amkl_current_G1, features = "FLT3", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "CD109", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD109")
VlnPlot(amkl_current_G1, features = "CD109", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "NCAM1", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "NCAM1")
VlnPlot(amkl_current_G1, features = "CD9", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "CD53", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "CD53")
VlnPlot(amkl_current_G1, features = "ERG")
VlnPlot(amkl_current_G1, features = "CD9", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = "SYNDIG1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "SYNDIG1", split.by = "Treatment", group.by = "Treatment")
VlnPlot(amkl_current_test, features = "MKI67", split.by = "Phase", group.by = "Phase")
FeaturePlot(amkl_current_test, features = c("NCAM1"), pt.size = pointsize)
VlnPlot(amkl_current_test, features = "FLT3", split.by = "Phase", group.by = "Phase")
VlnPlot(amkl_current_test, features = "nCount_RNA", split.by = "Phase", group.by = "Phase")
VlnPlot(amkl_current_G1, features = "BRCA1")
VlnPlot(amkl_current_G1, features = "BRCA2")
 
# By membrane tables:
pointsize = 2
# TODO:
# How do I deduce, from these DE analyses, the proper threshold for FACS?
# For cluster 0:
markers$MARKERS0 <- c("NCAM1", "SYNDIG1", "CLIC1")
MARKERS0weights <- c(0.5, 1, -0.3)
markers$MARKERS0 <- c("CD109", "FABP5", "MDGA2")
MARKERS0weights <- c(1, 0.3, 0.6)
# Shortlist of poor prognosis related DTP markers:
markers <- as.data.frame(c())
markers$MARKERS0 <- c("TMEM200A",
                      "CD109",
                      "HOXA3",
                      "ALCAM",
                      "TANC2",
                      "CA3",
                      "GLCCI1",
                      "APOLD1",
                      "GPRIN3",
                      "SCAPER",
                      "DSE",
                      "KAZN",
                      "N4BP2",
                      "AMZ1",
                      "MTMR1",
                      "RFTN1",
                      "BCL2",
                      "PRR5L",
                      "ALPK1",
                      "PLCB1",
                      "HIST1H1D",
                      "SNX10",
                      "PPARA",
                      "MAGI3",
                      "HLF",
                      "FLT3")
MARKERS0weights <- c(2,
                     2,
                     2,
                     2,
                     1,
                     1,
                     0.5,
                     1,
                     0.5,
                     1,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     1,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     0.5,
                     1,
                     0.5)
MARKERS0weights <- c(1,1,1,1,1,
                     1,1,1,1,1,
                     1,1,1,1,1,
                     1,1,1,1,1,
                     1,1,1,1,1,1)
MARKERS0 <- markers$MARKERS0
baseG1 <- FetchData(amkl_current_G1, vars = MARKERS0)
baseG1 <- as.data.frame(baseG1)
baseG1 <- baseG1 %>% 
  mutate(MARKERS0 = 0)
for (i in 1:length(MARKERS0)) {
  if (MARKERS0[i] %in% colnames(baseG1)) {
    baseG1[MARKERS0[i]] <- baseG1[MARKERS0[i]] * MARKERS0weights[i]
    baseG1$MARKERS0 = baseG1$MARKERS0 + baseG1[MARKERS0[i]]
  }
}
###
# Generating the metadata for the enrichment score of DTP_LOW_SURVIVAL_GENES,
# A.K.A DTP_GS:
###
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = baseG1$MARKERS0,
  col.name = 'DTP_LOW_SURVIVAL_GENES'
)

# baseG1 <- FetchData(amkl_NT_res_G1, vars = MARKERS0)
# baseG1 <- as.data.frame(baseG1)
# baseG1 <- baseG1 %>%
#   mutate(MARKERS0 = 0)
# for (i in 1:length(MARKERS0)) {
#   if (MARKERS0[i] %in% colnames(baseG1)) {
#     baseG1[MARKERS0[i]] <- baseG1[MARKERS0[i]] * MARKERS0weights[i]
#     baseG1$MARKERS0 = baseG1$MARKERS0 + baseG1[MARKERS0[i]]
#   }
# }
# amkl_NT_res_G1 <- AddMetaData(
#   object = amkl_NT_res_G1,
#   metadata = baseG1$MARKERS0,
#   col.name = 'DTP_LOW_SURVIVAL_GENES'
# )

FeaturePlot(amkl_current_G1, features = c("DTP_LOW_SURVIVAL_GENES"), pt.size = 3, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("DTP_LOW_SURVIVAL_GENES"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

VlnPlot(amkl_current_G1, features = "DTP_LOW_SURVIVAL_GENES", split.by = "Treatment")
VlnPlot(amkl_current_G1, features = "DTP_LOW_SURVIVAL_GENES")
VlnPlot(amkl_NT_res_G1, features = "DTP_LOW_SURVIVAL_GENES", split.by = "Treatment")
VlnPlot(amkl_NT_res_G1, features = "DTP_LOW_SURVIVAL_GENES")

#
VlnPlot(amkl_NT_res_G1, features = "CD180", split.by = "Treatment")
VlnPlot(amkl_NT_res_G1, features = "TMEM200A", split.by = "Treatment")
VlnPlot(amkl_NT_res_G1, features = "HOXA5", split.by = "Treatment")
VlnPlot(amkl_NT_res_G1, features = "DTP_LOW_SURVIVAL_GENES", split.by = "Treatment")
VlnPlot(amkl_NT_res_G1, features = "DTP_LOW_SURVIVAL_GENES", split.by = "Treatment")


# Add subset for cluster and cellType to find fine tuned markers with FindMarkers:
# clusType
# TODO: move this block to a more appropriate loaction in my code!
baseG1t <- FetchData(amkl_current_G1, vars = c("predicted.celltype.l2", "seurat_clusters"))
baseG1t <- as.data.frame(baseG1t)
baseG1t <- baseG1t %>% mutate(clusType = "other")
baseG1t$clusType = paste0(baseG1t$seurat_clusters, " ", baseG1t$predicted.celltype.l2)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = baseG1t$clusType,
  col.name = 'clusType'
)

markers0 <- FindMarkers(object = amkl_current_G1, ident.1 = '0 HSC', group.by = 'clusType',
                       only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers1 <- FindMarkers(object = amkl_current_G1, ident.1 = '1 HSC', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers2 <- FindMarkers(object = amkl_current_G1, ident.1 = '2 HSC', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers3 <- FindMarkers(object = amkl_current_G1, ident.1 = '3 HSC', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers4 <- FindMarkers(object = amkl_current_G1, ident.1 = '4 HSC', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers5 <- FindMarkers(object = amkl_current_G1, ident.1 = '5 HSC', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers0EMP <- FindMarkers(object = amkl_current_G1, ident.1 = '0 EMP', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
markers1EMP <- FindMarkers(object = amkl_current_G1, ident.1 = '1 EMP', group.by = 'clusType',
                        only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)

# markers0_HSC_NT_RES <- markers0
# markers1_HSC_NT_RES <- markers1
# markers2_HSC_NT_RES <- markers2
# markers3_HSC_NT_RES <- markers3
# markers4_HSC_NT_RES <- markers4
# markers5_HSC_NT_RES <- markers5
# markers0_EMP_NT_RES <- markers0EMP
# markers1_EMP_NT_RES <- markers1EMP
markers0_HSC_NT_DTP <- markers0
markers1_HSC_NT_DTP <- markers1
markers2_HSC_NT_DTP <- markers2
markers3_HSC_NT_DTP <- markers3
markers4_HSC_NT_DTP <- markers4
markers0_EMP_NT_DTP <- markers0EMP
markers1_EMP_NT_DTP <- markers1EMP
markers0_HSC_NT_MLN <- markers0
markers1_HSC_NT_MLN <- markers1
markers2_HSC_NT_MLN <- markers2
markers3_HSC_NT_MLN <- markers3
markers0_EMP_NT_MLN <- markers0EMP
markers1_EMP_NT_MLN <- markers1EMP


write.csv(markers0, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr0_HSC_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(markers1, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr1_HSC_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(markers4, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr4_HSC_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(markers5, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr5_HSC_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(markers0EMP, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr0_EMP_", table_tag, "_G1.csv"), 
          row.names=TRUE)
write.csv(markers1EMP, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\DE_clusetr1_EMP_", table_tag, "_G1.csv"), 
          row.names=TRUE)

# Markers in the MLN experiment:
FeaturePlot(amkl_current_G1, features = c("SAMD3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ADARB2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("DLG2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CLNK"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# HCG17 and RYR2 negatively correlated with ERG-high LSC in diMF and in MLN, but positively correlated with them in RES:
FeaturePlot(amkl_current_G1, features = c("HCG17"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("RYR2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ASS1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_NT_res_G1, features = c("HCG17"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("RYR2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("MYCN"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("MYC"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("AURKA"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("AURKB"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ROCK2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ROCK2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("MYCN"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("MYC"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("AURKA"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("AURKB"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("AURKC"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

# Some genes:
FeaturePlot(amkl_current_G1, features = c("CDK6"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("CD47"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("CD274"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab

# More genes for Debanjan:
genes_for_Debanjan = c(
  "ITGA2B",
  "ITGA3",
  "ITGA4",
  "ITGA5",
  "ITGA6",
  "ITGA7",
  "ITGA9",
  "ITGAE",
  "ITGAL",
  "ITGAM",
  "ITGAV",
  "ITGAX",
  "ITGB1",
  "ITGB2",
  "ITGB4",
  "ITGB7",
  "RNPS1",
  "ITGB3"
)
for (gene in genes_for_Debanjan) {
  f_plot <- FeaturePlot(amkl_NT_res_G1, features = c(gene), pt.size = pointsize, reduction = "umap", order = TRUE) +
    scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
    poster_theme_feature + poster_xlab
  print(f_plot)
  ggsave(paste0(gene, "_NT_RES_G1", ".jpg"))
}

FeaturePlot(amkl_current, features = c("ELK1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BRD4"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CIT"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("CIT"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

dittoBarPlot(
  object = amkl_current_G1,
  scale = "count",
  var = "Treatment",
  group.by = "clusType",
  color.panel = c("tomato3", "blue4")) +
  labs(title = paste0("Treatment distribution by cluster and cell type combinations \n G0/G1 phases\n", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))

pointsize = 4 # For posters
highlight_clusType <- '0 HSC'
cells_to_highlight <- list(WhichCells(amkl_NT_res_G1, expression = clusType == '0 HSC'))
cols_highlight = c("#442200")
p_clusType_G1 <- DimPlot(amkl_NT_res_G1, reduction = "umap",
                        group.by = "clusType", 
                        cells.highlight= cells_to_highlight,
                        cols.highlight = cols_highlight, cols= "grey",
                        label = FALSE, label.size = 1, repel = TRUE, 
                        sizes.highlight = pointsize, pt.size = pointsize) +
  scale_color_manual(labels=c('Other', '0 HSC'),
                     values=c("grey", "blue4")) +
  poster_theme_feature + poster_xlab +
  # labs(title = paste0("Combination of cluster and similar cell type: ", highlight_clusType),
  #      subtitle = current_subtitle_G1)
  labs(title = paste0("ERG-High LSCs - clusType ", highlight_clusType),
       subtitle = current_subtitle_G1)

cells_to_highlight <- list(WhichCells(amkl_NT_res_G1, expression = seurat_clusters == '4'))
cols_highlight = c("#442200")
p_clusType_G1 <- DimPlot(amkl_NT_res_G1, reduction = "umap",
                         group.by = "seurat_clusters", 
                         cells.highlight= cells_to_highlight,
                         cols.highlight = cols_highlight, cols= "grey",
                         label = FALSE, label.size = 1, repel = TRUE, 
                         sizes.highlight = 3, pt.size = 3) +
  scale_color_manual(labels=c('Other', 'Cluster 4'),
                     values=c("grey", "blue4")) +
  poster_theme_feature + poster_xlab +
  # labs(title = paste0("Inflammatory HSC-like cluster"),
  labs(title = paste0("ERG-Low LSCs - cluster 4"),
            subtitle = current_subtitle_G1)

FeaturePlot(amkl_current_G1, features = c("ALCAM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("ALCAM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("IGHM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("IGHM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("FLT3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PLK4"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("PLK4"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("ALCAM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("LAIR1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_NT_res_G1, features = c("ALCAM"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_NT_res_G1, features = c("LAIR1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("AR"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("AR"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# AR target genes:
# Looked them up but they're meaningless -
# KLK3, TMPRSS2, NKX3-1
#
FeaturePlot(amkl_current_G1, features = c("MYC"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("MYC"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("MYCN"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("MYCN"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("FKBP5"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("FKBP5"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("SREBF1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("SREBF1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("MEF2A"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("MEF2C"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("MTF2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("NR3C1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TCF4"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ZBED3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

# The Bubble plots:
DotPlot(object = amkl_current_G1, features = c("IGF1R", "ERG", "PRKDC", "FLI1", "RUNX1", "RUNX2",
                                               "CDK6", "MLLT3", "BCL2", "FLT3", "NFKB1", "TET1",
                                               "TMEM200A", "ALCAM",  "HOXA3", "PPARA", 
                                               "HLF", "BRCA2", "KRAS", "CD109", "ROCK2", "JUN", 
                                               "HIF1A", "TNFAIP3", "CUL3", "HOPX", 
                                               "LMO2", "ITGA4", "PLEK", "GATA2", "GATA1"),
        dot.scale = 10, cols = c( "#EEEEDD", "#0022AA", "#220044", "#FFCC11")) + 
  RotatedAxis() +
  labs(y = "Seurat Cluster",
       x = "",
       title = "Some genes and their expression by cluster in G0/G1")
full_plot <- DotPlot(object = amkl_current_G1, features = c("IGF1R", "ERG", "PRKDC", "FLI1", "RUNX1", "RUNX2",
                                                           "CDK6", "MLLT3", "BCL2", "FLT3", "NFKB1", "TET1",
                                                           "TMEM200A", "ALCAM",  "HOXA3", "PPARA", 
                                                           "HLF", "BRCA2", "KRAS", "CD109", "ROCK2", "JUN", 
                                                           "HIF1A", "TNFAIP3", "CUL3", "HOPX", 
                                                           "LMO2", "ITGA4", "PLEK", "GATA2", "GATA1"),
                     dot.scale = 10, cols = c( "#EEEEDD", "#0022AA", "#220044", "#FFCC11"),
                     group.by = "clusType") + 
  RotatedAxis() +
  labs(y = "clusType",
       x = "",
       title = "Some genes and their expression by clusType in G0/G1")

ct_counts <- table(amkl_current_G1$clusType)
keep_clusTypes <- names(ct_counts[ct_counts > 25])
full_plot$data <- subset(full_plot$data, id %in% keep_clusTypes)
full_plot

# And in NT vs. Res:
DotPlot(object = amkl_NT_res_G1, features = c("IGF1R", "ERG", "PRKDC", "FLI1", "RUNX1", "RUNX2",
                                              "CDK6", "MLLT3", "BCL2", "FLT3", "NFKB1", "TET1",
                                              "TMEM200A", "ALCAM",  "HOXA3", "PPARA", 
                                              "HLF", "BRCA2", "KRAS", "CD109", "ROCK2", "JUN", 
                                              "HIF1A", "TNFAIP3", "CUL3", "HOPX", 
                                              "LMO2", "ITGA4", "PLEK", "GATA2", "GATA1"),
        dot.scale = 10, cols = c( "#EEEEDD", "#0022AA", "#220044", "#FFCC11")) + 
  RotatedAxis() +
  labs(y = "Seurat Cluster",
       x = "",
       title = "Some genes and their expression by cluster in G0/G1")
full_plot <- DotPlot(object = amkl_NT_res_G1, features = c("IGF1R", "ERG", "PRKDC", "FLI1", "RUNX1", "RUNX2",
                                              "CDK6", "MLLT3", "BCL2", "FLT3", "NFKB1", "TET1",
                                              "TMEM200A", "ALCAM",  "HOXA3", "PPARA", 
                                              "HLF", "BRCA2", "KRAS", "CD109", "ROCK2", "JUN", 
                                              "HIF1A", "TNFAIP3", "CUL3", "HOPX", 
                                              "LMO2", "ITGA4", "PLEK", "GATA2", "GATA1"),
        dot.scale = 10, cols = c( "#EEEEDD", "#0022AA", "#220044", "#FFCC11"),
        group.by = "clusType") + 
  RotatedAxis() +
  labs(y = "clusType",
       x = "",
       title = "Some genes and their expression by clusType in G0/G1")

ct_counts <- table(amkl_NT_res_G1$clusType)
keep_clusTypes <- names(ct_counts[ct_counts > 25])
full_plot$data <- subset(full_plot$data, id %in% keep_clusTypes)
full_plot

# Genes implicated in drug sensitivity assays (BEATAML):
FeaturePlot(amkl_current_G1, features = c("IGF1R"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EGFR"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("NFKB1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BCL2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# And in d70:
FeaturePlot(amkl_NT_res_G1, features = c("IGF1R"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("EGFR"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("NFKB1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("BCL2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ERBB2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ABCB1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

amkl_NT_DTP_G1_ERG_H_LSC <- subset(amkl_NT_DTP_G1, subset = (seurat_clusters == "1"))
amkl_NT_DTP_G1_ERG_L_LSC <- subset(amkl_NT_DTP_G1, subset = (seurat_clusters == "0"))

amkl_NT_res_G1_ERG_H_LSC <- subset(amkl_NT_res_G1, subset = (seurat_clusters == "0" | seurat_clusters == "1"))
amkl_NT_res_G1_ERG_L_LSC <- subset(amkl_NT_res_G1, subset = (seurat_clusters == "4"))
myGene <- "BCL2"
p <- VlnPlot(amkl_NT_res_G1_ERG_H_LSC, features = c(myGene), group.by = "seurat_clusters") +
  labs(title = paste0(myGene, " (G0/G1)"),
       subtitle = "NT vs. RES experiment")+
  # scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8)) +
  scale_linewidth_manual(values = 1) +
  stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "red")
p$layers[[1]]$aes_params$width = 0.5
p
p <- VlnPlot(amkl_NT_res_G1_ERG_L_LSC, features = c(myGene), group.by = "Treatment") +
  labs(title = paste0(myGene, " (G0/G1)"),
       subtitle = "NT vs. RES experiment")+
  # scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8)) +
  scale_linewidth_manual(values = 1) +
  stat_summary(fun = "mean", geom = "crossbar", width = 0.5, colour = "red")
p$layers[[1]]$aes_params$width = 0.5
p
RidgePlot(amkl_NT_res_G1_ERG_H_LSC, features = c(myGene), group.by = "seurat_clusters") + labs(title = paste0(myGene, " (G0/G1)"))


# TFs differentially expressed in DTP cluster (cluster 1 in G1):
FeaturePlot(amkl_current_G1, features = c("HIVEP2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("NR3C2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ZNF117"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ZNF91"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ZNF730"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ZNF519"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("RFX3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PBX3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HOXA3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HOXA6"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PPARA"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TET1"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab


FeaturePlot(amkl_NT_res_G1, features = c("ZNF730"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

#TFs
# Expression of TF gene: PAX5
# Overexpressed in differentiated cells: HMGA1
# Hardly expressed: PAX3, PAX4, PAX7, PAX8, PAX9
FeaturePlot(amkl_current_G1, features = c("HOXA3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("CA3"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("BRCA2"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("PAX5"), pt.size = pointsize, reduction = "umap", order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

###
VlnPlot(amkl_current_G1, features = "ERG", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "TMEM200A", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "CD109", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "RPL13A", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "RPS13", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = "RPL27", group.by = "Treatment")
VlnPlot(amkl_current, features = "ERG", group.by = "Treatment")
VlnPlot(amkl_current, features = "TMEM200A", group.by = "Treatment")
VlnPlot(amkl_current, features = "CD109", group.by = "Treatment")
VlnPlot(amkl_current, features = "RPL13A", group.by = "Treatment")
VlnPlot(amkl_current, features = "RPS13", group.by = "Treatment")
VlnPlot(amkl_current, features = "RPL27", group.by = "Treatment")
VlnPlot(amkl_NT_res, features = "RPL13A", group.by = "Treatment")
VlnPlot(amkl_NT_res, features = "RPS13", group.by = "Treatment")
VlnPlot(amkl_NT_res, features = "RPL27", group.by = "Treatment")
###
RidgePlot(amkl_current_G1, features = "NBEA", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = c("ALCAM"), group.by = "Treatment") + labs(title = "ALCAM (G0/G1)")
VlnPlot(amkl_current_G1, features = c("ALCAM"), group.by = "seurat_clusters") + labs(title = "ALCAM (G0/G1)")
VlnPlot(amkl_NT_res_G1, features = c("ALCAM"), group.by = "seurat_clusters") + labs(title = "ALCAM (G0/G1)")
RidgePlot(amkl_current_G1, features = "ALCAM", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "ALCAM", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "ALCAM", group.by = "Treatment")
RidgePlot(amkl_NT_res_G1, features = "ALCAM", group.by = "predicted.celltype.l2")

RidgePlot(amkl_NT_res_G1, features = "NECTIN2", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "BRCA1", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "BRCA2", group.by = "clusType")
RidgePlot(amkl_current_G1, features = "CD63", group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res_G1, features = "CD63", group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = "FLT3", group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res_G1, features = "FLT3", group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = "CD109", group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res_G1, features = "CD109", group.by = "predicted.celltype.l2")
RidgePlot(amkl_current, features = "CD109", group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res, features = "CD109", group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = "CD109", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "CD109", group.by = "clusType")
RidgePlot(amkl_current, features = "CD53", group.by = "predicted.celltype.l2")+
  scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8))
RidgePlot(amkl_NT_res, features = "CD53", group.by = "predicted.celltype.l2")+
  scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8))
RidgePlot(amkl_current, features = "CD63", group.by = "predicted.celltype.l2") +
  scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8)) +
  scale_linewidth_manual(values = 1) +
  # scale_discrete_manual("linewidth", values = seq(1, 1, length.out = 1)) +
  # ggridges::geom_ridgeline(linewidth = 1) +
  labs(subtitle = current_subtitle_G1)
RidgePlot(amkl_NT_res, features = "CD63", group.by = "predicted.celltype.l2")+
  scale_fill_manual(values = alpha(five_cellTypes_cols_lexi , 0.8)) +
  scale_linewidth_manual(values = 1) +
  labs(subtitle = "NT vs. RES experiment, G0/G1 Phases")



FeaturePlot(amkl_current_G1, features = c("GENTLES_LEUKEMIC_STEM_CELL_UP"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.4, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EPPERT_HSC_R"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EPPERT_LSC_R"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HALLMARK_ESTROGEN_RESPONSE_EARLY"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HALLMARK_KRAS_SIGNALING_DN"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HALLMARK_KRAS_SIGNALING_UP"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

# Specific genes for Yam:
RidgePlot(amkl_current_G1, features = c("ERG"), group.by = "Treatment") + labs(title = "ERG (G0/G1)")
VlnPlot(amkl_current_G1, features = c("ERG"), group.by = "Treatment") + labs(title = "ERG (G0/G1)")
RidgePlot(amkl_current, features = c("ERG"), group.by = "Treatment") + labs(title = "ERG (All phases)")
VlnPlot(amkl_current, features = c("ERG"), group.by = "Treatment") + labs(title = "ERG (All phases)")
RidgePlot(amkl_current_G1, features = c("MYC"), group.by = "Treatment") + labs(title = "MYC (G0/G1)")
VlnPlot(amkl_current_G1, features = c("MYC"), group.by = "Treatment") + labs(title = "MYC (G0/G1)")
RidgePlot(amkl_current, features = c("MYC"), group.by = "Treatment") + labs(title = "MYC (All phases)")
VlnPlot(amkl_current, features = c("MYC"), group.by = "Treatment") + labs(title = "MYC (All phases)")
VlnPlot(amkl_current_G1, features = c("ERG"), group.by = "clusType") + labs(title = "ERG (G0/G1)")
VlnPlot(amkl_current_G1, features = c("MYC"), group.by = "clusType") + labs(title = "MYC (G0/G1)")
RidgePlot(amkl_current, features = c("AURKB"), group.by = "Treatment") + labs(title = "AURKB (All phases)")
VlnPlot(amkl_current, features = c("AURKB"), group.by = "Treatment") + labs(title = "AURKB (All phases)")
pointsize = 4
myGene = "MYCN"
FeaturePlot(amkl_current_G1, features = c(myGene), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab + labs(title = paste0(myGene, " (G0/G1)"))
FeaturePlot(amkl_current, features = c(myGene), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab + labs(title = paste0(myGene, " (All phases)"))
VlnPlot(amkl_current_G1, features = c(myGene), group.by = "clusType") + labs(title = paste0(myGene, " (G0/G1)"))
RidgePlot(amkl_current_G1, features = c(myGene), group.by = "clusType") + labs(title = paste0(myGene, " (G0/G1)"))


# Expression of ERG dependent genes, according to Nasma's paper:
FeaturePlot(amkl_current, features = c("MYC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.3, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("PRKDC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) + 
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PRKDC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("PRKDC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.8, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PRKDC"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CDC5L"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CUL3"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TCF12"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
# Expression of genes that discern ERG high from ERG low:
FeaturePlot(amkl_current_G1, features = c("LAIR1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ALCAM"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("NECTIN2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# Expression of heptad genes:
FeaturePlot(amkl_current_G1, features = c("ERG"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("LMO2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("FLI1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("GATA2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("RUNX1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TAL1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("LYL1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# Misc. FeaturePlots:
FeaturePlot(amkl_current_G1, features = c("PLK1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("AURKA"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("AURKB"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ATF4"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TPX2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HIF1A"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ROCK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("STAT5"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("LATS2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BRAF"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("JAK1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("SYK"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TXK"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("IGF1R"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EPHB1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
# In RES:
FeaturePlot(amkl_current_G1, features = c("LATS2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("IGF1R"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("INSR"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("KIT"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BRAF"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("EPHB1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("JAK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TXK"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("SYK"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("LATS2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab


# See that LSC_MARKERS is defined first:
FeaturePlot(amkl_NT_res_G1, features = c("LSC_MARKERS"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.8, 1)) + 
  poster_theme_feature + poster_xlab
RidgePlot(amkl_current, features = "ERG", group.by = "Treatment")
RidgePlot(amkl_current_G1, features = "ERG", group.by = "Treatment")
RidgePlot(amkl_current_G1, features = "GAPDH", group.by = "Treatment")
RidgePlot(amkl_NT_res_G1, features = "TMEM200A", group.by = "Treatment")
RidgePlot(amkl_current_G1, features = "LSC_MARKERS", group.by = "clusType")
RidgePlot(amkl_NT_res_G1, features = "LSC_MARKERS", group.by = "clusType")
VlnPlot(amkl_current_G1, features = "LSC_MARKERS", group.by = "clusType") + 
  geom_hline(yintercept = 0, color = "red", size = 0.5) + geom_hline(yintercept = 2, color = "blue", size = 0.5)
VlnPlot(amkl_NT_res_G1, features = "LSC_MARKERS", group.by = "clusType")+ 
  geom_hline(yintercept = 0, color = "red", size = 0.5) + geom_hline(yintercept = 2, color = "blue", size = 0.5)
FeaturePlot(amkl_NT_res_G1, features = c("PLK4"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab

###
# Simplified coexpression with ALCAM:
###
amkl_NT_res_G1_back <- amkl_NT_res_G1
baseALCAM <- FetchData(amkl_current_G1, vars = c("ALCAM"))
baseALCAM <- as.data.frame(baseALCAM)
baseALCAM$isHigh <- with(baseALCAM, ifelse(ALCAM > 1, 'High', 'Low'))
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = baseALCAM$isHigh,
  col.name = 'ALCAM_GROUP'
)
markers_ALCAM <- FindMarkers(object = amkl_current_G1, 
                             only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                             ident.1 = 'High', group.by = 'ALCAM_GROUP')
markers_ALCAM <- markers_ALCAM %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))

cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = ALCAM > 1))
cols_highlight = c("#442200")
p_ALCAM_G1 <- DimPlot(amkl_current_G1, reduction = "umap",
                         group.by = "ALCAM_GROUP", 
                         cells.highlight= cells_to_highlight,
                         cols.highlight = cols_highlight, cols= "grey",
                         label = FALSE, label.size = 1, repel = TRUE, 
                         sizes.highlight = pointsize, pt.size = pointsize) +
  scale_color_manual(labels=c('Other', '0 HSC'),
                     values=c("grey", "blue4"))

FeaturePlot(amkl_current_G1, features = c("EPB41L2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ALCAM"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("KLF12"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CDK14"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("AKT3"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("NPW"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("OSBPL6"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("DST"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("EPB41L2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ALDH"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ANK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ANK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
# Efflux pumps:
FeaturePlot(amkl_current_G1, features = c("BRCP1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ABCB1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("BRCP1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("ABCB1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_MLN, features = c("ABCB1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
# Stemness:
FeaturePlot(amkl_current_G1, features = c("HOPX"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("GATA1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("MLLT3"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("MLLT3"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HLF"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("HLF"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("IGHM"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("HOXA5"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("JUN"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("JUN"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("RUNX2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("RUNX2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("SPINK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("SPINK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("TMEM200A"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("TMEM200A"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("TMEM200A"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("CD180"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("DMXL1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_DTP_G1, features = c("DMXL1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("LINC01117"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BRCA1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("BRCA2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("ANK2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("WEE1"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("DMXL2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("PRKN"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CD109"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CD53"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CD9"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
RidgePlot(amkl_current_G1, features = c("LINC01117"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res_G1, features = c("LINC01117"), group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = c("PRKN"), group.by = "predicted.celltype.l2")
VlnPlot(amkl_NT_res_G1, features = c("PRKN"), group.by = "predicted.celltype.l2")


select_HSC_genes <- c("JUN", "HLF", "FLT3", "HOPX", "MLLT3", "SPINK2", "HOXA5", "RUNX2", "TMEM200A")

FeaturePlot(amkl_current_G1, features = c("ADAMTS6"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ADAMTS6"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ADAMTS13"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_NT_res_G1, features = c("ADAMTS13"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab



###

###
# SCENIC:
###
library(SingleCellExperiment)
library(RcisTarget)
library(SCENIC)
install.packages("remotes")
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.17")
# source("http://bioconductor.org/biocLite.R")
BiocManager::install(c("RcisTarget.hg19.motifDatabases.20k"))
library(RcisTarget.hg19.motifDatabases.20k)
remotes::install_github("BaderLab/scClustViz")
library(scClustViz)
install.packages("feather")
library(feather)


org <- "hgnc" # Human
data(defaultDbNames)
defaultDbNames[["hgnc"]]["500bp"] <- "hg19-500bp-upstream-7species.mc9nr.genes_vs_motifs.rankings.feather"
defaultDbNames[["hgnc"]]["10kb"] <- "hg19-tss-centered-10kb-7species.mc9nr.genes_vs_motifs.rankings.feather"
scenicOptions <- initializeScenic(org="hgnc", datasetTitle="My dataset", 
                                  dbDir="cisTarget_databases", dbs=defaultDbNames[["hgnc"]], nCores=4)
cellInfo <- data.frame(seuratCluster=Idents(amkl_current_test))
exprMat <- getExpr(amkl_current_test, "RNA", "counts")
###

dbFiles <- c("https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-500bp-upstream-7species.mc9nr.genes_vs_motifs.rankings.feather",
             "https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/hg19-tss-centered-10kb-7species.mc9nr.genes_vs_motifs.rankings.feather")
dir.create("cisTarget_databases"); setwd("cisTarget_databases")
for(featherURL in dbFiles)
{
  download.file(featherURL, destfile=basename(featherURL)) # saved in current dir
}
setwd('..')


org <- "hgnc" # or hgnc
dbDir <- "cisTarget_databases" # RcisTarget databases location
myDatasetTitle <- "SCENIC try" # choose a name for your analysis
data(defaultDbNames)
dbs <- defaultDbNames[[org]]
scenicOptions <- initializeScenic(org=org, dbDir=dbDir, dbs=dbs, datasetTitle=myDatasetTitle, nCores=4, dbIndexCol='features')
scenicOptions <- initializeScenic(org=org, dbDir=dbDir, nCores=10)

motifAnnotations_hgnc <- motifAnnotations
dim(exprMat)

###
# SeuratExtend:
###
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("huayc09/SeuratExtend")
library(SeuratExtend)
library(GO.db)
library(AnnotationDbi)

options(spe = "human")
result <- SearchDatabase(c("metabolic"))
names(result)
result <- SearchDatabase(c("fatty"))
names(result)
glimpse(head(result, 5))


amkl_NT_DTP_G1_ERG_H_LSC <- GeneSetAnalysisGO(amkl_NT_DTP_G1_ERG_H_LSC, parent = "metabolic_process", n.min = 5)
amkl_NT_DTP_G1 <- GeneSetAnalysisGO(amkl_NT_DTP_G1, parent = "metabolic_process", n.min = 5)
test2 <- amkl_NT_DTP_G1@misc[["AUCell"]][["GO"]][["metabolic_process"]]
test2 <- RenameGO(test2)
heat_matrix2 <- CalcStats(test2, f = amkl_NT_DTP_G1$seurat_clusters)
heat_matrix_filterd2 <- heat_matrix2[, c("1", "0")]
colnames(heat_matrix_filterd2) <- c("ELF-153 ERG high LSC", "ELF-153 ERG low LSC")
Heatmap(heat_matrix_filterd2, lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1))
# And for Molecular Function in GO:
amkl_NT_DTP_G1 <- GeneSetAnalysisGO(amkl_NT_DTP_G1, n.min = 5, root = "MF")
test_MF <- amkl_NT_DTP_G1@misc[["AUCell"]][["GO"]][["MF"]]
test_MF <- RenameGO(test_MF)
heat_matrix_MF <- CalcStats(test_MF, f = amkl_NT_DTP_G1$seurat_clusters)
heat_matrix_filterd_MF <- heat_matrix_MF[, c("1", "0")]
colnames(heat_matrix_filterd_MF) <- c("ELF-153 ERG high LSC", "ELF-153 ERG low LSC")
Heatmap(heat_matrix_filterd_MF, lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1))
# And for Biological Process in GO:
amkl_NT_DTP_G1 <- GeneSetAnalysisGO(amkl_NT_DTP_G1, n.min = 5, root = "BP")
test_BP <- amkl_NT_DTP_G1@misc[["AUCell"]][["GO"]][["BP"]]
test_BP <- RenameGO(test_BP)
heat_matrix_BP <- CalcStats(test_BP, f = amkl_NT_DTP_G1$seurat_clusters)
heat_matrix_filterd_BP <- heat_matrix_BP[, c("1", "0")]
colnames(heat_matrix_filterd_BP) <- c("ELF-153 ERG high LSC", "ELF-153 ERG low LSC")
Heatmap(heat_matrix_filterd_BP, lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1))

amkl_NT_res_G1_ERG_H_LSC <- GeneSetAnalysisGO(amkl_NT_res_G1_ERG_H_LSC, parent = "metabolic_process", n.min = 5)
amkl_NT_res_G1 <- GeneSetAnalysisGO(amkl_NT_res_G1, parent = "metabolic_process", n.min = 5)
test2 <- amkl_NT_res_G1@misc[["AUCell"]][["GO"]][["metabolic_process"]]
test2 <- RenameGO(test2)
heat_matrix2 <- CalcStats(test2, f = amkl_NT_res_G1$seurat_clusters)
heat_matrix_filterd2 <- heat_matrix2[, c("0", "1")]
colnames(heat_matrix_filterd2) <- c("ELF_d70 ERG high LSC", "ELF-153 ERG high LSC")
Heatmap(heat_matrix_filterd2, lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1))

# parent = "GO:0006338",
# only.end.terms = TRUE,

heat_matrix_filterd2_extended <- heat_matrix_filterd2
heat_matrix_filterd2_extended$gene_set <- rownames(heat_matrix_filterd2_extended)
heat_matrix_filterd_MF$gene_set <- rownames(heat_matrix_filterd_MF)
heat_matrix_filterd_BP$gene_set <- rownames(heat_matrix_filterd_BP)
write_csv(heat_matrix_filterd2_extended, "D:\\user\\Documents\\Files4Analyses\\Metabolism_GSEA_d70_vs_parental_ERG_H_LSC.csv")
write_csv(heat_matrix_filterd2_extended, "D:\\user\\Documents\\Files4Analyses\\Metabolism_GSEA_DTP_vs_others.csv")
# Generate GSEA for lipid metabolism from GO:
heat_matrix_fatty <- heat_matrix_filterd2_extended %>% 
  filter(grepl("(fatty|lipo|lipid|glycerid)", gene_set))
heat_matrix_fatty$difference <- heat_matrix_fatty[,1] - heat_matrix_fatty[,2]
heat_matrix_fatty <- heat_matrix_fatty[order(-heat_matrix_fatty$difference), ]
write_csv(heat_matrix_fatty, "D:\\user\\Documents\\Files4Analyses\\Fat_Metabolism_GSEA_DTP_vs_others.csv")
write_csv(heat_matrix_fatty, "D:\\user\\Documents\\Files4Analyses\\Fat_Metabolism_GSEA_d70_vs_parental_ERG_H_LSC.csv")
write_csv(heat_matrix_fatty, "D:\\user\\Documents\\Files4Analyses\\Fat_Metabolism_extended_GSEA_d70_vs_parental_ERG_H_LSC.csv")
Heatmap(heat_matrix_fatty[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Fat Metabolism",
       subtitle = "ELF_d70 vs. Parental ERG-High LSCs")
# Generate GSEA for amino acid metabolism from GO:
heat_matrix_amino <- heat_matrix_filterd2_extended %>% 
  filter(grepl("(amino)", gene_set))
heat_matrix_amino$difference <- heat_matrix_amino[,1] - heat_matrix_amino[,2]
heat_matrix_amino <- heat_matrix_amino[order(-heat_matrix_amino$difference), ]
write_csv(heat_matrix_amino, "D:\\user\\Documents\\Files4Analyses\\Amino_Acid_Metabolism_GSEA_d70_vs_parental_ERG_H_LSC.csv")
Heatmap(heat_matrix_amino[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Amino Acid Metabolism",
       subtitle = "ELF_d70 vs. Parental ERG-High LSCs")
# Generate GSEA for molecular functions from GO:
heat_matrix_JQ1_1 <- heat_matrix_filterd_MF %>% 
  filter(grepl("(enhancer|promoter|histone)", gene_set))
heat_matrix_JQ1_1$difference <- heat_matrix_JQ1_1[,1] - heat_matrix_JQ1_1[,2]
heat_matrix_JQ1_1 <- heat_matrix_JQ1_1[order(-heat_matrix_JQ1_1$difference), ]
write_csv(heat_matrix_JQ1_1, "D:\\user\\Documents\\Files4Analyses\\BRD4_related_GSEA_ERG_H_vs_ERG_L_LSC.csv")
Heatmap(heat_matrix_JQ1_1[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Transcription in general 1",
       subtitle = "ELF-153 ERG-High vs. ERG-Low LSCs")
# Generate GSEA for migration / invasion related processes from GO:
heat_matrix_migrate <- heat_matrix_filterd_BP %>% 
  filter(grepl("(GO:0097241|GO:0071838|GO:0061028|GO:0002685|GO:0050901|GO:0050900|
               GO:0035701|GO:0060968|GO:0007160|GO:0007229|GO:0022617|GO:0030574|
               GO:0007160|GO:0001837|GO:0030335|GO:0030336)", gene_set))
heat_matrix_migrate$difference <- heat_matrix_migrate[,1] - heat_matrix_migrate[,2]
heat_matrix_migrate <- heat_matrix_migrate[order(-heat_matrix_migrate$difference), ]
write_csv(heat_matrix_migrate, "D:\\user\\Documents\\Files4Analyses\\MigrationInvasion_related_GSEA_ERG_H_vs_ERG_L_LSC.csv")
Heatmap(heat_matrix_migrate[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Migration / Invasion of Hematopoietic Cells",
       subtitle = "ELF-153 ERG-High vs. ERG-Low LSCs")
# Trying waterfall plot (not yet working):
WaterfallPlot(heat_matrix_migrate,
              f = amkl_NT_DTP_G1$seurat_clusters,
              ident.1 = "ELF-153 ERG high LSC", 
              ident.2 = "ELF-153 ERG low LSC")
heat_matrix_migrate %>%
  mutate(gene_set = forcats::fct_reorder(gene_set, difference)) %>%
  ggplot(aes(x = gene_set, y = difference, fill = difference)) +
  geom_col() +
  coord_flip() +
  labs(title = "Gene Set Enrichment - Migration / Invasion of Hematopoietic Cells",
       subtitle = "Net Difference ELF-153 ERG-High and ERG-Low LSCs",
       y = "Net difference in zscore (ERG-High - ERG-Low)") +
  scale_fill_gradient2(
    low = "#000066",   # Color for negative values
    mid = "#f7f7f7",   # Color for zero/midpoint
    high = "#990000",  # Color for positive values
    midpoint = 0       # Center the color scale at zero
  ) + scale_fill_distiller(palette = "RdBu", limits = c(-2, 2))

##

###
# Trying out some new methods to filter GO terms:
###

# 1. Define your vector of multiple parent GO terms
parent_terms_BET <- c("GO:0006338", "GO:0045944", "GO:0006357", "GO:0003713",
                      "GO:0140297", "GO:0001228") # Chromatin remodeling & Chromatin modification , "GO:0016568"
parent_terms_ROCK <- c("GO:0005856", "GO:0043062", "GO:0007264", "GO:0007015",
                       "GO:0050839", "GO:0040012")
parent_terms_AURK <- c("GO:0000278", "GO:0000075", "GO:0000775", "GO:0051301", "GO:0000070",
                       "GO:0005819", "GO:0000278")

# Initialize an empty vector to store child terms
parent_terms <- parent_terms_BET
parent_terms <- parent_terms_ROCK
parent_terms <- parent_terms_AURK
current_title <- "Gene Set Enrichment - BET related end terms"
current_title <- "Gene Set Enrichment - ROCK related end terms"
current_title <- "Gene Set Enrichment - AURK related end terms"

combined_child_terms <- c()
# 2. Use FilterGOTerms directly by leveraging the package's internal GO structures
for (p_term in parent_terms) {
  # FilterGOTerms can process a parent ID directly when checking the ontology tree
  specific_child_terms <- FilterGOTerms(
    parent = p_term, 
    only.end.terms = TRUE,
    spe = "human"
  )
  
  # Accumulate the resulting specific leaf-node GO IDs
  combined_child_terms <- c(combined_child_terms, specific_child_terms)
}
# 3. Strip out any redundant overlap across parent groups
combined_child_terms <- unique(combined_child_terms)

# paste(combined_child_terms, collapse = "|")
heat_matrix_filterd_BP_MF <- unique(rbind(heat_matrix_filterd_BP, heat_matrix_filterd_MF))

heat_matrix_test <- heat_matrix_filterd_BP_MF %>% 
  filter(grepl(paste(combined_child_terms, collapse = "|"), gene_set))
heat_matrix_test$difference <- heat_matrix_test[,1] - heat_matrix_test[,2]
heat_matrix_test <- heat_matrix_test[order(-heat_matrix_test$difference), ]
Heatmap(heat_matrix_test[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5)) +
  labs(title = current_title,
       subtitle = "ELF-153 ERG-High vs. ERG-Low LSCs")

# Trying waterfall plot (not yet working):
WaterfallPlot(heat_matrix_test,
              f = amkl_NT_DTP_G1$seurat_clusters,
              ident.1 = "ELF-153 ERG high LSC", 
              ident.2 = "ELF-153 ERG low LSC")
heat_matrix_test %>%
  mutate(gene_set = forcats::fct_reorder(gene_set, difference)) %>%
  ggplot(aes(x = gene_set, y = difference, fill = difference)) +
  geom_col() +
  coord_flip() +
  labs(title = current_title,
       subtitle = "Net Difference ELF-153 ERG-High and ERG-Low LSCs",
       y = "Net difference in zscore (ERG-High - ERG-Low)") +
  scale_fill_gradient2(
    low = "#000066",   # Color for negative values
    mid = "#f7f7f7",   # Color for zero/midpoint
    high = "#990000",  # Color for positive values
    midpoint = 0       # Center the color scale at zero
  ) + scale_fill_distiller(palette = "RdBu", limits = c(-2, 2)) +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))


# 4. Save the results to a csv (Note - make sure to run the right row):
write_csv(heat_matrix_test, "D:\\user\\Documents\\Files4Analyses\\BET_related_GSEA_ERG_H_vs_ERG_L_LSC.csv")
write_csv(heat_matrix_test, "D:\\user\\Documents\\Files4Analyses\\ROCK_related_GSEA_ERG_H_vs_ERG_L_LSC.csv")
write_csv(heat_matrix_test, "D:\\user\\Documents\\Files4Analyses\\AURK_related_GSEA_ERG_H_vs_ERG_L_LSC.csv")


###

amkl_NT_res_G1 <- GeneSetAnalysis(amkl_NT_res_G1, genesets = hall50$human)
amkl_NT_DTP_G1 <- GeneSetAnalysis(amkl_NT_DTP_G1, genesets = hall50$human)

matr <- amkl_NT_res_G1@misc$AUCell$genesets
heat_matrix <- CalcStats(matr, f = amkl_NT_res_G1$seurat_clusters)
heat_matrix_filterd <- heat_matrix[, c("0", "1")]
colnames(heat_matrix_filterd) <- c("ELF_d70 ERG high LSC", "ELF-153 ERG high LSC")
heat_matrix_filterd$difference <- heat_matrix_filterd[,1] - heat_matrix_filterd[,2]
heat_matrix_filterd <- heat_matrix_filterd[order(-heat_matrix_filterd$difference), ]
Heatmap(heat_matrix_filterd[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Hallmarks",
       subtitle = "ELF_d70 vs. Parental ERG-High LSCs")

matr <- amkl_NT_res_G1@misc$AUCell$genesets
heat_matrix <- CalcStats(matr, f = amkl_NT_res_G1$seurat_clusters)
heat_matrix_filterd <- heat_matrix[, c("0", "4")]
colnames(heat_matrix_filterd) <- c("ELF_d70 ERG high LSC", "ELF_d70 ERG low LSC")
heat_matrix_filterd$difference <- heat_matrix_filterd[,1] - heat_matrix_filterd[,2]
heat_matrix_filterd <- heat_matrix_filterd[order(-heat_matrix_filterd$difference), ]
Heatmap(heat_matrix_filterd[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Hallmarks",
       subtitle = "ELF_d70 ERG-High LSCs vs. ELF_d70 ERG-Low LSCs")

matr <- amkl_NT_DTP_G1@misc$AUCell$genesets
heat_matrix <- CalcStats(matr, f = amkl_NT_DTP_G1$seurat_clusters)
heat_matrix_filterd <- heat_matrix[, c("1", "0")]
colnames(heat_matrix_filterd) <- c("ELF_d70 ERG high LSC", "ELF-153 ERG low LSC")
heat_matrix_filterd$difference <- heat_matrix_filterd[,1] - heat_matrix_filterd[,2]
heat_matrix_filterd <- heat_matrix_filterd[order(-heat_matrix_filterd$difference), ]
Heatmap(heat_matrix_filterd[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 1)) +
  labs(title = "Gene Set Enrichment - Hallmarks",
       subtitle = "ERG-High vs. ERG-Low ELF-153 LSCs")

######################
# TODO: Extract leading edge genes in the gene sets highlighted by Michael
# TODO: Think of a smart way to make the following code more easily adaptable
#       to handle lists of gene sets without code duplication, to get what I need.
# Supposedly something like:

###
# This function returns a list of gene symbols using gene ontology and SeuratExtend.
# Given a gene-set name or a GO id, it returns the genes the input refers to.
# This is best used for easy downstream calculations, such as finding leading edges.
###
get_list_of_genes <- function(argument1) {
  if(startsWith(argument1, "HALLMARK")){
    return(hall50$human[[argument1]])
  }
  else if(startsWith(argument1, "GO:")){
    # TODO: Expand this to support GO id, GO name AND a combination of both:
    return(GO_Data$human$GO2Gene[[argument1]])
  }
  return(list())
}

sets_list <- c('HALLMARK_HEDGEHOG_SIGNALING',
               'HALLMARK_KRAS_SIGNALING_DN',
               'HALLMARK_UV_RESPONSE_DN',
               'HALLMARK_MITOTIC_SPINDLE',
               'HALLMARK_WNT_BETA_CATENIN_SIGNALING',
               'GO:0160009',
               'GO:1990841',
               'GO:0004407',
               'GO:0141003',
               'GO:0061628',
               'GO:0017136',
               'GO:1990226',
               'GO:0035035',
               'GO:0034647',
               'GO:0141058')
col_names <- c("GeneSet", "gene", "z_score")
leading_edges <- data.frame(matrix(nrow = 0, ncol = length(col_names)))
colnames(leading_edges) <- col_names
for (gs in sets_list){
  target_genes <- get_list_of_genes(gs)
  # 2. Keep only the target genes that are present in your Seurat object
  genes_in_obj <- intersect(target_genes, rownames(amkl_NT_DTP_G1))
  
  # 3. Calculate z-scores for these specific genes across your clusters
  gene_stats <- CalcStats(
    amkl_NT_DTP_G1, 
    features = genes_in_obj, 
    method = "zscore", 
    group.by = "seurat_clusters"             # Change to "cluster" or your metadata column if needed
  )
  
  # Convert the stats matrix to a dataframe for filtering
  cluster_drivers <- as.data.frame(gene_stats) %>%
    mutate(Gene = rownames(gene_stats)) %>%
    # Sort descending by your specific cluster's z-score column
    arrange(desc('1')) # Replace with your exact cluster name/number
  
  # View the top 10 genes driving this pathway in your specific cluster
  head(cluster_drivers, n = 10)
  
  cluster_drivers_sorted <- cluster_drivers[order(-cluster_drivers$'1'), ]
  top_drivers <- head(cluster_drivers_sorted$Gene, n = 15)
  for  (geneI in top_drivers){leading_edges <- rbind(leading_edges, 
                                                    list(GeneSet=gs,
                                                         gene=geneI,
                                                         z_score=cluster_drivers[geneI, "1"]))}
}
file_name <- "Leading Edges DTP UP Enrichment"

markers1_extended <- markers1
markers1_extended$gene <- row.names(markers1)
markers1_extended <- markers1_extended %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1*50, pct.1/pct.2))

# leading_edges <- left_join(leading_edges,
#                            subset(as.data.frame(mostDiffMarkersmerged_G1) %>% 
#                                     filter(cluster == "1"),
#                                   select = c(gene, avg_log2FC, pct_ratio)),
#                            by = "gene")
leading_edges <- left_join(leading_edges,
                           subset(as.data.frame(markers1_extended),
                                  select = c(gene, avg_log2FC, pct_ratio)),
                           by = "gene")
write.csv(leading_edges, 
          paste0("D:\\user\\Documents\\scRNAseq Analyses\\Analyses Pairs\\NT_DTP_G1\\", 
                 file_name, ".csv"),
          row.names=FALSE)

FeaturePlot(amkl_current_G1, features = c("SHH"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.5, 1)) + 
  poster_theme_feature + poster_xlab


# 1. Fetch the exact gene list for your target pathway
target_genes <- SearchDatabase(
  item = "GO:0160009",          # Replace with your GO ID or pathway name
  type = "SetName",                  # Use "Name" if searching by text
  database = "GO",              # or "Reactome" / "Hallmark"
  spe = "human",            # Change to "Mouse" if applicable
  return = "genelist"
)

# 1. Fetch the exact gene list for your target pathway
target_genes <- SearchDatabase(
  item = "GO:0001234",          # Replace with your GO ID or pathway name
  type = "ID",                  # Use "Name" if searching by text
  database = "GO",              # or "Reactome" / "Hallmark"
  species = "Human",            # Change to "Mouse" if applicable
  return_format = "genelist"
)

# 2. Keep only the target genes that are present in your Seurat object
genes_in_obj <- intersect(target_genes, rownames(amkl_NT_DTP_G1))

# 3. Calculate z-scores for these specific genes across your clusters
gene_stats <- CalcStats(
  amkl_NT_DTP_G1, 
  features = genes_in_obj, 
  method = "zscore", 
  group.by = "seurat_clusters"             # Change to "cluster" or your metadata column if needed
)

# Convert the stats matrix to a dataframe for filtering
cluster_drivers <- as.data.frame(gene_stats) %>%
  mutate(Gene = rownames(gene_stats)) %>%
  # Sort descending by your specific cluster's z-score column
  arrange(desc('1')) # Replace with your exact cluster name/number

# View the top 10 genes driving this pathway in your specific cluster
head(cluster_drivers, n = 10)

cluster_drivers_sorted <- cluster_drivers[order(-cluster_drivers$'1'), ]
top_drivers <- head(cluster_drivers_sorted$Gene, n = 15)

# Generate an optimized SeuratExtend Heatmap
Heatmap(your_seurat_obj, features = top_drivers, group.by = "ident")
#
#
#
#
#
#
#

# names(SeuratExtendData::Genesets_data$human$GSEA)
curated_genesets <- SeuratExtendData::Genesets_data$human$GSEA$`all curated gene sets`
amkl_NT_DTP_G1 <- GeneSetAnalysis(amkl_NT_DTP_G1, genesets = curated_genesets)
matr <- amkl_NT_DTP_G1@misc$AUCell$genesets
heat_matrix <- CalcStats(matr, f = amkl_NT_DTP_G1$seurat_clusters)
heat_matrix_filterd_curated <- heat_matrix[, c("1", "0")]
colnames(heat_matrix_filterd_curated) <- c("ELF_d70 ERG high LSC", "ELF-153 ERG low LSC")
heat_matrix_filterd_curated$difference <- heat_matrix_filterd_curated[,1] - heat_matrix_filterd_curated[,2]
heat_matrix_filterd_curated$gene_set <- rownames(heat_matrix_filterd_curated)
heat_matrix_filterd_curated <- heat_matrix_filterd_curated[order(-heat_matrix_filterd_curated$difference), ]

write_csv(heat_matrix_filterd_curated, "D:\\user\\Documents\\Files4Analyses\\GSEA_curated_ERG_H_vs_ERG_L_LSC.csv")

# Filter this large matrix:
filter_inclusion_terms <- c("LEUKEMIA", "LEUKEMIC", "LSC", "HSC", "AML")
# "^(?=.*C)(?=.*D)"  # Include C AND D in regex
filter_exclusion_terms <- c("CHRONIC", "LYMPHOBLASTIC", "HAIRY", "T_CELL", "CLUSTER")
# filter_inclusion_terms <- c("LEUKEMIA", "LSC", "HSC", "AML")
# current_title <- "Gene Set Enrichment - LSC related gene sets - Expanded version"
current_title <- "Gene Set Enrichment - LSC related gene sets"
# # P53:
filter_inclusion_terms <- c("P53")
filter_exclusion_terms <- c("something that is not there")
current_title <- "Gene Set Enrichment - P53 related gene sets"
# # HEMATO:
filter_inclusion_terms <- c("HEMATO")
filter_exclusion_terms <- c("something that is not there")
current_title <- "Gene Set Enrichment - Hematopoiesis related gene sets"
# # ROCK / AURK:
filter_inclusion_terms <- c("ROCK", "AURK", "AURORA")
filter_exclusion_terms <- c("something that is not there")
current_title <- "Gene Set Enrichment - ROCK/AURK related gene sets"
# # HEMATO:
filter_inclusion_terms <- c("HEMATOPOIESIS_S", "HEMATOPOIETIC_S", "LEUKEMIC",
                            "HSC_", "LSC", "HEMATOPOESIS_S")
filter_exclusion_terms <- c("LIANG")
current_title <- "Gene Set Enrichment - Hematopoiesis and HSC/LSC related gene sets"


heat_matrix_LSC <- heat_matrix_filterd_curated %>% 
  filter(grepl(paste(filter_inclusion_terms, collapse = "|"), gene_set)) %>%
  filter(!grepl(paste(filter_exclusion_terms, collapse = "|"), gene_set))

Heatmap(heat_matrix_LSC[, 1:2], lab_fill = "zscore") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5)) +
  labs(title = current_title,
       subtitle = "ELF-153 ERG-High vs. ERG-Low LSCs")

amkl_NT_DTP_G1_GS <- amkl_NT_DTP_G1
amkl_NT_DTP_G1_GS$IVANOVA_HEMATOPOIESIS_STEM_CELL_LONG_TERM <- matr["IVANOVA_HEMATOPOIESIS_STEM_CELL_LONG_TERM", ]
amkl_NT_DTP_G1_GS$BAKER_HEMATOPOESIS_STAT1_TARGETS <- matr["BAKER_HEMATOPOESIS_STAT1_TARGETS", ]
amkl_NT_DTP_G1_GS$GAL_LEUKEMIC_STEM_CELL_UP <- matr["GAL_LEUKEMIC_STEM_CELL_UP", ]
amkl_NT_DTP_G1_GS$EPPERT_LSC_R <- matr["EPPERT_LSC_R", ]
amkl_NT_DTP_G1_GS$GENTLES_LEUKEMIC_STEM_CELL_UP <- matr["GENTLES_LEUKEMIC_STEM_CELL_UP", ]

FeaturePlot(amkl_NT_DTP_G1_GS, features = c("GENTLES_LEUKEMIC_STEM_CELL_UP"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab



###
# AUCell:
###
library(GSEABase)
library(AUCell)
library(viper)
library(irGSEA)
packageVersion("viper")


# By tutorial (show tutorial - first code line here):
?AUCell_calcAUC
cells_rankings <- AUCell_buildRankings(exprMat)
fewGenes <- sample(rownames(exprMat), 10)
otherGenes <- sample(rownames(exprMat), 5)

geneSets <- list(geneSet1=fewGenes,
                 geneSet2=otherGenes)
geneSets

cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=5, nCores=1)

geneSetOne <- GeneSet(fewGenes, setName="geneSetOne")
geneSetOne

cells_rankings <- AUCell_buildRankings(exprMat, plotStats=TRUE)
cells_rankings

# TODO: Look into weighted gene sets! the sets here are merely lists of gene names.
# Maybe go around this by generating metadata feature claculated by summation of weighted gene set such as LSC17?
markers <- list()
markers$LSC17 <- c("DNMT3B",
                   "ZBTB46-",
                   "NYNRIN",
                   "ARHGAP22-",
                   "LAPTM4B",
                   "MMRN1",
                   "DPYSL3",
                   "FAM30A",
                   "CDK6-",
                   "CPXM1-",
                   "SOCS2",
                   "SMIM24-",
                   "EMP1",
                   "BEX3",
                   "CD34",
                   "AKR1C3-",
                   "ADGRG1")
markers$INFQUIE <- c("POLQ",
                     "ZNF367",
                     "HELLS",
                     "BRIP1",
                     "MIR924HG",
                     "SYNDIG1",
                     "ADARB2",
                     "CLNK",
                     "UST",
                     "AKAP10",
                     "CD109",
                     "DNAJB1",
                     "RFC1",
                     "RFC3",
                     "HLF",
                     "ERG",
                     "RUNX1",
                     "HOXA3",
                     "KLF5",
                     "CA3",
                     "DLG2",
                     "AL450384.2",
                     "DISC1FP1",
                     # "PDK3",
                     # "DDIT4",
                     # "HSPH1",
                     "ADM",
                     "TNFAIP3",
                     # "BHLHE40",
                     "ESYT2",
                     "HIST1H1B",
                     "HIST1H1E",
                     "CYBA-",
                     "CD84-",
                     "HLA-DRB1-",
                     "GATA1-",
                     "TNFAIP8-",
                     "PLEK-",
                     "PPBP-",
                     "SLC9A9-",
                     "HBD-",
                     "LTBP1-")
markers$INFQUIENARROW <- c("POLQ",
                           "ZNF367",
                           "HELLS",
                           "BRIP1",
                           "MIR924HG",
                           "SYNDIG1",
                           "ADARB2",
                           "CLNK",
                           "UST",
                           # "AKAP10",
                           # "CD109",
                           # "DNAJB1",
                           # "RFC1",
                           # "RFC3",
                           # "HLF",
                           # "ERG",
                           # "RUNX1",
                           # "HOXA3",
                           # "KLF5",
                           # "CA3",
                           # "DLG2",
                           # "AL450384.2",
                           # "DISC1FP1",
                           # # "PDK3",
                           # # "DDIT4",
                           # # "HSPH1",
                           # "ADM",
                           # "TNFAIP3",
                           # # "BHLHE40",
                           # "ESYT2",
                           "HIST1H1B",
                           "HIST1H1E",
                           "CYBA-",
                           "CD84-",
                           "HLA-DRB1-",
                           "GATA1-",
                           "TNFAIP8-",
                           "PLEK-",
                           "PPBP-",
                           "SLC9A9-",
                           "HBD-",
                           "LTBP1-")
markers$MARKERS0 <- c("FLT3", "SYNDIG1", "CLIC1-")
marker_weights <- list()
marker_weights$LSC17 <- c(0.0874,
                          -0.0347,
                          0.00865,
                          -0.0138,
                          0.00582,
                          0.0258,
                          0.0284,
                          0.0196,
                          -0.0704,
                          -0.0258,
                          0.0271,
                          -0.0226,
                          0.0146,
                          0.0465,
                          0.0338,
                          -0.0402,
                          0.0501)
markers <- list()
markers$EPPERT_CE_HSC_LSC <- c("ABCB1","ADGRG6","ALCAM","BAALC","BCL11A","CACNB2","CRHBP","DAPK1","DRAM1","ELK3","ERG","FAM30A","FLT3","FRMD4B","GUCY1A1","HLA-DRB4","HLF","HOXA5","HOXB2","HOXB3","HTR1F","INPP4B","KAT6A","MECOM","MEIS1","MYO5C","PLSCR4","PPP1R16B","PRKCH","RBPMS","RNF125","SLC25A36","SMARCA1","SOCS2","SPINK2","SPTBN1","TCEAL9","TFPI","TMEM38B","YES1","ZNF165")
markers$EPPERT_HSC_R <- c("ABCB1","ABTB3","ADGRG6","ALCAM","ANK3","ASXL1","ATP8B4","BAALC","BCL11A","BEX1","C2orf69","CACNB2","CALN1","CD109","CFH","COL5A1","CRHBP","CRIM1","CYLD","DACH1","DAPK1","DDX5","DLK1","DNAJB9","DRAM1","DST","DUSP6","EIF5","ELK3","ENSG00000275616","EPC1","ERG","FAM106A","FAM169A","FAM30A","FAM3C","FGD5","FLT3","FNBP1","FOXO1","FRMD4B","GCNT2","GNL1","GUCY1A1","H2AC18","H2BC10","H2BC5","H2BC6","H2BC8","HES1","HLA-DRB4","HLF","HOPX","HOXA5","HOXB2","HOXB3","HSP90B1","HTR1F","INPP4B","INSIG1","IPO11","ITSN2","JUN","KAT6A","KBTBD8","KDM2A","KLF4","KMT2A","KSR1","LONP2","LPP","MAFK","MCTP1","MECOM","MEIS1","MLLT3","MREG","MSI2","MSMO1","MYO5C","NPR3","OGT","OSER1","PAM","PAN3-AS1","PCNX1","PDE10A","PLSCR4","PNISR","PNP","PPP1R16B","PRKCH","PROM1","PTK2","RBM7","RBPMS","RCSD1","RGCC","RIMKLB","RLIM","RNF125","RPL31","RPS20P22","RSL1D1","RUNX2","SEL1L3","SLC17A9","SLC25A36","SMARCA1","SMARCA2","SOCS2","SPINK2","SPTBN1","ST3GAL6","TCEAL9","TCF12","TFPI","TMEM107","TMEM200A","TMEM38B","TPT1","WDR91","YES1","ZBTB4","ZDHHC21","ZEB1","ZNF165")
markers$EPPERT_LSC_R <- c("ABCG1","ADGRG1","ARFGEF1","ARL3","ARPP19","ATP1B1","ATXN7L3B","C2CD2","CDIP1","CDK12","CLN5","CSDE1","EEF1AKMT3","EIF2S3","FRMD4B","IQGAP2","KLF3-AS1","LRRC61","LRRC8B","MAP3K7","NAB1","NF1","NIPAL2","PAQR6","PLCH1","PNPLA4","PPIG","PPP1R10","PTCD2","RABGAP1","RBPMS","SETDB1","SLC9A7","SNHG20","TGIF2","TRAF3IP2","UBR5","VGLL4","ZBTB39","ZFP30","ZNF304","ZNF500")
markers$YAGUE_PRETUMOR_DRUG_RESISTANCE_UP <- c("ABCB1","FENDRR","HSD17B2","MAN1C1","PHLDA1","SALL1","SLC16A14","TBC1D8")
markers$XIE_LT_HSC_S1PR3_OE_UP <- c("A2M","ABCB4","AKAP12","AREG","ARHGAP6","CA2","CD36","CD38","CPA3","CST7","CTTN","ETV4","GAD1","IL1RAP","LEF1","LPAR5","MICAL2","NID1","NR4A2","NTRK1","PCDH9","PDE4A","RGCC","STRIP2","TBC1D4","TGM2","TMEM121B","VCAN","ZFP36L1")
markers$GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP <- c("ALDH1A1","ALOX5","AREG","CCL19","CREM","CRHBP","CXCL1","CXCL10","CXCL11","CXCL13","CXCL2","CXCL3","CXCL6","CYTIP","DDX17","DST","EBI3","EMP1","EVI2A","FNBP1","FTH1","FXR1","GABPB1-IT1","GBP2","GLIPR1","GUCY1A1","H1-0","H2AC18","H2AC6","H2BC21","HLX","IL18R1","IL1B","INHBA","KYNU","MAFF","MIR22HG","MLLT3","MPZL2","NEAT1","NFAT5","NIBAN1","NR4A2","NRIP1","OPTN","PCDH9","PMCH","PPFIBP1","PTGS2","PTPRC","RBPMS","SOD2","SPTBN1","STAT4","SVIL","TCF7L2","TFPI","TGFB1I1","TM4SF1","TNFSF10","TNFSF4","TPBG","TSPAN31","VNN1")
markers$GENTLES_LEUKEMIC_STEM_CELL_UP <- c("ABCC2","BIRC3","CD34","EBF3","EFCC1","EVI2A","FBXO21","FCMR","GIMAP2","GIMAP6","GIMAP7","GSAP","GUCY1A1","HECA","HLF","HOPX","ICAM1","LGALSL","LTB","MEF2C","MMRN1","PCDHGA10","RBPMS","SETBP1","SH3BP5","SLC37A3","SLC38A1","TMEM200A","VNN1")

markers$LSC <- c("DNMT3B",
                   "ZBTB46",
                   "NYNRIN")
markers$LSCSLIM <- c("HLF", "ERG", "ADARB2", "SYNDIG1", "CLNK", "BRIP1", 
                     "HSPA5", "MTRNR2L12", "MMRN1")
markers$LSCSLIM <- c("HLF", "ERG", "ADARB2", "SYNDIG1", "CLNK", "BRIP1")
# 3, 1, 1, 1, 1, 2
marker_weights <- list()
marker_weights$EPPERT_CE_HSC_LSC <- list()
marker_weights$EPPERT_HSC_R <- list()
marker_weights$EPPERT_LSC_R <- list()
marker_weights$YAGUE_PRETUMOR_DRUG_RESISTANCE_UP <- list()
marker_weights$XIE_LT_HSC_S1PR3_OE_UP <- list()
marker_weights$GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP <- list()
marker_weights$GENTLES_LEUKEMIC_STEM_CELL_UP <- list()

marker_weights$LSC <- list(DNMT3B = 0.0874,
                           ZBTB46 = -0.0347,
                           NYNRIN = 0.00865)
amkl_current_temp <- irGSEA.score(object = amkl_current_test, assay = "RNA", slot = "data",
                          seeds = 123, ncores = 1,
                          min.cells = 3, min.feature = 0,
                          custom = T, geneset = markers, 
                          geneset.weight = marker_weights, 
                          method = c("AUCell", "wsum", "wmean", "mdt", "viper"),
                          kcdf = 'Gaussian')
amkl_current_temp <- irGSEA.score(object = amkl_current_test, assay = "RNA", slot = "data",
                          seeds = 123, ncores = 1,
                          min.cells = 3, min.feature = 0,
                          custom = T, geneset = markers, 
                          geneset.weight = marker_weights, 
                          method = c("AUCell"),
                          kcdf = 'Gaussian')
# Find me AUCell:
gmtFile <- paste(file.path(system.file('examples', package='AUCell')), "geneSignatures.gmt", sep="/")
geneSets <- getGmt(gmtFile)
amkl_current_temp <- irGSEA.score(object = amkl_current_G1, assay = "RNA", 
                             slot = "data", seeds = 123, ncores = 1,
                             min.cells = 3, min.feature = 0,
                             custom = F, geneset = NULL, msigdb = T, 
                             species = "Homo sapiens", category = "H",  
                             subcategory = NULL, geneid = "symbol",
                             method = c("AUCell"),
                             aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                             kcdf = 'Gaussian')
hallmark_gene_sets <- amkl_current_temp@assays[["AUCell"]]@counts@Dimnames[[1]]
scatterplot <- irGSEA.density.scatterplot(object = amkl_current_temp,
                                          method = "AUCell",
                                          show.geneset = "HALLMARK-NOTCH-SIGNALING",
                                          reduction = "umap")
scatterplot
halfvlnplot <- irGSEA.halfvlnplot(object = amkl_current_temp,
                                  method = "AUCell",
                                  show.geneset = "HALLMARK-TNFA-SIGNALING-VIA-NFKB")
halfvlnplot
# TODO:
# Add pathway analyses from https://omicverse.readthedocs.io/en/latest/Tutorials-single/t_aucell/

amkl_current_diMF5uM <- irGSEA.score(object = amkl_current_diMF5uM, assay = "RNA", 
                          slot = "data", seeds = 123, ncores = 1,
                          min.cells = 3, min.feature = 0,
                          custom = F, geneset = NULL, msigdb = T, 
                          species = "Homo sapiens", category = "H",  
                          subcategory = NULL, geneid = "symbol",
                          method = c("AUCell"),
                          aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                          kcdf = 'Gaussian')
scatterplot <- irGSEA.density.scatterplot(object = amkl_current,
                                          method = "AUCell",
                                          show.geneset = "HALLMARK-NOTCH-SIGNALING",
                                          reduction = "umap")
scatterplot

# Gene sets in G1:
amkl_current_G1 <- irGSEA.score(object = amkl_current_G1, assay = "RNA", 
                             slot = "data", seeds = 123, ncores = 1,
                             min.cells = 3, min.feature = 0,
                             custom = F, geneset = NULL, msigdb = T, 
                             species = "Homo sapiens", category = "H",  
                             subcategory = NULL, geneid = "symbol",
                             method = c("AUCell"),
                             aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                             kcdf = 'Gaussian')
scatterplot <- irGSEA.density.scatterplot(object = amkl_current_G1,
                                          method = "AUCell",
                                          show.geneset = "HALLMARK-DNA-REPAIR",
                                          reduction = "umap")
scatterplot
amkl_current_G1 <- irGSEA.score(object = amkl_current_G1, assay = "RNA", 
                        slot = "data", seeds = 123, ncores = 1,
                        min.cells = 3, min.feature = 0,
                        custom = T, geneset = markers, 
                        geneset.weight = marker_weights, 
                        method = c("AUCell"),
                        kcdf = 'Gaussian')
amkl_current_G1@assays[["AUCell"]]
mysets <- c("EPPERT-CE-HSC-LSC", "EPPERT-HSC-R", "EPPERT-LSC-R", "YAGUE-PRETUMOR-DRUG-RESISTANCE-UP",
            "XIE-LT-HSC-S1PR3-OE-UP", "GRAHAM-NORMAL-QUIESCENT-VS-NORMAL-DIVIDING-UP", 
            "GENTLES-LEUKEMIC-STEM-CELL-UP")
scatterplot <- irGSEA.density.scatterplot(object = amkl_current_G1,
                                          method = "AUCell",
                                          show.geneset = "EPPERT-CE-HSC-LSC",
                                          reduction = "umap")
scatterplot

blah <- plot_density(amkl_current_G1, "ERG")
ggplot(data=blah[["plot_env"]][["cell_embeddings"]])
bob <- list()
bob[[1]] <- blah
bob2 <- p1_merged_G1
p1_merged_G1 <- bob2
p1_merged_G1[[1]] <- blah
output$bob = renderPlot(blah)
bob()

result.dge <- irGSEA.integrate(object = amkl_current_G1,
                               method = c("AUCell"))
bar_plot <- irGSEA.barplot(object = result.dge,
                              method = c("AUCell"))
bar_plot

# To add gene set scores in metadata:
temp <- amkl_current_G1@assays[["AUCell"]]@scale.data
lsc_genesets <- t(temp)
# colnames(hallmarks) <- gsub('-', '_', colnames(hallmarks), fixed=TRUE)
colnames(lsc_genesets) <- gsub('-', '_', colnames(lsc_genesets), fixed=TRUE)
# hallmarks <- as.data.frame(hallmarks)
lsc_genesets <- as.data.frame(lsc_genesets)

for (i in 1:length(colnames(lsc_genesets))) {
  maxi <- max(lsc_genesets[i])
  mini <- min(lsc_genesets[i])
  lsc_genesets[i] <- lsc_genesets[i] / maxi
}

amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$GENTLES_LEUKEMIC_STEM_CELL_UP,
  col.name = 'GENTLES_LEUKEMIC_STEM_CELL_UP'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$EPPERT_CE_HSC_LSC,
  col.name = 'EPPERT_CE_HSC_LSC'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$EPPERT_HSC_R,
  col.name = 'EPPERT_HSC_R'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$EPPERT_LSC_R,
  col.name = 'EPPERT_LSC_R'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = hallmarks$HALLMARK_ESTROGEN_RESPONSE_EARLY,
  col.name = 'HALLMARK_ESTROGEN_RESPONSE_EARLY'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = hallmarks$HALLMARK_KRAS_SIGNALING_DN,
  col.name = 'HALLMARK_KRAS_SIGNALING_DN'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = hallmarks$HALLMARK_KRAS_SIGNALING_UP,
  col.name = 'HALLMARK_KRAS_SIGNALING_UP'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$HALLMARK_KRAS_SIGNALING_DN,
  col.name = 'HALLMARK_KRAS_SIGNALING_DN'
)
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = lsc_genesets$HALLMARK_HEDGEHOG_SIGNALING,
  col.name = 'HALLMARK_HEDGEHOG_SIGNALING'
)


FeaturePlot(amkl_current_G1, features = c("HALLMARK_HEDGEHOG_SIGNALING"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab

FeaturePlot(amkl_current_G1, features = c("HALLMARK_KRAS_SIGNALING_DN"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab

# With specific genes:
FeaturePlot(amkl_current_G1, features = c("VEGFA"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.6, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("CDK6"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current_G1, features = c("ETS2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab

# More LSC markers:
FeaturePlot(amkl_current_G1, features = c("HAVCR2"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab #TIM3
FeaturePlot(amkl_current_G1, features = c("CLEC12A"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, valuWFQDA21s\  as 2
                         +poster_theme_feature + poster_xlab # CLL-1210FeaturePlot(amkl_current_G1, features = c("IL3RA"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab # CD123
FeaturePlot(amkl_current, features = c("IL3RA"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("HLF"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab
FeaturePlot(amkl_current, features = c("CD109"), 
            reduction = "umap", pt.size = pointsize, order = TRUE) +
  scale_colour_gradientn(colours=feature_plot_grid, values = c(0, 0.7, 1)) + 
  poster_theme_feature + poster_xlab


FeaturePlot(amkl_current_G1, features = c("GENTLES_LEUKEMIC_STEM_CELL_UP"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("EPPERT_HSC_R"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("EPPERT_LSC_R"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("HALLMARK_ESTROGEN_RESPONSE_EARLY"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("HALLMARK_KRAS_SIGNALING_DN"), 
            reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("HALLMARK_KRAS_SIGNALING_UP"), 
            reduction = "umap", pt.size = 2)
RidgePlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"))
RidgePlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"), group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = c("HALLMARK_ESTROGEN_RESPONSE_EARLY"), add.noise = FALSE, split.by = "Treatment")
VlnPlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"), 
        add.noise = FALSE, split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
VlnPlot(amkl_current_G1, features = c("HALLMARK_ESTROGEN_RESPONSE_EARLY"), 
        add.noise = FALSE, split.by = "predicted.celltype.l2", group.by = "Treatment")
VlnPlot(amkl_current_G1, features = c("HALLMARK_ESTROGEN_RESPONSE_EARLY"), add.noise = FALSE, split.by = "predicted.celltype.l2")

DimPlot(amkl_current_G1, reduction = 'umap', label = TRUE, label.size = 1, repel = TRUE, 
        pt.size = 2)
cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = EPPERT_CE_HSC_LSC > 0.6))
cols_highlight = c("purple")
p_test_set <- DimPlot(amkl_current_G1, reduction = 'umap', 
                      cells.highlight= cells_to_highlight,
                      cols.highlight = cols_highlight, cols= "grey",
                      label = TRUE, label.size = 1, repel = TRUE, 
                      pt.size = 2, sizes.highlight = 2)
p_test_set


irGSEA.ridgeplot(object = amkl_current_G1,
               method = "AUCell",
               show.geneset = "MARKERS0")
VlnPlot(amkl_current_G1, features = c("LSCSLIM1"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (0.3uM)', 'diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("lightgreen", "tomato3", "blue4", "grey79"))
FeaturePlot(amkl_current_G1, features = c("LSCSLIM1"), pt.size = 2)

###
# testing new packages:
# GSEA visualizations
###
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")

library(clusterProfiler)
library(org.Hs.eg.db)
library(GOSemSim)
library(GO.db)
genes_temp <- c("ADAMTS6","IGHM","SAMD3","TMEM200A","AC104211.1","TCP11L2","TDRD7","AC073529.1","SPTLC3","EXT1","DLG2","SCARB2","AL390198.1","GAS2","LINC01117","AC018742.1","LINC00159","KCNMB4","AL161891.1","AC006299.1","RADX","TRBVB","AC114763.1","CFAP44","AKAP6","AC132803.1","C2","AL137009.1","AL096803.2","PRKN","OAS2","LIX1-AS1","LINC02641","AL133410.1","SLC49A4","LINC01762","AC245060.5","LRRC63","TSGA10","MID1","DOCK3","AC008415.1","DIRC3","NAALADL2","STARD9","AC093865.1","AC011287.1","LINC01515","BCL2L2-PABPN1","AC098617.1","UNC13B","TMEM9B-AS1","ZC4H2","C4orf47","BDNF-AS","AC012063.1","HIVEP2","AC107204.1","HIST1H1E","AL050309.1","CCDC102B","IRGM","RAB9B","TNNI3K","TSBP1-AS1","MGAM","AC079142.1","LINC02315","C11orf65","ADARB2","TANC2","AC069277.1","ATP1A1-AS1","AC100830.1","LINC00630","PMFBP1","ZNF471","AL136317.2","TMSB15B-AS1","AC078881.1","AC004943.2","YPEL1","AC017050.1","PNPLA7","LDB2","C8orf37-AS1","EXOC6B","ZNF117","C3orf35","AC040934.1","SNHG31","SYCP2L","AC098829.1","AC015813.1","AL139383.1","AC117386.2","AL365295.1","AKAP7","POT1-AS1","AC008269.1","AL353576.1","ERP27","AC005237.1","UFL1-AS1","CCDC146","CFAP47","KATNAL1","CA3","AC137770.1","PRIMPOL","AC093827.4","TAS2R4","PLS1","FSIP2-AS1","FBXO10","AL157392.3","CPLANE1","ACVR2B","C21orf62-AS1","CEP128","LINC02301","AC109927.1","EFCAB12","FAM13A-AS1","AC242426.2","MT-ND6","SMC5-AS1","TRIM26","GPC5","TMTC3","GMDS-DT","AC009315.1","AC109466.1","AL450384.2","AC021231.1","SPATA5","ANKAR","DDX60","AC005062.1","LINC02284","HCP5","LEKR1","UMAD1","AC092944.1","AC108718.1","LINC01422","CYP1B1-AS1","AC053527.2","AC021851.1","RESF1","AC246817.2","RMDN2-AS1","AL590652.1","RORA-AS1","AC093849.4","SIPA1L1","ZNF91","MAP4K3-DT","AL359649.1","BRCA2","CASTOR3","AC098588.3","COX10-AS1","BAALC-AS1","DMXL2","AF117829.1","SLC4A7","GREB1","IL12RB2","PXDNL","AC008543.1","AC007038.1","LINC01798","AC016831.7","CASK","CIT","AL645568.1","DYNC2H1","LINC02245","GPRIN3","AGAP1","CKMT2-AS1","ZNF519","PTPN13","TUSC8","AL354696.2","KIAA0087","MTMR1","UNC79","GLCCI1","XRCC2","AC107223.1","CMTM4","AL356124.1","LINC02340","CDRT4","AC021851.2","AL024495.1","TMEM117","Z83843.1","ZNF730","DZIP3","AC009318.1","DDX58","RBM44","APOLD1","MYOM1","BICD1","ZRANB2-AS2","ZFP30","BBS9","TBCK","TLR1","AF127936.2","CEMIP","HOXA3","NBEA","ADGRA3","ARNTL2-AS1","ANKRD36","N4BP2","CYP4A22-AS1","ODF2L","LY75","AC022784.1","SOBP","PRR5L","LINC01215","CU638689.4","LINC01376","AC104389.5","AL390860.1","MRPS30-DT","ZBTB21","MIR181A1HG","ENOX2","LRRC1","ZNF782","AL590705.1","CMTM1","SATB1-AS1","NHSL1","RFC3","KAT2B","ST8SIA4","MEF2C-AS1","BCL2","AC023282.1","TMTC2","LINC00354","MCPH1-AS1","UBE3D","RFX3-AS1","RPL34-AS1","WARS2-AS1","MARCH8","STX18-AS1","AL162493.1","SACS","LINC01505","EFCAB13","HOXA6","DLGAP4-AS1","AC090825.1","LINC00355","FAAH2","FIRRE","LIPE-AS1","RFTN1","TASP1","AK9","KIAA1328","ITPR2","NR3C2","LINC00342","COG6","SFMBT1","AC025159.1","INVS","RANBP17","DIAPH3","SCAPER","CENPP","AC008969.1","KAZN","DIS3L2","PRH1","RAD51B","RTTN","PRELID2","LINC01191","ZNF248","AC019205.1","MALT1","BTBD9","LINC01572","ANKRD44","MDGA2","FBXL17","CNTLN","CCDC30","C20orf203","MAML2","HIST1H1D","LINC01473","AP001347.1","MAPKBP1","VSIG10","EXOC4","RPAP2","ZNF718","FAM135A","APLF","AC048341.1","FSD1L","IFT88","TMEM182","AUTS2","DSE","DOP1A","ALMS1","TIAM2","QSER1","NIPAL2","FKTN","CCDC171","DNHD1","TTC21B","SPICE1","AC027097.2","KIF9-AS1","CRIM1","AC027682.4","GPR135","LINC01278","PLEKHA5","ANKMY1","PLCB1","AL035446.2","SNHG14","ALPK1","ZDHHC21","BCKDHB","CCDC7","AP000676.5","DISC1FP1","GEN1","USP49","PDSS2","EDA","SUMF1","ZNF804A","AC008957.1","AC060809.1","TXNIP","SIK2","DPYD","ZNF75D","EPM2A","DNAH14","CEP192","LPP","MMRN1","TTN-AS1","ZNF445","HCG17","ZNF235","MRTFB","BTRC","AC079447.1","RNF144A","WDPCP","GABPB1-AS1","AP002495.1","EHBP1","IMMP2L","ARSB","CCDC138","LINC01137","PAM","CEP83","ARHGAP25","RAPGEF4","TBC1D32","AHI1","FLT3","SATB2","BRIP1","C11orf80","TRAF5","ANKRD36B","CRPPA","UBA6-AS1","ZNF587B","ARMCX4","HIF1AN","ICE1","BCAS3","PPARA","AL021368.2","AC008568.1","SCGB2B2","ZNF462","PUDP","ADAM22","NIFK-AS1","AMZ1","TVP23C","FRMD4B","DDHD1","CTNND1","ENTPD1-AS1","ERG","HEATR5A","CDK6","MIA3","RALGAPA1","PBX3","ZNF37A","CD53","LINC02100","DNAJC13","C15orf41","ZNF407","MIR924HG","RYR2","LINC00476","SLC38A9","ZRANB3","AKAP11","MFHAS1","EXT2","IGF1R","KIAA0319L","UTRN","C2CD5","ZNF609","YLPM1","AC008014.1","WWOX","ARMCX5-GPRASP2","TARBP1","KCNIP1","HCG18","MSH2","AC026167.1","MTMR8","MAGI3","TCF7L2","LARS2","ABAT","BCL11A","ZNF175","LBR","NUBPL","PRPF40B","MIR29B2CHG","STAM2","RBM41","PARP4","METTL15","TBC1D31","MTERF1","SP110","CCDC14","RFX3","XPO7","PPP1R16B","MAPKAP1","HDAC8","CIITA","CHML","ERC1","TBC1D22A","ST6GAL1","DISC1","STT3B","AHCYL2","ATG10","ELP4","CDKAL1","MAPK14","RNF125","VAV3","LIPC","MED12L","SLC35F5","KIAA1109","CEP290","LCLAT1","RERE","RAD18","MYO9A","LNPEP","CLCN3","VPS13B","ARHGAP5","FOCAD","GALNT7","DPP10","TANGO6","NFXL1","AEBP2","FAM172A","MMS22L","ATR","ZFP90","TRAPPC9","HS6ST1","TMCC1","FAM117B","TMC3-AS1","HIVEP3","SEC22A","RIPOR2","ALCAM","TAF4B","WDR70","SUPT3H","VPS13D","KLHL23","SPTBN1","KANTR","CSTF3","FUT8","SYNE1","FTX","GAN","PPP1R12B","FGF13","PHF20L1","GOLGB1","IFT80","TMEM39A","CPEB2","ZNF141","TSHZ3","MAN1A2","ATM","MAML3","NRIP1","TPT1-AS1","LINC01237","AC006504.5","VTI1A","LAMTOR5-AS1","MFSD4B","PCBP1-AS1","FARS2","CEP85L","SH2D3C","FANCL","MIB1","DPP8","HIP1","HIVEP1","LATS2","STAU2","LPIN1","DOCK2","THADA","MAP2K5","FBXL4","KIF13B","LINC01619","AGL","MFSD6","RBL1","WT1-AS","PRR14L","GMDS","CALCRL","DDX60L","DTNB","UBR3","LPXN","GLS","SBF2","SCFD2","TBC1D1","INPP4A","EPC2","TTC28-AS1","KANSL1L","FHIT","KIAA1211","CDK13","AC078883.1","NCOA5","KCNQ5","TAFA2","ANKRD36C","FAM13A","IMMP1L","KIFAP3","BAZ2B","RALGAPA2","NSUN3","ATG2B","ZNF827","CBLB","CEP152","VPS13C","CYP1B1","ZNF740","VWA8","PLXNC1","NEK1","PTPN4","ANKS1A","DIAPH2","CCDC18-AS1","ANTXR2","AP3B1","TTLL5","AMMECR1","SLC35A3","ASCC3","XYLT1","PIGN","FTO","WRN","TRPS1","CLYBL","SMC6","MEF2C","ZBTB44","MSH6","MT-ND5","NCAM1","TPK1","FSTL5","ST3GAL3","ZNF736","SPIDR","CHRM3","RNGTT","SMARCA2","IKZF1","CRACR2A","PHF14","BCR","ZFHX3","STAMBPL1","ITGA9","PPP3CA","EPN2","SLC10A7","ANGPT1","ATP11C","ATP10A","FAM214A","PIK3R1","ZNF638","ZNF675","NCOA1","TXK","ARFIP1","MIR222HG","PLCH1","ERO1B","XRN1","ACYP2","ATP8A1","ATP8A2","FNDC3A","RHOH","ZEB1","TMEM245","MBD5","ZDHHC14","ZNF518A","KIAA1958","ATP9B","MGA","AC087857.1","NOL4L","CDYL","ZNF43","AC139887.2","AC246817.1","STX17","AJ009632.2","TCF4","SLF2","HACE1","R3HDM1","PHF21A","FAM120B","PVT1","EIF1B-AS1","PUS7L","SPTAN1","SCART1","LMO7","TRIP12","CLEC16A","OSBPL3","PKD2","ABCD3","STX7","C22orf34","ATG7","LRRC8D","AOPEP","RAB11FIP2","PRMT3","EEFSEC","TRRAP","PIK3CA","ZBTB1","CUX2","ZFPM2-AS1","FAM228B","CDKN2B-AS1","CBL","KRIT1","FZD6","RBPMS","SMC5","CMSS1","CFLAR","MRE11","PLCB4","MEIS1","TAF2","CHD7","ZNF721","PPP4R3B","CEP135","TTC17","ITGA4","RNF220","ANO6","SDCCAG8","MEIS2","FUBP1","GPHN","ZNF586","ATP11A","ZNF521","SLC30A7","OTULINL","CEP350","STARD13","ZNF595","C12orf4","FOXP1","FANCC","STIM2","TNXB","SRBD1","LINC01684","RIC1","CASP3","COL4A5","MTAP","LATS1","FNIP2","E2F3","SLC20A2","TSC22D2","CSNK1G1","TBC1D5","CLASP1","CLASP2","PHTF2","CHM","AUH","CRADD","EFL1","CYP20A1","TFCP2","SPRED1","PDE8A","HERC4","ELMO1","LINC01184","CAMKMT","TMEM131L","MCPH1","JPX","PARD3","PCNX4","SNTB1","ZNF33B","VPS13A","RABGAP1L","IKZF2","SPECC1L","ARAP2","PKP4","NSMCE2","NF1","TASOR","CASD1","CCM2","TTC14","POLA1","MAP4","PIBF1","MAPK8","EML4","DIDO1","PIK3AP1","ZBTB20","ZHX3","WDR7","ERBIN","SLC2A13","SLC39A8","INPP4B","ST3GAL1","TOX","IQGAP2","CAMK1D","DYM","ARHGAP35","PTER","WASF1","KIAA2026","CAAP1","PPP1R9A","ATF6","ATXN7L1","PCM1","GTF2I","STK3","ICE2","TCF12","PACS1","OPA1","ANGPT2","ASPH","CPEB3","NEDD4","DGKH","TET1","NSUN6","CWF19L2","HS2ST1","ASB3","ZNF33A","PRKDC","TMX3","PARP14","NNT","RAVER2","SLC12A6","ZNF569","VPS54","SPG11","PIK3C2A","INTS6L","ARHGEF3","EFCAB2","DHX9","ARID1B","DGLUCY","ZNF254","ARL15","GSK3B","FAM222B","LCOR","ZDHHC17","MSC-AS1","NPTN","FOXO3","JAKMIP2","SCMH1","ULK4","FRS2","IBTK","LDAH","TUBGCP3","FCHSD2","S100Z","ZKSCAN1","MAP3K7","GRK3","RASA1","DMTF1","CEP95","SOS2","UBAP2","ANKRD17","ADD1","TMEM161B-AS1","HIBCH","TTC3","MLLT3","ZNF124","ZNF708","APPL1","BICRAL","BPTF","MTSS1","TNRC6C","UBR4","MAP3K20","RUNX1","FBXW7","BDP1","CDR2","KMT2A","METTL8","HMGA2","LONP2","SMC1A","MED13","HECTD4","ZMYM4","GOPC","MSI2","EMB","ST8SIA6","RELCH","PRRC2B","WWC2","TANK","EIF4G3","WT1","UBE2E2","SLC25A12","ARID1A","MYO5A","CD2AP","SCLT1","NFATC3","COG5","AKAP13","ZNF83","ZSWIM6","SETD2","SLC16A7","DIP2B","DOCK10","PIK3C3","DCAF10","PELI2","ADK","PACSIN2","TNS3","HOOK3","DOCK8","MAP3K4","IPMK","DLEU2","ARHGAP15","DAPK1","MIR646HG","MAP4K3","MON2","SGMS1","DENND1A","ATXN7","HTT","IPO9","NLK","ECPAS","STON2","DAAM1","SHPRH","CCDC88A","RC3H2","TMEM131","KLHL2","SOS1","MEF2A","CTTNBP2","TASOR2","GALK2","PDZD8","GPATCH2L","POLR2J3","SLC30A9","AQR","SLC15A2","HUWE1","ZMIZ1","KIDINS220","CELF2","SIPA1L3","BBX","USP37","TRMT11","DNAJB14","ARMC8","RFX7","KDM4C","PC
                NX1","ETNK1","TRAF3IP2-AS1","ARID2","RPS6KA5","ENOSF1","BARD1","ERMP1","C9orf85")

head(rank_G1_temp)
rank_G1_temp
rank_G1_temp <- rank_RES_clusetr4_HSC_G1
genelistval <- rank_G1_temp %>% pull(avg_log2FC, name = gene)
gsea_go <- gseGO(geneList = genelistval,
                 OrgDb = org.Hs.eg.db,
                 ont = "ALL",
                 keyType = "SYMBOL",
                 seed=TRUE)

gsea_go_pos <- filter(gsea_go,NES > 1)
enrichments <- c(358,359,305,306,299,303,292,281,280,278,250,247,231,171,168,142,71,42)
enrichplot::gseaplot2(gsea_go, geneSetID = c(292, 142))
for (i in enrichments) {
  print(paste0(i," --> ",gsea_go@result[["Description"]][i],": ",gsea_go@result[["NES"]][i]))
}

library(msigdbr)
library(enrichplot)
m_df <- msigdbr(species = "Homo sapiens")
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, entrez_gene)
m_t2g <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:TFT_Legacy") %>% 
  dplyr::select(gs_name, entrez_gene)
m_t2g <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:GTRD") %>% 
  dplyr::select(gs_name, entrez_gene)
head(m_t2g)
geneIDs <- mapIds(org.Hs.eg.db, names(genelistval), 'ENTREZID', 'SYMBOL')
genelistvalIDs <- genelistval
names(genelistvalIDs) <- geneIDs
gsea_results <- GSEA(geneList=genelistvalIDs, TERM2GENE =m_t2g,
                     minGSSize = 2,
                     maxGSSize = 1000,
                     pvalueCutoff = 1)
enriched <- enricher(gene = geneIDs, TERM2GENE =m_t2g)
gseaplot2(x=gsea_results,
          geneSetID = 6,
          title = paste0(gsea_results@result[["Description"]][6], ", NES = ",gsea_results@result[["NES"]][6]))

ridgeplot(gsea_results)

dotplot(gsea_results)

gene_set_names <- gsea_results@result[["Description"]]
gene_set_names <- gsub("HALLMARK_", "", gene_set_names)
gene_set_names <- gsub("_", " ", gene_set_names)
gsea_results_unedited <- gsea_results
gsea_results@result[["Description"]] <- gene_set_names


ggplot(gsea_results, showCategory=50, aes(NES, y=reorder(Description, NES),
                                      fill=qvalue)) +
  geom_col() +
  geom_vline(xintercept=0, linetype="dashed", color="blue",size=1)+
  scale_fill_gradientn(colours=c("#b3eebe","#46bac2", "#371ea3"),
                       guide=guide_colorbar(reverse=TRUE))+
  scale_x_continuous(expand=c(0,0))+
  theme_bw() + 
  gsea_aggregated_theme +
  #theme(text=element_text(size=8))+
  xlab("Normalized Enrichment Score") +
  ylab(NULL) +
  ggtitle(RES_cluster4_HSC_G1_title)

DTP_cluster_G1_title <- "GSEA Hallmarks \n DEGs in DTP cluster (in G0/G1 cell cycle phase)"
RES_all_clusters_G1_title <- "GSEA Hallmarks \n DEGs in diMF resistant cells (in G0/G1 cell cycle phase)"
RES_cluster0_HSC_G1_title <- "GSEA Hallmarks \n DEGs in diMF resistant HSC-like cells in cluster0 (in G0/G1 cell cycle phase)"
DTP_cluster0_HSC_G1_title <- "GSEA Hallmarks \n DEGs in HSC-like cells in mixed cluster0 (in G0/G1 cell cycle phase)"
RES_cluster1_HSC_G1_title <- "GSEA Hallmarks \n DEGs in NT HSC-like cells in cluster1 (in G0/G1 cell cycle phase)"
RES_cluster4_HSC_G1_title <- "GSEA Hallmarks \n DEGs in diMF resistant HSC-like cells in cluster4 (in G0/G1 cell cycle phase)"

gsea_results@result %>% barplot()

###
# Ridge + violin plots for the selected surface markers and other genes,
# across clusType categories:
# TODO: construct a simple aggregate score (e.g. (9-3*CD63) + CD53 + NCAM1 + FLT3)
###
VlnPlot(amkl_current_G1, features = c("HLF"), 
        add.noise = FALSE, split.by = "clusType", group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("MDGA2"), group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("ERG"), group.by = "seurat_clusters")
RidgePlot(amkl_current_G1, features = c("USP9X"), group.by = "seurat_clusters")

temp <- c("NBEA", "TANC2", "TMEM200A", "ZEB1", "ITGA2B", "PLEK")
add4dtp <- c("CD9", "CD109", "ADARB2", "DLG2", "SYNDIG1")
add4dtpW <- c(-1, 0.5, 0.5, 0.3, 0.3)
LSC_MARKERS <- c("CD63", "NCAM1", "CD53", "FLT3", "NBEA", 
                 "TANC2", "TMEM200A", "ZEB1", "ITGA2B", "PLEK", 
                 "SOX4", "ERG", "HOPX",
                 "CD9", "CD109", "ADARB2", "DLG2", "SYNDIG1")
LSC_MARKERSweights <- c(-2, 0.4, 0.5, 1, 0.15, 
                        0.25, 0.3, 0.4, -0.35, -0.25, 
                        0.4, 0.3, 0.8,
                        -2, 0.5, 0.8, 0.3, 0.8)
# markers$LSC_MARKERS <- c("CD109", "FABP5", "MDGA2")
# LSC_MARKERSweights <- c(1, 0.3, 0.6)
baseG1 <- FetchData(amkl_NT_res_G1, vars = LSC_MARKERS)
baseG1 <- as.data.frame(baseG1)
baseG1 <- baseG1 %>% 
  mutate(LSC_MARKERS = 0)
for (i in 1:length(LSC_MARKERS)) {
  if (LSC_MARKERS[i] %in% colnames(baseG1)) {
    baseG1[LSC_MARKERS[i]] <- baseG1[LSC_MARKERS[i]] * LSC_MARKERSweights[i]
    baseG1$LSC_MARKERS = baseG1$LSC_MARKERS + baseG1[LSC_MARKERS[i]]
  }
}
amkl_NT_res_G1 <- AddMetaData(
  object = amkl_NT_res_G1,
  metadata = baseG1$LSC_MARKERS,
  col.name = 'LSC_MARKERS'
)
VlnPlot(amkl_current_G1, features = c("ERG"), group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("ERG"), group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("ERG"), group.by = "Treatment")
RidgePlot(amkl_current_G1, features = c("LSC_MARKERS"), group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("LSC_MARKERS"), group.by = "seurat_clusters")
RidgePlot(amkl_current_G1, features = c("LSC_MARKERS"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("LSC_MARKERS"), group.by = "Treatment")
RidgePlot(amkl_NT_res_G1, features = c("LSC_MARKERS"), group.by = "Treatment")
RidgePlot(amkl_NT_res_G1, features = c("CD63"), group.by = "Treatment")
RidgePlot(amkl_NT_res_G1, features = c("PDK3"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_NT_res_G1, features = c("PEAK1"), group.by = "predicted.celltype.l2")
RidgePlot(amkl_current_G1, features = c("PDK3"), group.by = "clusType")
RidgePlot(amkl_current_G1, features = c("PEAK1"), group.by = "clusType")
FeaturePlot(amkl_current_G1, features = c("LSC_MARKERS"), reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("USP9X"), reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("IGHM"), reduction = "umap", pt.size = 2)
FeaturePlot(amkl_NT_res_G1, features = c("IGHM"), reduction = "umap", pt.size = 2)
FeaturePlot(amkl_current_G1, features = c("ERG"), reduction = "umap", pt.size = 2)
FeaturePlot(amkl_NT_res_G1, features = c("ERG"), reduction = "umap", pt.size = 2)

custom_feature_grid

lsc_markers_string <- paste0(paste0(LSC_MARKERS, ": ", LSC_MARKERSweights), collapse = ", ")
FeaturePlot(amkl_current_G1, features = c("LSC_MARKERS"), reduction = "umap", pt.size = pointsize) +
  scale_colour_gradientn(colours=brown_green, values = c(0, 0.5, 1)) +
  theme(plot.title = element_text(size = 28,
                                  hjust = 0.5),
        plot.subtitle = element_textbox_simple(size = 12,
                                     hjust = 0.5),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 12)) +
  labs(title = "LSC_MARKERS",
       subtitle = lsc_markers_string) +
  xlab(label = "UMAP")
# scale_color_viridis(option = "D")

cells_to_highlight <- list(WhichCells(amkl_current_G1, expression = (1 * LSC_MARKERS > 2)))
cols_highlight = c("purple")
p_MARKERS0 <- DimPlot(amkl_current_G1, reduction = "umap", 
                      pt.size = 2, sizes.highlight = 2,
                      cells.highlight= cells_to_highlight,
                      cols.highlight = cols_highlight, cols= "grey",
                      label = TRUE, label.size = 1, repel = TRUE) +
  labs(title = 'MARKERS>0') +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  scale_color_manual(labels=c('All other', 'MARKERS>0'),
                     values=c("grey79", "purple"))

FeaturePlot(amkl_current_G1, features = c("EPPERT_CE_HSC_LSC"), reduction = "umap", pt.size = pointsize) +
  scale_colour_gradientn(colours=custom_feature_grid, values = c(0, 0.5, 1)) +
  theme(plot.title = element_text(size = 28,
                                  hjust = 0.5),
        plot.subtitle = element_text(size = 12,
                                     hjust = 0.5),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 12)) +
  labs(title = "EPPERT_CE_HSC_LSC",
       subtitle = lsc_markers_string) +
  xlab(label = "UMAP")
###

LSCSLIM1 <- markers$LSCSLIM
LSCSLIM1weights <- c(0.9, 0.2, 0.25, 0.12, 0.12, 0.15)
baseG1 <- FetchData(amkl_current_G1, vars = LSCSLIM1)
baseG1 <- as.data.frame(baseG1)
baseG1 <- baseG1 %>% 
  mutate(LSCSLIM1 = 0)
for (i in 1:length(LSCSLIM1)) {
  if (LSCSLIM1[i] %in% colnames(baseG1)) {
    baseG1[LSCSLIM1[i]] <- baseG1[LSCSLIM1[i]] * LSCSLIM1weights[i]
    baseG1$LSCSLIM1 = baseG1$LSCSLIM1 + baseG1[LSCSLIM1[i]]
  }
}
amkl_current_G1 <- AddMetaData(
  object = amkl_current_G1,
  metadata = baseG1$LSCSLIM1,
  col.name = 'LSCSLIM1'
)
VlnPlot(amkl_current_G1, features = c("INFQUIENARROW"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (0.3uM)', 'diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("lightgreen", "tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_G1, features = c("VWF"), pt.size = 2)
VlnPlot(amkl_current_G1, features = c("ERG", "RUNX1", "FLI1"), ncol = 3)
VlnPlot(amkl_current_G1, features = c("AUP1", "ITGA2B", "CLNS1A"), ncol = 3)
VlnPlot(amkl_current_G1, features = c("CD44", "MT-ND6", "MMRN1"), ncol = 3)
VlnPlot(amkl_current_G1, features = c("ADARB2"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (0.3uM)', 'diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("lightgreen", "tomato3", "blue4", "grey79"))
# Attempt to enrich in LSCs based mainly on ERG+85, PLK4 related genes and some NEG to balance innaccuracies:
# Possible relevant LSC markers (POS):
# RUNX1, FLI1?, ERG, PLK4, CD34, HLF
# Also in cluster 3 (need to counter with neg genes from there):
# TPX2, CDK1, CCNA2, CCNB1
# NEG:
# GATA1, PLEK, PPBP, CD84?, ITGB3, 
# Notes:
# ITGA2B (CD41) highly expressed in my data
# AUP1?
# Use ITGA2B and AUP1 as negative markers?
# Diff diMF -> MLN:
# HSPA5, MMRN1
#
FeaturePlot(amkl_current_G1, features = c("BRD4"), pt.size = 2)
# BRD4 interactors:
# JMJD6, RFC1, ... , RFC5, GATA1, PTEFb (protein complex)
# PTEFb complex and interactors:
# HEXIM1, HEXIM2, BRD4, CDK9, MEPCE, LARP7
FeaturePlot(amkl_current_G1, features = c("RFC1"), pt.size = 2)
FeaturePlot(amkl_current_test, features = c("ADGRG1"), pt.size = 2) # ADGRG1 = GPR56
VlnPlot(amkl_current_G1, features = c("INFQUIENARROW", "RFC4", "RFC3"), ncol = 3)

VlnPlot(amkl_current_temp, features = c("QUIESCENCE"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (0.3uM)', 'diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("lightgreen", "tomato3", "blue4", "grey79"))

quiescence_score <- c("ADAM28","ADAM8","AIF1","AKR1C3","ALDH1A1","ALOX5","ANKRD12","ANXA5","APP","AREG","ARMCX2","BAALC","BCL11A","BIRC3",
                      "C3orf14","CCL19","CCL20","CCL8","CCNG2","CD200","CD40","CD44","CD52","CD59","CH25H","CLEC2B","CREM","CRHBP","CTSO",
                      "CXCL1","CXCL10","CXCL11","CXCL13","CXCL2","CXCL3","CXCL5","CXCL6","CYTIP","DDX17","DMD","DST","DUSP6","EBI3","EMP1",
                      "ENPP4","ERG","EVI2A","FAM129A","FHL1","FLJ10038","FNBP1","FTH1","FXR1","GBP2","GLIPR1","GPR126","GUCY1A3","H1F0",
                      "HCP5","HIST1H2AC","HIST1H2BK","HIST2H2BE","HLA-DMA","HLA-DMB","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DRB4",
                      "HLF","HLX","IDS","IFI16","IL18R1","IL1B","IL8","INHBA","JUN","KIAA012KYNU","LIMCH1","MAFF","MIR22HG","MLLT3","MPZL2",
                      "MYO5C","NEAT1","NFAT5","NR4A2","NRIP1","OPTN","PCDH9","PMCH","PPFIBP1","PROM1","PTGER4","PTGS2","PTPRC","RABGAP1",
                      "RBPMS","RGS1","RPL31","SCHIP1","SELL","SH3BP5","SOD2","SORL1","SPINK2","SPTBN1","STAT4","SVIL","TCEAL2","TCF4","TCF7L2",
                      "TFPI","TGFB1I1","TM4SF1","TNFSF10","TNFSF4","TPBG","TRA2A","TRA2B","TRIM22","TSPAN31","TSPAN6","VNN1","ZBTB10")
quiescence_score <- c("SHROOM3","MET","CEACAM7","CCL27","ZFP92","LAMB2","GJD2","COL18A1","RORA","IGF1R","GLA","PROX1","CHST2","AQP4","ZKSCAN1","GDAP1","NMT1","EFNA4","HOXA5","RAB33A","LARGE1","LRCH4","ZMYM6","EYA2","NAA30","DSG2","DOCK9","RBP1","FKBP7","TINF2","SRGAP1","FSTL1","FAM168A","ZNF268","ADAM22","CILK1","ZDHHC17","BACE2","PLXDC2","TTLL7","MGA","PCDH9","SYNPO","BICC1","KDF1","KIF6","ZNF784","CASTOR2","TNS1","CHST2","CLEC2L","PHLPP1","PLSCR4","PRR16","MBOAT2","ZMYND11","IFT43","ABLIM1","NBEA","HLF","PADI6","HP1BP3","SPATA7","STARD6","PLN","GPRC5B","SKI","CGNL1","OCLN","FOXN3","CYP2J2","TSBP1","LIX1L","LACTB","FAAH","BEND5","LENG8","SRGAP3","ARFRP1","CCDC112","SCARF1","HAVCR1","ANKS1B","SLC16A9","MECOM","ATXN1","PCDH1","SETBP1","EPB41L2","SMYD3","ZBTB20","DOCK8","GM2A","RORA","RASAL2","ARHGEF10","STX1B","PRRX1","GBP6","LGI3","FILIP1","GNAS","DCAF6","FMN2","EGR3","DNM1","ZKSCAN2","NPY1R","CEROX1","BCL9L","CACNA1C","RHOQ","SMIM17","EXT2","NSRP1","PLXDC2","CRIM1","RCC2","TUBA3C","GAA","TCF7L1","ZRANB1","EFNB2","HES1","SPRR1A","MAST2","TWIST2","KAZALD1","CLIP4","SLC6A15","NT5DC3","TIE1","ADARB1","CBX6","UFSP2","LDB2","SLTM","HBEGF","SCP2D1","CCDC71","TMEM144","ELAPOR1","PEBP1","C9orf152","ZBTB39","JAM2","GARIN5A","DYRK4","HOXA3","ELAVL4","IFT122","CNTN1","DUSP15","PRRT3","CCM2L","LCA5","SCAPER","FUT10","ZNF467","LDHAL6B","RNF151","CCSER1","SYN2","CEACAM7","PIERCE1","MARCHF10","MYO5C","HM13","PRDM16","FLRT3","KNDC1","ST8SIA4","VNN1","PTPRZ1","MYOM1","ZFP1","UTRN","JAG2","PRDM1","HOXA10","bm_mergedP8A","AKAP9","LHX9","MAP7","KRT27","TRAF1","RRAS","ANKZF1","CLDN3","P2RX4","ZNF260","C11orf54","SLC9B2","ANGPT1","LPP","AK1","PCGF2","SIX5","ADGRL1","CAVIN3","CBX7","FGF19","PCLO","KRT7","PROCR","CHIC1","ADGRD1","EPHA5","HSD3B2","TNFRSF8","ZNF354A","JAM3","CSAD","SLC12A2","NFE2L3","IGHE","ZAN","RORC","VDR","PTPN21","IL4")

markers <- list()
markers$QUIESCENCE <- quiescence_score
amkl_current_temp <- irGSEA.score(object = amkl_current_G1, assay = "RNA", slot = "data",
                          seeds = 123, ncores = 1,
                          min.cells = 3, min.feature = 0,
                          custom = T, geneset = markers,
                          # geneset.weight = marker_weights, 
                          method = c("AUCell"),
                          kcdf = 'Gaussian')
scatterplot <- irGSEA.density.scatterplot(object = amkl_current_temp,
                                          method = "AUCell",
                                          show.geneset = "QUIESCENCE",
                                          reduction = "umap")
scatterplot

View(AvailableData())
InstallData("amkl_current3k")


amkl_current3k.final <- irGSEA.score(object = amkl_current3k.final, assay = "RNA", 
                             slot = "data", seeds = 123, ncores = 1,
                             min.cells = 3, min.feature = 0,
                             custom = F, geneset = NULL, msigdb = T, 
                             species = "Homo sapiens", category = "H",  
                             subcategory = NULL, geneid = "symbol",
                             method = c("viper"),
                             aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                             kcdf = 'Gaussian')

scatterplot <- irGSEA.density.scatterplot(object = amkl_current_temp,
                                          method = "AUCell",
                                          show.geneset = "LSC17",
                                          reduction = "umap")
scatterplot

vlnplot <- irGSEA.vlnplot(object = amkl_current_temp,
                          method = c("AUCell", "viper"),
                          show.geneset = "LSC17")
vlnplot
LSC17 <- c("DNMT3B",
           "ZBTB46",
           "NYNRIN",
           "ARHGAP22",
           "LAPTM4B",
           "MMRN1",
           "DPYSL3",
           "FAM30A",
           "CDK6",
           "CPXM1",
           "SOCS2",
           "SMIM24",
           "EMP1",
           "BEX3",
           "CD34",
           "AKR1C3",
           "ADGRG1")
LSC17weights <- c(0.0874,
           -0.0347,
           0.00865,
           -0.0138,
           0.00582,
           0.0258,
           0.0284,
           0.0196,
           -0.0704,
           -0.0258,
           0.0271,
           -0.0226,
           0.0146,
           0.0465,
           0.0338,
           -0.0402,
           0.0501)
base1 <- FetchData(amkl_current_temp, vars = LSC17)
base1 <- as.data.frame(base1)
base1 <- base1 %>% 
  mutate(LSC17 = 0)
for (i in 1:length(LSC17)) {
  if (LSC17[i] %in% colnames(base1)) {
    base1[LSC17[i]] <- base1[LSC17[i]] * LSC17weights[i]
    base1$LSC17 = base1$LSC17 + base1[LSC17[i]]
  }
}
amkl_current_temp <- AddMetaData(
  object = amkl_current_temp,
  metadata = base1$LSC17,
  col.name = 'LSC17'
)

base5 <- FetchData(amkl_current_diMF5uM, vars = LSC17)
base5 <- as.data.frame(base5)
base5 <- base5 %>% 
  mutate(LSC17 = 0)
for (i in 1:length(LSC17)) {
  if (LSC17[i] %in% colnames(base5)) {
    base5[LSC17[i]] <- base5[LSC17[i]] * LSC17weights[i]
    base5$LSC17 = base5$LSC17 + base5[LSC17[i]]
  }
}
amkl_current_diMF5uM <- AddMetaData(
  object = amkl_current_diMF5uM,
  metadata = base5$LSC17,
  col.name = 'LSC17'
)
FeaturePlot(amkl_current_temp, features = c("LSC17"), pt.size = 2) + scale_color_viridis(option = "D")
FeaturePlot(amkl_current_diMF5uM, features = c("LSC17"), pt.size = 2) + scale_color_viridis(option = "D")
VlnPlot(amkl_current_temp, features = c("LSC17"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (0.3uM)', 'diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("lightgreen", "tomato3", "blue4", "grey79"))

# DNMT3B,0.0874
# ZBTB46,−0.0347
# NYNRIN,0.00865
# ARHGAP22,−0.0138
# LAPTM4B,0.00582
# MMRN1,0.0258
# DPYSL3,0.0284
# KIAA0125,0.0196
# CDK6,−0.0704
# CPXM1,−0.0258
# SOCS2,0.0271
# SMIM24,−0.0226
# EMP1,0.0146
# NGFRAP1,0.0465
# CD34,0.0338
# AKR1C3,−0.0402
# GPR56,0.0501
###


cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'MLN0.5uM'))
cols_highlight = c("purple")
p_test_MLN <- DimPlot(amkl_current_test, cells.highlight= cells_to_highlight,
                      cols.highlight = cols_highlight, cols= "grey",
                      label = TRUE, label.size = 1, repel = TRUE) +
  labs(title = 'MLN') +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  scale_color_manual(labels=c('All other', 'MLN8237 (0.5uM)'),
                     values=c("grey79", "purple"))

cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'NT'))
cols_highlight = c("purple")
p_test_NT <- DimPlot(amkl_current_test, cells.highlight= cells_to_highlight,
                     cols.highlight = cols_highlight, cols= "grey",
                     label = TRUE, label.size = 1, repel = TRUE) +
  labs(title = 'NT') +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  scale_color_manual(labels=c('All other', 'N.T'),
                     values=c("grey79", "purple"))

cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'diMF5uM'))
cols_highlight = c("purple")
p_test_diMF5uM <- DimPlot(amkl_current_test, cells.highlight= cells_to_highlight,
                          cols.highlight = cols_highlight, cols= "grey",
                          label = TRUE, label.size = 1, repel = TRUE) +
  labs(title = 'diMF 5uM') +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  scale_color_manual(labels=c('All other', 'diMF (5uM)'),
                     values=c("grey79", "purple"))
#p_test_NT + p_test_MLN + p_test_diMF5uM

cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'diMF0.3uM'))
cols_highlight = c("purple")
p_test_diMF0.3uM <- DimPlot(amkl_current_test, cells.highlight= cells_to_highlight,
                          cols.highlight = cols_highlight, cols= "grey",
                          label = TRUE, label.size = 1, repel = TRUE) +
  labs(title = 'diMF 0.3uM') +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  scale_color_manual(labels=c('All other', 'diMF (0.3uM)'),
                     values=c("grey79", "purple"))

p_test_NT + p_test_diMF0.3uM + p_test_MLN + p_test_diMF5uM

###

# ggplot(amkl_current_test@meta.data, aes(x=res.1, fill=Treatment)) + geom_bar()
dittoBarPlot(
  object = amkl_current_3,
  var = "RNA_snn_res.0.45",
  group.by = "Treatment") +
  labs(title = "Cluster distribution by treatment") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

dittoBarPlot(
  object = amkl_current_3,
  var = "Treatment",
  group.by = "RNA_snn_res.0.45",
  color.panel = c("tomato3", "blue4", "grey79")) +
  labs(title = "Treatment distribution by cluster") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size = 12))

###

cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'diMF5uM' & seurat_clusters == "2"))
cols_highlight = c("purple")
p_test_diMF5uM <- DimPlot(amkl_current_test, cells.highlight= cells_to_highlight,
                          cols.highlight = cols_highlight, cols= "grey",
                          label = TRUE, label.size = 1, repel = TRUE) +
  plot_annotation(title = 'diMF 5uM')
p_test_diMF5uM

length(list(WhichCells(amkl_current_test, expression = Treatment == 'diMF5uM' & seurat_clusters == "2")))

###

amkl_current.markers <- FindAllMarkers(amkl_current, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
amkl_current.markers <- amkl_current.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
mostDiffMarkersmerged <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
mostAltDiffMarkersmerged <- amkl_current.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)

# Analyze differences between samples across all clusters combined:
amkl_current_samples <- amkl_current_test
Idents(object = amkl_current_samples) <- amkl_current_samples@meta.data$'Treatment'
amkl_current_samples.markers <- FindAllMarkers(amkl_current_samples, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(amkl_current_samples.markers)
amkl_current_samples.markers <- amkl_current_samples.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, 100*pct.1, pct.1/pct.2))
amkl_current_samples.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC) -> top10_sample
DoHeatmap(amkl_current, features = top10_sample$gene) + NoLegend()
amkl_current_samples.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio) -> top10Alt_sample
DoHeatmap(amkl_current, features = top10Alt_sample$gene) + NoLegend()

VlnPlot(amkl_current_samples, features = c("HIST1H1B"), add.noise = FALSE)
VlnPlot(amkl_current_diMF5uM, features = c("ERG"), add.noise = FALSE)
VlnPlot(amkl_current_NT, features = c("ERG"), add.noise = FALSE)


# Visualize specific genes and metadata in specific clusters:
# Visualizations in original, non filtered dataset:
FeatureScatter(amkl_data, feature1 = "percent.mt", feature2 = "TNFAIP3") + 
  geom_vline(xintercept = 6.5, color = "red", size = 0.5)
FeatureScatter(amkl_data, feature1 = "nFeature_RNA", feature2 = "ADM") + 
  geom_vline(xintercept = 1500, color = "red", size = 0.5)
VlnPlot(amkl_data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(amkl_data, features = c("ADM", "GATA1", "TNFAIP3"), ncol = 3)
VlnPlot(amkl_data, features = "percent.mt") + geom_hline(yintercept = 6, color = "red", size = 0.5)
VlnPlot(amkl_data, features = "nFeature_RNA") + geom_hline(yintercept = 1500, color = "red", size = 0.5) + 
  geom_hline(yintercept = 8000, color = "blue", size = 0.5)
# Visualizations in filtered dataset:
VlnPlot(amkl_current, features = c("ADM", "GATA1", "TNFAIP3"), ncol = 3, add.noise = FALSE)
VlnPlot(amkl_current, features = c("ADM", "SERPINE1", "TNFAIP3"), ncol = 3, log = TRUE, add.noise = FALSE)
VlnPlot(amkl_current, features = c("ERG", "GATA2", "YY1"), ncol = 3)
# Removing zeroes and redoing vln plots in filtered datasets:
amkl_current_vln_temp <- subset(amkl_current, subset = GATA1 > 0)
amkl_current_vln_temp <- subset(amkl_current, subset = ERG > 0
                        (Treatment == "NT" & nFeature_RNA > 1500 & nFeature_RNA < 9000 & percent.mt < 6) |
                          (Treatment == "diMF0.3uM" & nFeature_RNA > 1500 & nFeature_RNA < 8000 & percent.mt < 6) |
                          (Treatment == "diMF5uM" & nFeature_RNA > 1500 & nFeature_RNA < 7500 & percent.mt < 6.5) |
                          (Treatment == "MLN0.5uM" & nFeature_RNA > 1500 & nFeature_RNA < 8000 & percent.mt < 6.5))

p1 <- VlnPlot(amkl_current, features = c("GATA1", "GATA2", "YY1"), ncol = 3, add.noise = FALSE)
p1 <- VlnPlot(amkl_current_temp, features = c("YY1"), add.noise = FALSE, split.by = "Treatment")
p2 <- VlnPlot(amkl_current_temp, features = c("GATA2"), add.noise = FALSE)
p1$layers[[2]]$aes_params$alpha <- 0.1
p2$layers[[2]]$aes_params$alpha <- 0.2
p1+p2+p1+p2

# Unifying clusters to see if it improves biological relevance:

# amkl_current_test$seurat_clusters[amkl_current_test$seurat_clusters=="5"]="0"
# amkl_current_test$seurat_clusters[amkl_current_test$seurat_clusters=="4"]="1"
new.cluster.ids <- c("0", "1", "2", "3", "1",
                     "0", "6", "7", "8")
names(new.cluster.ids) <- levels(amkl_current_test)
amkl_current_test <- RenameIdents(amkl_current_test, new.cluster.ids)

# Finding markers in merged clusters:
amkl_current_test.markers <- FindAllMarkers(amkl_current_test, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
amkl_current_test.markers <- amkl_current_test.markers %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
mostDiffMarkersmerged <- amkl_current_test.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
mostAltDiffMarkersmerged <- amkl_current_test.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)



# Subset clusters to look into the differences between similar clusters:
bob <- subset(x = amkl_current, idents = c("5 Ery", "9 Ery"), invert = FALSE)
bob.markers <- FindAllMarkers(bob, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)


# new.cluster.ids <- c("0 GMP? \nCMP?", "1 Mono \nNeut", "2 LMPP\nCMP?", "3 HSC", "4 pDC",
#                      "5 Ery", "6 Mono \nCLP", "7 Ery Late?", "8 MEP", "9 Ery",
#                      "10 CMP? \nBaso? \nEosino? \nGMP?", "11 Meg", "12 CLP?")
# GP = Granulocyte Progenitor
# CLP - Common Lymphoid Progenitor. This cluster is split between the 6-10 and bottom 4-0 regions on the UMAP
# 
new.cluster.ids <- c("0 ", "1 Histones, E2F", "2 Plasminogen AI, histones", "3 ", "4 centromeres, topoiso, ubiquit",
                     "5 ", "6 ", "7 Meg", 
                     "8 ")
names(new.cluster.ids) <- levels(amkl_current)
amkl_current <- RenameIdents(amkl_current, new.cluster.ids)
DimPlot(amkl_current, reduction = "umap", label = TRUE, 
        pt.size = 0.5, label.size = 4) + 
  NoLegend()

# Genes for Siva:
FeaturePlot(amkl_current, features = c(
  "ADCY3", "ADCY6", "ADCY7", "ADCY9",
  "RAPGEF2", "CREB1", "CGAS", "PDE7A", 
  "PDE3A", "PDE3B", "PDE4D", "PDE11A",
  "PRKACA", "PRKACB", "PTGER2", "PTGER4"),
            label.size = 0.2, ncol = 4)
FeaturePlot(amkl_current, features = c(
  "PRKACA", "PRKACB", "PTGER2", "PTGER4"),
  label.size = 0.2, ncol = 2)

###
# ITGB3 = cd61 gene
# TFRC = cd71 gene
# PBX1 - TF of PBX family. Implicated in MEP.
# PLEK - Pleckstrin - found in platelates. Here also in MEP.
# In MK cluster we have PF4 , ITGA2B (integrin subunit), and PLEK among others.
# HBB, HBD, HBA2 - subunits of hemoglobin.
# UBE2C, HMGB2, TOP2A - associated with G2/M proliferation (Pellin et al).
# Name 1-3 chielf markers per cluster from my table, just in case.
# In the proposal, probably only discuss those for HSC, MEP, Ery, MK
###
# FeaturePlot(amkl_current, features = c("HLF", "GATA3", "CD34", "RUNX1",
#                                "CRHBP", "HOPX", "MLLT3",
#                                "PBX1", "PLEK", "PF4", "ITGA2B",
#                                "HBB", "HBD", "UBE2C", "TOP2A",
#                                "GATA1", "ETS1", "YY1", "PPBP",
#                                "FLI1", "TAL1", "ITGB3", "ERG",
#                                "ITGA2B", "PF4", "TFRC", "ERG"),
#             label.size = 0.2)
FeaturePlot(amkl_current, features = c("HBD", "TFRC", "HLF", "GATA3", "CD38",
                               "GATA2", "UBE2C", "CRHBP", "HOPX", "MLLT3",
                               "PBX1", "PLEK", "PF4", "HBB", "HBA2",
                               "YY1", "ETS1", "GATA1", "ITGA2B", "TOP2A"),
            label.size = 0.2, ncol = 5)
FeaturePlot(amkl_current_test, features = c("AVP", "CRHBP", "MLLT3", "GATA1"))
FeaturePlot(amkl_current_test, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))
FeaturePlot(amkl_current_test, features = c("HLF", "ITGB3", "ITGA2B", "PF4"))
FeaturePlot(amkl_current_test, features = c("HLF", "GATA3", "TOP2A", "FLT3"))
FeaturePlot(amkl_current_test, features = c("UBE2C", "CENPF", "TOP2A", "PFN1"))
FeaturePlot(amkl_current_test, features = c("MLLT3", "SIGMAR1", "CD74", "PIF1"))
FeaturePlot(amkl_current_test, features = c("GATA2", "RUNX1", "ERG", "FLI1"))
FeaturePlot(amkl_current_test, features = c("TP53", "CD47", "DNMT3A", "NRAS"))
FeaturePlot(amkl_current_test, features = c("CSF2RB", "PROM1", "CD59", "CD44"))
FeaturePlot(amkl_current_test, features = c("MYB", "MPL", "AKR1C3", "SPINK2"))
FeaturePlot(amkl_current_test, features = c("T1E", "HOXA9", "NUDT11", "MAP7"))
FeaturePlot(amkl_current_test, features = c("MYCN", "KIT", "IL12RB2", "BAALC"))
FeaturePlot(amkl_current_test, features = c("CSF2RA", "MMP9", "PBX1", "NFE2"))
FeaturePlot(amkl_current_test, features = c("CTCF", "ITGA3", "MYCN", "CACNB2"))
FeaturePlot(amkl_current_test, features = c("TIE1", "SERPINE2", "ATP9A", "CRHBP"))
FeaturePlot(amkl_current_test, features = c("PPBP", "PLEK", "GATA1", "PF4"))
FeaturePlot(amkl_current_test, features = c("HBA", "HBB", "HBD", "PF4"))
FeaturePlot(amkl_current_test, features = c("TNFAIP3", "HSPA1B", "ADM"))
FeaturePlot(amkl_current_test, features = c("HIST1H1B", "HIST1H1D", "HIST1H1E", "MGAM"))
FeaturePlot(amkl_current_test, features = c("MECOM", "AVP", "CRHBP", "CEBPA"))
FeaturePlot(amkl_current_test, features = c("ADAR"))
FeaturePlot(amkl_current_G1, features = c("CD70"))
amkl_current_3 <- amkl_current_temp

VlnPlot(amkl_current_3, features = c("ADAR"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_test, features = c("ASXL1"))
VlnPlot(amkl_current_3, features = c("ASXL1"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_test, features = c("NGFR"))
VlnPlot(amkl_current_3, features = c("NGFR"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_test, features = c("FBXO21"))
VlnPlot(amkl_current_3, features = c("FBXO21"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_test, features = c("PIK3R1"))
VlnPlot(amkl_current_3, features = c("PIK3R1"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

FeaturePlot(amkl_current_test, features = c("CDK6"))
VlnPlot(amkl_current_3, features = c("CDK6"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

# APOBECs - APOBEC3s with reasonable expression in my data are C, G:
FeaturePlot(amkl_current_test, features = c("APOBEC3G"))
VlnPlot(amkl_current_3, features = c("APOBEC3G"), add.noise = FALSE, split.by = "Treatment") +
  scale_fill_manual(labels=c('diMF (5uM)', 'MLN8237 (0.5uM)', 'N.T'),
                    values=c("tomato3", "blue4", "grey79"))

# What are all the features in my data?
feat_names <- rownames(x = amkl_current_test)
temp <- as.data.frame(feat_names)

# Temp for unremarkable cluster markers:
cells_to_highlight <- list(WhichCells(amkl_current_test, expression = Treatment == 'diMF5uM'))

markers <- FindMarkers(object = amkl_current_test, 
                       cells.1 = list(WhichCells(amkl_current_test, expression = Treatment == 'diMF5uM')),
                       cells.2 = list(WhichCells(amkl_current_test, expression = Treatment == 'MLN0.5uM')),
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 2)
# Differential expression analyses between treatment goups within given clusters:
amkl_current_3 <- subset(amkl_current_test, subset = 
                      (Treatment == "diMF5uM" | Treatment == "MLN0.5uM" | Treatment == "NT"))
amkl_current_3 <- amkl_current_temp
amkl_current_temp <- subset(amkl_current_test, subset = 
                 (Treatment == "diMF5uM" | Treatment == "MLN0.5uM"))
# Markers, within select clusters, of diMF vs. MLN:
markers <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment')
markers1 <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment', subset.ident = "1")
markers0 <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment', subset.ident = "0")
markers2 <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment', subset.ident = "2")
markers3 <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment', subset.ident = "3")
markers <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'diMF5uM', group.by = 'Treatment')

markers0 <- markers0 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
markers1 <- markers1 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
markers2 <- markers2 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
markers3 <- markers3 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
mostDiffMarkersmerged <- amkl_current_test.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
mostAltDiffMarkersmerged <- amkl_current_test.markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)


# Markers, within select clusters, of MLN vs. diMF:
MLN_markers1 <- FindMarkers(object = amkl_current_temp, 
                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                        ident.1 = 'MLN0.5uM', group.by = 'Treatment', subset.ident = "1")
MLN_markers0 <- FindMarkers(object = amkl_current_temp, 
                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                        ident.1 = 'MLN0.5uM', group.by = 'Treatment', subset.ident = "0")
MLN_markers2 <- FindMarkers(object = amkl_current_temp, 
                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                        ident.1 = 'MLN0.5uM', group.by = 'Treatment', subset.ident = "2")
MLN_markers3 <- FindMarkers(object = amkl_current_temp, 
                        only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                        ident.1 = 'MLN0.5uM', group.by = 'Treatment', subset.ident = "3")
MLN_markers <- FindMarkers(object = amkl_current_temp, 
                       only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                       ident.1 = 'MLN0.5uM', group.by = 'Treatment')

MLN_markers0 <- MLN_markers0 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
MLN_markers1 <- MLN_markers1 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
MLN_markers2 <- MLN_markers2 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
MLN_markers3 <- MLN_markers3 %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))

# Subsets by treatment groups:
amkl_current_NT <- subset(amkl_current_test, subset = (Treatment == "NT"))
amkl_current_diMF0.3uM <- subset(amkl_current_test, subset = (Treatment == "diMF0.3uM"))
amkl_current_diMF5uM <- subset(amkl_current_test, subset = (Treatment == "diMF5uM"))
amkl_current_MLN0.5uM <- subset(amkl_current_test, subset = (Treatment == "MLN0.5uM"))

FeaturePlot(amkl_current_NT, features = c("CSF2RB", "PROM1", "CD59", "CD44")) + plot_annotation(title = 'NT')
FeaturePlot(amkl_current_diMF0.3uM, features = c("CSF2RB", "PROM1", "CD59", "CD44")) + plot_annotation(title = 'diMF 0.3uM')
FeaturePlot(amkl_current_diMF5uM, features = c("CSF2RB", "PROM1", "CD59", "CD44")) + plot_annotation(title = 'diMF 5uM')
FeaturePlot(amkl_current_MLN0.5uM, features = c("CSF2RB", "PROM1", "CD59", "CD44")) + plot_annotation(title = 'MLN 0.5uM')

FeaturePlot(amkl_current_NT, features = c("SERPINE1", "TNFAIP3", "HSPA1B", "ADM")) + plot_annotation(title = 'NT')
FeaturePlot(amkl_current_diMF0.3uM, features = c("SERPINE1", "TNFAIP3", "HSPA1B", "ADM")) + plot_annotation(title = 'diMF 0.3uM')
FeaturePlot(amkl_current_diMF5uM, features = c("SERPINE1", "TNFAIP3", "HSPA1B", "ADM")) + plot_annotation(title = 'diMF 5uM')
FeaturePlot(amkl_current_MLN0.5uM, features = c("SERPINE1", "TNFAIP3", "HSPA1B", "ADM")) + plot_annotation(title = 'MLN 0.5uM')

FeaturePlot(amkl_current_NT, features = c("TFRC", "HOPX", "HBD", "PLEK")) + plot_annotation(title = 'NT')
FeaturePlot(amkl_current_diMF0.3uM, features = c("TFRC", "HOPX", "HBD", "PLEK")) + plot_annotation(title = 'diMF 0.3uM')
FeaturePlot(amkl_current_diMF5uM, features = c("TFRC", "HOPX", "HBD", "PLEK")) + plot_annotation(title = 'diMF 5uM')
FeaturePlot(amkl_current_MLN0.5uM, features = c("TFRC", "HOPX", "HBD", "PLEK")) + plot_annotation(title = 'MLN 0.5uM')

FeaturePlot(amkl_current_NT, features = c("HLF", "ERG", "TP53", "GATA1")) + plot_annotation(title = 'NT')
FeaturePlot(amkl_current_diMF0.3uM, features = c("HLF", "ERG", "TP53", "GATA1")) + plot_annotation(title = 'diMF 0.3uM')
FeaturePlot(amkl_current_diMF5uM, features = c("HLF", "ERG", "TP53", "GATA1")) + plot_annotation(title = 'diMF 5uM')
FeaturePlot(amkl_current_MLN0.5uM, features = c("HLF", "ERG", "TP53", "GATA1")) + plot_annotation(title = 'MLN 0.5uM')

FeaturePlot(amkl_current_NT, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))
FeaturePlot(amkl_current_diMF0.3uM, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))
FeaturePlot(amkl_current_diMF5uM, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))
FeaturePlot(amkl_current_MLN0.5uM, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))


FeaturePlot(amkl_current_test, features = c("TOP2A", "PIF1", "E2F7", "HIST1H1B"))
FeaturePlot(amkl_current_test, features = c("TFRC", "HOPX", "HBD", "PLEK"))
FeaturePlot(amkl_current_test, features = c("HIST1H1B", "HIST1H1E", "E2F7"), ncol = 3, pt.size = 0.5)
FeaturePlot(amkl_current_test, features = c("GATA1", "HBD", "PLEK"), ncol = 3, pt.size = 0.5)
FeaturePlot(amkl_current_test, features = c("UBE2C", "CENPF", "TOP2A"), ncol = 3, pt.size = 0.5)
FeaturePlot(amkl_current_test, features = c("TNFAIP3", "HSPA1B", "ADM"), ncol = 3, pt.size = 0.5)
FeaturePlot(amkl_current_test, features = c("HLF", "ERG", "RUNX1"), ncol = 3, pt.size = 0.5)

cells_to_highlight <- list(WhichCells(amkl_current, expression = Treatment == 'MLN0.5uM'))
cols_highlight = c("purple")
p1_exp_MLN <- DimPlot(amkl_current, cells.highlight= cells_to_highlight,
                    cols.highlight = cols_highlight, cols= "grey",
                    label = TRUE, label.size = 1, repel = TRUE)
p1_exp_MLN
cells_to_highlight <- list(WhichCells(amkl_current, expression = Treatment == 'NT'))
cols_highlight = c("purple")
p1_exp_NT <- DimPlot(amkl_current, cells.highlight= cells_to_highlight,
                     cols.highlight = cols_highlight, cols= "grey",
                     label = TRUE, label.size = 1, repel = TRUE)
p1_exp_NT
cells_to_highlight <- list(WhichCells(amkl_current, expression = Treatment == 'diMF5uM'))
cols_highlight = c("purple")
p1_exp_diMF5uM <- DimPlot(amkl_current, cells.highlight= cells_to_highlight,
                     cols.highlight = cols_highlight, cols= "grey",
                     label = TRUE, label.size = 1, repel = TRUE)
p1_exp_diMF5uM

# Save FeaturePlot figures:
for (gene in c("HLF", "GATA3", "GATA2", "TFRC",
               "CRHBP", "HOPX", "MLLT3", "HBA2",
               "PBX1", "PLEK", "PF4", "ITGA2B",
               "HBB", "HBD", "UBE2C", "TOP2A",
               "YY1", "ETS1", "GATA1", "CD38")) {
  temp_plot <- FeaturePlot(amkl_current, features = gene)
  ggsave(paste0("FeaturePlot_for_proposal_", gene, ".jpg"))
}


SaveH5Seurat(amkl_current, filename = "amkl_current.h5Seurat")
Connect("amkl_current.h5Seurat")
Convert("amkl_current.h5Seurat", dest = "h5ad")

SaveH5Seurat(amkl_data, filename = "amkl_data.h5Seurat")
Connect("amkl_data.h5Seurat")
Convert("amkl_data.h5Seurat", dest = "h5ad")

# General Azimuth stuff:
# TODO: Exclude cell types with too few cells from the plot (e.g MAIT)
# TODO: Add cell type names to legend.
# TODO: Compare list of cell barcodes in each cluster of interest between Azimuth
#       and my previous analysis with manual classifications.
# TODO: Generate plots that highlight the specific cells that differed between
#       the two analyses.
# TODO: Read and process the ME1 cell line Pimanda data in this pipeline!

available_data <- AvailableData()
available_data[grep("Azimuth", available_data[, 3]), 1:3]
options(timeout = 1000)
InstallData("bonemarrowref.SeuratData")

# Run the Azimuth query on our data:
bm_merged <- RunAzimuth(query = amkl_current_test, reference = "bonemarrowref")
bm_merged <- RunAzimuth(query = amkl_data, reference = "bonemarrowref")
bm_merged$Treatment <- Idents(bm_merged)
# In G1 only:
bm_merged_G1 <- RunAzimuth(query = amkl_current_G1, reference = "bonemarrowref")
bm_merged_G1$Treatment <- Idents(bm_merged_G1)


# Plot the clustering projected on the reference data UMAP:

p1_ref_treatment <- DimPlot(bm_merged, reduction = "ref.umap", group.by = "Treatment", 
                            label = TRUE, label.size = 3, repel = TRUE)
p1_ref_treatment

p1_ref_celltype <- DimPlot(bm_merged, reduction = "ref.umap", group.by = "predicted.celltype.l2",
                           label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend()
p1_ref_celltype

cells_to_highlight <- list(WhichCells(bm_merged, expression = Treatment == 'diMF5uM'))
cols_highlight = c("purple")
cells_to_highlight <- list(WhichCells(bm_merged, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'Early Eryth'))
cols_highlight = c("red" ,"purple", "orange4", "green", "blue4")
# subset(bm_merged, subset = (Treatment == "diMF5uM") & (Phase == "G1"))
p1_merged <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
                    cells.highlight= cells_to_highlight,
                    cols.highlight = cols_highlight, cols= "grey",
                   label = FALSE, label.size = 1, repel = TRUE, sizes.highlight = pointsize) +
  scale_color_manual(labels=c('Other', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("grey", "red" ,"purple", "orange", "green", "blue4"))
p1_merged_G1 <- DimPlot(bm_merged_G1, group.by = "predicted.celltype.l2", 
                    cells.highlight= cells_to_highlight,
                    cols.highlight = cols_highlight, cols= "grey",
                    label = FALSE, label.size = 1, repel = TRUE, sizes.highlight = pointsize) +
  scale_color_manual(labels=c('Other', 'Early Eryth', 'EMP', 'Prog Mk', 'LMPP', 'HSC'),
                     values=c("grey", "red" ,"purple", "orange", "green", "blue4"))

bm_merged.markers.HSC <- FindMarkers(object = bm_merged, 
                                 only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25,
                                 ident.1 = 'HSC', group.by = 'predicted.celltype.l2')
bm_merged.markers.HSC <- bm_merged.markers.HSC %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
bm_merged.mostDiffMarkersmerged.HSC <- bm_merged.markers.HSC %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
bm_merged.mostAltDiffMarkersmerged.HSC <- bm_merged.markers.HSC %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)
# , 
# pt.size = c(pointsize, pointsize, pointsize, pointsize, pointsize, pointsize)
dittoBarPlot(
  object = subset(bm_merged, subset = (Treatment == "diMF5uM")),
  var = "predicted.celltype.l2",
  group.by = "RNA_snn_res.0.45") +
  labs(title = "Cell type similarity distribution by Cluster",
       subtitle="All phases") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())
FeaturePlot(subset(bm_merged, subset = (Treatment == "diMF5uM")), features = c("NCAM1"), pt.size = pointsize)
VlnPlot(subset(bm_merged, subset = (Treatment == "diMF5uM") & (Phase == "G1")), add.noise = TRUE,
        features = "FAM214A", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")

# G1 Only:
p1_ref_treatment_G1 <- DimPlot(bm_merged_G1, reduction = "ref.umap", group.by = "Treatment", 
                            label = TRUE, label.size = 3, repel = TRUE)
p1_ref_treatment_G1

p1_ref_celltype_G1 <- DimPlot(bm_merged_G1, reduction = "ref.umap", group.by = "predicted.celltype.l2",
                           label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend()
p1_ref_celltype_G1

FeaturePlot(bm_merged_G1, features = c("FLT3"))
VlnPlot(bm_merged_G1, features = c("FLT3"))
VlnPlot(bm_merged_G1, features = "FLT3", split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")

cells_to_highlight <- list(WhichCells(bm_merged_G1, expression = Treatment == 'NT'))
cells_to_highlight <- list(WhichCells(bm_merged_G1, expression = Treatment == 'diMF5uM'))
cells_to_highlight <- list(WhichCells(bm_merged_G1, expression = Treatment == 'MLN0.5uM'))
cols_highlight = c("purple")
p1_exp_1_G1 <- DimPlot(bm_merged_G1, group.by = "predicted.celltype.l2",
                       reduction = "ref.umap",
                    cells.highlight= cells_to_highlight,
                    cols.highlight = cols_highlight, cols= "grey",
                    label = TRUE, label.size = 1, repel = TRUE)+ 
                    labs(title="Highlighted Sample: diMF5uM",
                    subtitle="")

# Markers by cell type annotation in G1:
bm_merged_G1.markers.HSC <- FindMarkers(object = bm_merged_G1, 
                                 only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25,
                                 ident.1 = 'HSC', group.by = 'predicted.celltype.l2')
bm_merged_G1.markers.HSC <- bm_merged_G1.markers.HSC %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
bm_merged_G1.mostDiffMarkersmerged.HSC <- bm_merged_G1.markers.HSC %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
bm_merged_G1.mostAltDiffMarkersmerged.HSC <- bm_merged_G1.markers.HSC %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)

bm_merged_G1.markers.ProgMk <- FindMarkers(object = bm_merged_G1, 
                                    only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                                    ident.1 = 'Prog Mk', group.by = 'predicted.celltype.l2')
bm_merged_G1.markers.ProgMk <- bm_merged_G1.markers.ProgMk %>% 
  mutate(pct_ratio = if_else(pct.2 == 0, pct.1, pct.1/pct.2))
bm_merged_G1.mostDiffMarkersmerged.ProgMk <- bm_merged_G1.markers.ProgMk %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
bm_merged_G1.mostAltDiffMarkersmerged.ProgMk <- bm_merged_G1.markers.ProgMk %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = pct_ratio)

# Cell type vs. Treatment G1:
dittoBarPlot(
  object = bm_merged_G1,
  var = "predicted.celltype.l2",
  group.by = "Treatment") +
  labs(title = "Cell type similarity distribution by treatment",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

dittoBarPlot(
  object = bm_merged_G1,
  var = "Treatment",
  group.by = "predicted.celltype.l2",
  color.panel = c("lightgreen", "tomato3", "blue4", "grey79")) +
  labs(title = "Treatment distribution by cell type similarity",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size = 12))

dittoBarPlot(
  object = bm_merged_G1,
  var = "predicted.celltype.l2",
  group.by = "RNA_snn_res.0.45") +
  labs(title = "Cell type similarity distribution by Cluster",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

dittoBarPlot(
  object = bm_merged_G1,
  var = "RNA_snn_res.0.45",
  group.by = "predicted.celltype.l2") +
  labs(title = "Cluster distribution by cell type similarity",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

dittoBarPlot(
  object = bm_merged_G1,
  var = "RNA_snn_res.0.45",
  group.by = "Treatment") +
  labs(title = "Cluster distribution by Treatment",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

dittoBarPlot(
  object = bm_merged_G1,
  var = "Treatment",
  group.by = "RNA_snn_res.0.45",
  color.panel = c("tomato3", "blue4")) +
  labs(title = "Treatment distribution by cluster",
       subtitle="G0/G1") +
  theme(plot.title = element_text(size = 20,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size = 12))

cells_to_highlight <- list(WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC' & Treatment == 'NT' & predicted.celltype.l2.score > 0.42),
                           WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC' & Treatment == 'diMF0.3uM' & predicted.celltype.l2.score > 0.42),
                           WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC' & Treatment == 'diMF5uM' & predicted.celltype.l2.score > 0.42),
                           WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC' & Treatment == 'MLN0.5uM' & predicted.celltype.l2.score > 0.42))
cols_highlight = c("blue4", "tomato3", "lightgreen", "cyan3")
p1_exp_1_G1_t <- DimPlot(bm_merged_G1, group.by = "Treatment",
                        reduction = "umap", pt.size = 1, sizes.highlight = 2,
                        cells.highlight= cells_to_highlight,
                        cols.highlight = cols_highlight, cols= "grey",
                        label = FALSE, label.size = 1, repel = TRUE)+ 
                        labs(title="Highlighted Sample: Annotated as HSC by Azimuth",
                        subtitle="HSC-like cells grouped and colored by treatment\nG0/G1 only",
                        x="UMAP", y="") +
  scale_color_manual(labels=c('Not HSC', 'MLN8237 (0.5uM)', 'diMF (5uM)', 'diMF (0.3uM)', 'N.T'),
                     values=c("grey", "blue4", "tomato3", "lightgreen", "cyan3")) +
  theme(plot.subtitle=element_text(hjust=0.5),
        axis.text.x=element_blank(), 
        axis.ticks.x=element_blank(), 
        axis.text.y=element_blank(), 
        axis.ticks.y=element_blank())

cells_to_highlight <- list(WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC' & Treatment == 'diMF0.3uM'))
cols_highlight = c("purple")
p1_exp_1_G1_t <- DimPlot(bm_merged_G1, group.by = "Treatment",
                         reduction = "umap",
                         cells.highlight= cells_to_highlight,
                         cols.highlight = cols_highlight, cols= "grey",
                         label = TRUE, label.size = 1, repel = TRUE)+ 
                         labs(title="Highlighted Sample: HSC (Azimuth)",
                         subtitle="")

FeaturePlot(bm_merged_G1, features = c("predicted.celltype.l2.score"),
            cells = WhichCells(bm_merged_G1, expression = predicted.celltype.l2 == 'HSC'),
            pt.size = 2)
FeaturePlot(bm_merged, features = c("predicted.celltype.l2.score"),
            cells = WhichCells(bm_merged, expression = predicted.celltype.l2 == 'HSC'),
            pt.size = 2)

FeaturePlot(bm_merged, features = c("Phase"),
            pt.size = 2)

# Cell types found and number of cells in each type:
sort(table(bm_merged$predicted.celltype.l2), decreasing = TRUE)
sort(table(bm_merged_G1$predicted.celltype.l2), decreasing = TRUE)

# FeaturePlot:
bm_merged_G1 <- NormalizeData(bm_merged_G1)
FeaturePlot(bm_merged_G1, features = c("SIVA1"), pt.size = pointsize)
FeaturePlot(bm_merged, features = c("HLF"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("HLF"), pt.size = pointsize)
FeaturePlot(bm_merged, features = c("GATA3"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("GATA3"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("PTPRK"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")

FeaturePlot(bm_merged_G1, features = c("ANK2"), pt.size = pointsize) # 0, 5 diMFres
VlnPlot(bm_merged_G1, features = c("ANK2"))
VlnPlot(bm_merged_G1, features = c("ANK2"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("ANK2"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("TIAM1"), pt.size = pointsize) # Marker for diMFres cells
FeaturePlot(bm_merged_G1, features = c("BRCA1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("BRCA1"))
FeaturePlot(bm_merged_G1, features = c("MGST1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("BRCA1"))
FeaturePlot(bm_merged_G1, features = c("HTR7"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("RGS6"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CASK"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("SYNDIG1"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("GLIPR1"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("LAIR1"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("GPRIN3"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("PTPRK"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("KCNIP1"), pt.size = pointsize) # 0, 1, 3
FeaturePlot(bm_merged_G1, features = c("CD180"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD47"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD48"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD52"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD53"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD63"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("CD63"))
VlnPlot(bm_merged_G1, features = c("CD63"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("CD63"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("CD74"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("SOS1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("SOS1"))
FeaturePlot(bm_merged_G1, features = c("FTX"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("ANXA1"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CLIC1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("CLIC1"))
FeaturePlot(bm_merged_G1, features = c("KCNQ5"), pt.size = pointsize) # NEG 2
VlnPlot(bm_merged_G1, features = c("KCNQ5"))
FeaturePlot(bm_merged_G1, features = c("SOS1"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("FGF13"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("FABP5"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("FABP5"))
FeaturePlot(bm_merged_G1, features = c("LRP8"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("LRP8"))
FeaturePlot(bm_merged_G1, features = c("CD3D"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("CD3D"))
VlnPlot(bm_merged_G1, features = c("CD3D"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("ALCAM"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("ALCAM"))
VlnPlot(bm_merged_G1, features = c("ALCAM"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("ALCAM"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("NCAM1"), pt.size = pointsize) # 0,1,4 "HSC like"
VlnPlot(bm_merged_G1, features = c("NCAM1"))
VlnPlot(bm_merged_G1, features = c("NCAM1"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("NCAM1"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("ICAM3"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("ICAM3"))
FeaturePlot(bm_merged, features = c("FLT3"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("FLT3"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("FLT3"))
FeaturePlot(bm_merged_G1, features = c("CD24"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD33"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("CD34"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("ITGA2B"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("ITGB3"), pt.size = pointsize)
FeaturePlot(bm_merged_G1, features = c("MDGA2"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("MDGA2"))
FeaturePlot(bm_merged_G1, features = c("CD109"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("CD109"))
FeaturePlot(bm_merged_G1, features = c("DLG2"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("DLG2"))
FeaturePlot(bm_merged_G1, features = c("ERG"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("ERG"))
FeaturePlot(bm_merged_G1, features = c("ERG"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("ERG"))
VlnPlot(bm_merged_G1, features = "ERG", split.by = "Treatment", group.by = "Treatment")
FeaturePlot(bm_merged_G1, features = c("VLDLR-AS1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("VLDLR-AS1"))
VlnPlot(bm_merged_G1, features = c("VLDLR-AS1"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("VLDLR-AS1"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("ASS1"), pt.size = pointsize) # 0, 2 diMFres
VlnPlot(bm_merged_G1, features = c("ASS1"))
VlnPlot(bm_merged_G1, features = c("ASS1"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("ASS1"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("SPIRE1"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("SPIRE1"))
VlnPlot(bm_merged_G1, features = c("SPIRE1"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("SPIRE1"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("FAM214A"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("FAM214A"))
VlnPlot(bm_merged_G1, features = c("FAM214A"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("FAM214A"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("OSBPL6"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("OSBPL6"))
VlnPlot(bm_merged_G1, features = c("OSBPL6"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("OSBPL6"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")
FeaturePlot(bm_merged_G1, features = c("SPINK2"), pt.size = pointsize)
VlnPlot(bm_merged_G1, features = c("OSBPL6"))
VlnPlot(bm_merged_G1, features = c("OSBPL6"), split.by = "Treatment", group.by = "Treatment")
VlnPlot(bm_merged_G1, features = c("OSBPL6"), split.by = "predicted.celltype.l2", group.by = "predicted.celltype.l2")


FeaturePlot(bm_merged, features = c("AVP", "CRHBP", "MLLT3", "GATA1"))
FeaturePlot(bm_merged, features = c("AURKA", "AURKB", "AURKC", "ROCK2"))
FeaturePlot(bm_merged, features = c("HLF", "ITGB3", "ERG", "PF4"))
FeaturePlot(bm_merged, features = c("HLF", "GATA3", "TOP2A", "FLT3"))
FeaturePlot(bm_merged, features = c("GATA2", "RUNX1", "ERG", "FLI1"))
FeaturePlot(bm_merged, features = c("TP53", "CD47", "DNMT3A", "NRAS"))
p1_exp <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
                  # cells.highlight= cells_to_highlight,
                  # cols.highlight = cols_highlight, cols= "grey",
                  label = TRUE, label.size = 3, repel = TRUE)
p1_exp

cells_to_highlight <- list(WhichCells(bm_merged, expression = Sample == 'AML328'))
cols_highlight = c("purple")
p1_exp <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
                  cells.highlight= cells_to_highlight,
                  cols.highlight = cols_highlight, cols= "grey",
                  label = TRUE, label.size = 3, repel = TRUE)

# Highlight only one cluster manually:
cells_to_highlight <- list(WhichCells(bm_merged, expression = Sample == 'AML328'))
cols_highlight = c("purple")
p1_exp <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
                  cells.highlight= cells_to_highlight,
                  cols.highlight = cols_highlight, cols= "grey",
                  label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend() + labs(title="Highlighted Sample: AML328",
                    subtitle="From Van-Galen et al. 2019.\n
                    Bears some genotypic similarities to ELF-153\n
                    (DNMT3A, TP53, FLT3)")
FeaturePlot(bm_merged, features = c("CD47"),
            cells = WhichCells(bm_merged, expression = Sample == 'AML328'))
p2_exp <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
                  cells.highlight= list(WhichCells(bm_merged, expression = Sample == 'AML916')),
                  cols.highlight = cols_highlight, cols= "grey",
                  label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend() + labs(title="Highlighted Sample: AML916",
                    subtitle="From Van-Galen et al. 2019.\n
                    Bears some genotypic similarities to ELF-153\n
                    (DNMT3A, TP53, FLT3)")
FeaturePlot(bm_merged, features = c("CD47"),
            cells = WhichCells(bm_merged, expression = Sample == 'AML916'))

# Highlight only one cluster manually (HSC):
cells_to_highlight <- list(WhichCells(bm_merged, expression = predicted.celltype.l2 == 'HSC'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'LMPP'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'GMP'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'Prog Mk'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'EMP'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'BaEoMa'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'Early Eryth'),
                           WhichCells(bm_merged, expression = predicted.celltype.l2 == 'Late Eryth'))
cols_highlight = c("purple", "red" ,"yellow", "orange", "darkred", "green", "cyan", "blue")
p1_exp <- DimPlot(bm_merged, group.by = "predicted.celltype.l2", 
              cells.highlight= cells_to_highlight,
              cols.highlight = cols_highlight, cols= "grey",
              label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend()

dittoBarPlot(
  object = amkl_current,
  scale = "count",
  var = "Treatment",
  group.by = "Treatment") +
  labs(title = paste0("Number of cells per treatment", current_tag)) +
  theme(plot.title = element_text(size = 26,
                                  hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        legend.text = element_text(size = 20))

# highlight(bm_merged, clusters = "HSC", cells = NULL, reduction = "umap",
#           original_colours = NULL, default_colour = "gray90",
#           label_all = FALSE, label = TRUE)