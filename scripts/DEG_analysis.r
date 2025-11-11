# Borbinha, et al. - zebrafish lactylation
# Code for DEG analysis
#
#   Daniel Ribeiro, 2025
#

#######
# Libraries
#######
library(edgeR)
library(R.utils)      # For printf function
library(rstudioapi)   # Set WD
# Zebrafish annotation package for gene identifier conversion
library(org.Dr.eg.db)
library(openxlsx)     # For XLSX handling
library(ggrepel)      # GeomLabelRepel
library(tidyverse)    # tidyverse

# Set WD
isRStudio <- Sys.getenv("RSTUDIO") == "1"
if (isRStudio)
{
  setwd(getSrcDirectory(function() { })[1])
} else
{
  argv = commandArgs(trailingOnly = FALSE)
  base_dir = dirname(substring(argv[grep("--file=", argv)], 8))
  setwd(base_dir)
}
print("WD:")
print(getwd())
options(Ncpus = parallel::detectCores())
options(setWidthOnResize = TRUE)

# Paths
in_path = "../input"
out_path = "../output"
# Files
counts = "zebrafish_lactylation_raw_counts.txt"
batch = "batch_levels.tsv"
# Create directories
dest = sprintf("%s/preprocess", out_path)
if (!dir.exists(dest)) dir.create(dest, recursive = TRUE)
dest = sprintf("%s/plots", out_path)
if (!dir.exists(dest)) dir.create(dest, recursive = TRUE)
dest = sprintf("%s/tables", out_path)
if (!dir.exists(dest)) dir.create(dest, recursive = TRUE)

# Read tables
print("Read tables")
counts = read.csv(sprintf("%s/%s", in_path, counts), header = TRUE, sep = '\t', stringsAsFactors = FALSE)
batch = read.csv(sprintf("%s/%s", in_path, batch), header = FALSE, sep = '\t', stringsAsFactors = FALSE)

# Rename rows with Ensembl.IDs
rownames(counts) = counts$Ensembl.ID
counts = counts[, c(2: ncol(counts))]
printf("Counts table:\n")
print(head(counts))
printf("Batch table:\n")
print(batch)

#q(save = 'no')


######
# Preprocessing
######
print("Preprocess data...")
# Create DGEList object
d0 = DGEList(counts)
# Calculate normalizing factors
d0 = calcNormFactors(d0)
# Filter low-expressed genes
cutoff = 0.3     # Chosen after testing several cutoffs
drop = which(apply(cpm(d0), 1, max) < cutoff)
d = d0[-drop, ]  # Genes after filter
dim(d)
norm_counts = as.data.frame(cpm(d))
write.table(colnames(counts), file = sprintf("%s/%s", out_path, "batch_levels_found.txt"), row.names = F, col.names = F, sep = "\t", quote = F)

# Get experiment data
snames = colnames(counts)

# Extract substrings 
fin_cut = substr(snames, 1, 4)
# Make combinations of fin_cut
group = interaction(fin_cut, drop = T)
print(group)


# Multidimensional scaling (MDS) plot (PCA is a method of doing MDS)
dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "MDS_", cutoff, ".pdf")
pdf(dest)
plotMDS(d, col = as.numeric(group))
dev.off()
# TIFF version
dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "MDS_", cutoff, ".tiff")
tiff(dest, width = 2000, height = 2000, res = 300)
par(mar = c(5, 4, 2, 2))
plotMDS(d, col = as.numeric(group))
dev.off()


######
# Voom transformation and calculation of variance
######
print("Voom transformation...")
# Batch representing different biological replicates
batch_fish = factor(batch$V2)

# Make model matrix -> Specify the model to be fitted
# This mm does not correct for batch effect (some batch effect may be evident in the MDS plot)
mm = model.matrix(~0 + group)
# Do MMs to correct for batch
mm_b = model.matrix(~0 + group + batch_fish)


# Voom
# The script should be run multiple time until this section to test several cutoffs
dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "voom_", cutoff, ".pdf")
pdf(dest, title = sprintf("%s%s", "voom_", cutoff))
y = voom(d, mm, plot = T)
title(sub = sprintf("%s%s%s", "voom_", cutoff, "_nobatch"))
y_batch = voom(d, mm_b, plot = T)
title(sub = sprintf("%s%s%s", "voom_", cutoff, "_batch"))
dev.off()
# TIFF version
dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "voom_nobatch_", cutoff, ".tiff")
tiff(dest, title = sprintf("%s%s", "voom_", cutoff), width = 2000, height = 2000, res = 300)
par(mar = c(5, 4, 2, 2))
y = voom(d, mm, plot = T)
title(sub = sprintf("%s%s%s", "voom_", cutoff, "_nobatch"))
dev.off()
dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "voom_batch_", cutoff, ".tiff")
tiff(dest, title = sprintf("%s%s", "voom_", cutoff), width = 2000, height = 2000, res = 300)
par(mar = c(5, 4, 2, 2))
y_batch = voom(d, mm_b, plot = T)
title(sub = sprintf("%s%s%s", "voom_", cutoff, "_batch"))
dev.off()

# Just to see batch correction in PCA. Do not use in Limma
y_batch = voom(d, mm, plot = F, save.plot = F)
y_batch$E = removeBatchEffect(y_batch$E,
                              batch = batch_fish,
                              design = mm)

#quit(save = 'no')

# Test for batch vs no batch correction
y_list = list(y, y_batch)
names(y_list) = c("y_nobatch", "y_batch")


######
# PCA
######
print("Plot PCA...")
# Use EList produced by voom as input for PCA (y$E)
# prcom -> principal component analysis ($x has the PC values)
# t -> transpose matrix (PCA needs genes as columns)
for (i in 1:length(y_list))
{
  pca_analysis = prcomp(t(y_list[[i]]$E), scale. = T)
  pca = as.data.frame(pca_analysis$x)
  summary(pca_analysis)   # Get proportion of variance
  # PC1 vs PC2
  xlab = paste0("PC1 (", summary(pca_analysis)$importance["Proportion of Variance", "PC1"] * 100, "%)")   # Build x-axis label
  ylab = paste0("PC2 (", summary(pca_analysis)$importance["Proportion of Variance", "PC2"] * 100, "%)")   # Build y-axis label
  dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "PCA_voom_scaled ",  names(y_list)[i], ".pdf")
  pdf(dest)
  plot(PC2 ~ PC1, data = pca, pch = 19, col = group, main = paste0("voom_scaled ", names(y_list)[i]), 
       xlab = xlab, ylab = ylab)  # Plot PCA
  name.labels = substr(rownames(y_list[[i]]$targets), 0, nchar(rownames(y_list[[i]]$targets)))  # Name dots
  text(pca$PC1, pca$PC2, labels = name.labels, cex = 0.7, pos = 3)  # Position dot labels
  # PC2 vs PC3
  xlab = paste0("PC2 (", summary(pca_analysis)$importance["Proportion of Variance", "PC2"] * 100, "%)")   # Build x-axis label
  ylab = paste0("PC3 (", summary(pca_analysis)$importance["Proportion of Variance", "PC3"] * 100, "%)")   # Build y-axis label
  dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "PCA_voom_scaled ",  names(y_list)[i], ".pdf")
  plot(PC3 ~ PC2, data = pca, pch = 19, col = group, main = paste0("voom_scaled ", names(y_list)[i]), 
       xlab = xlab, ylab = ylab)  # Plot PCA
  name.labels = substr(rownames(y_list[[i]]$targets), 0, nchar(rownames(y_list[[i]]$targets)))  # Name dots
  text(pca$PC2, pca$PC3, labels = name.labels, cex = 0.7, pos = 3)  # Position dot labels
  # PC1 vs PC3
  xlab = paste0("PC1 (", summary(pca_analysis)$importance["Proportion of Variance", "PC1"] * 100, "%)")   # Build x-axis label
  ylab = paste0("PC3 (", summary(pca_analysis)$importance["Proportion of Variance", "PC3"] * 100, "%)")   # Build y-axis label
  plot(PC3 ~ PC1, data = pca, pch = 19, col = group, main = paste0("voom_scaled ", names(y_list)[i]), 
       xlab = xlab, ylab = ylab)  # Plot PCA
  name.labels = substr(rownames(y_list[[i]]$targets), 0, nchar(rownames(y_list[[i]]$targets)))  # Name dots
  text(pca$PC1, pca$PC3, labels = name.labels, cex = 0.7, pos = 3)  # Position dot labels
  dev.off()
  # TIFF version
  xlab = paste0("PC1 (", summary(pca_analysis)$importance["Proportion of Variance", "PC1"] * 100, "%)")   # Build x-axis label
  ylab = paste0("PC2 (", summary(pca_analysis)$importance["Proportion of Variance", "PC2"] * 100, "%)")   # Build y-axis label
  dest = sprintf("%s/%s/%s%s%s", out_path, "preprocess", "PCA_voom_scaled ",  names(y_list)[i], ".tiff")
  tiff(dest, width = 2000, height = 2000, res = 300)
  par(mar = c(5, 4, 2, 2))
  plot(PC2 ~ PC1, data = pca, pch = 19, col = group, main = paste0("voom_scaled ", names(y_list)[i]), 
       xlab = xlab, ylab = ylab)  # Plot PCA
  name.labels = substr(rownames(y_list[[i]]$targets), 0, nchar(rownames(y_list[[i]]$targets)))  # Name dots
  text(pca$PC1, pca$PC2, labels = name.labels, cex = 0.7, pos = 3)  # Position dot labels
  dev.off()
}

#quit(save = 'no')


#### After testing BATCH correction, it was found better
# Re calculate with batch correction for lmFit
mm = mm_b
y = voom(d, mm, plot = T)


######
# Fitting linear models in limma
######
print("Fit linear models with limma...")
# lmFit fits a linear model using weighted least squares
fit = lmFit(y, mm)
# Comparisons between groups (Log2FC) are defined by contrasts
cont_GLLO.DMSO = makeContrasts(groupGLLO - groupDMSO, levels = colnames(coef(fit)))   # GLLO vs DMSO

# Put contrasts in a list
contrasts_list = list(cont_GLLO.DMSO)
names(contrasts_list) = c("GLLO.DMSO")

# Estimate contrasts for each gene
temp_list = list()
for (i in 1:length(contrasts_list))
{
  temp_list[[names(contrasts_list)[i]]] = contrasts.fit(fit, contrasts_list[[i]])
}

# Perform empirical Bayes smoothing of standard errors
for (i in 1:length(temp_list))
{
  temp_list[[names(temp_list)[i]]] = eBayes(temp_list[[i]])
}

# See most significant genes
top_tables = list()
for (i in 1:length(temp_list))
{
  top_tables[[names(temp_list)[i]]] = topTable(temp_list[[i]], sort.by = "P", n = Inf)
}
names(top_tables) = c("GLLO.DMSO")

# Calculate how many genes are DE by adj.P.Val (<0.05)
for (i in 1:length(top_tables))
{
  print(paste0("DEGs in ", names(top_tables)[i], " (adj.p.val): ", length(which(top_tables[[i]]$adj.P.Val < 0.05))))
  print(paste0("DEGs in ", names(top_tables)[i], " (b-stat): ", length(which(top_tables[[i]]$B > 0.0))))
}


######
#Output
######
# Load database org.Dr.eg.db to convert ensemblID <-> GeneName
# Map Ensembl Ids to Gene Symbols
print("Map Ensembl Ids to Gene Symbols")
for (i in 1:length(top_tables))
{
  #Make gene names from row names
  top_tables[[i]]$Ensembl.ID = rownames(top_tables[[i]])
  #Convert Ensembl IDs into gene symbols and names
  mapped_ids = data.frame(Gene.symbol = mapIds(org.Dr.eg.db, 
                                              top_tables[[i]]$Ensembl.ID, 
                                              keytype = "ENSEMBL", 
                                              column = "SYMBOL", 
                                              multiVals = "first"), 
                          Gene.name   = mapIds(org.Dr.eg.db, 
                                              top_tables[[i]]$Ensembl.ID, 
                                              keytype = "ENSEMBL", 
                                              column = "GENENAME", 
                                              multiVals = "first"))
  mapped_ids$Ensembl.ID = rownames(mapped_ids)
  top_tables[[i]]$Gene.Symbol = mapped_ids$Gene.symbol[match(rownames(top_tables[[i]]), mapped_ids$Ensembl.ID)]
  top_tables[[i]]$Gene.Name = mapped_ids$Gene.name[match(rownames(top_tables[[i]]), mapped_ids$Ensembl.ID)]
  #Rename unmatched 
  unmatched = which(is.na(top_tables[[i]]$Gene.Symbol))
  for (j in 1:length(unmatched))
  {
    top_tables[[i]]$Gene.Symbol[unmatched[j]] = ""
    top_tables[[i]]$Gene.Name[unmatched[j]] = ""
  }
  #Moves Gene and Ensemble columns to the beginning
  top_tables[[i]] = top_tables[[i]][, c("Ensembl.ID", "Gene.Symbol", names(top_tables[[i]])[1:6], "Gene.Name")] 
}
#Repeat for norm_counts and voom_norm_counts
norm_counts$Ensembl.ID = rownames(norm_counts)
mapped_ids = data.frame(Gene.symbol = mapIds(org.Dr.eg.db, 
                                             norm_counts$Ensembl.ID, 
                                             keytype = "ENSEMBL", 
                                             column = "SYMBOL", 
                                             multiVals = "first"),
                        Gene.name   = mapIds(org.Dr.eg.db, 
                                             norm_counts$Ensembl.ID, 
                                             keytype = "ENSEMBL", 
                                             column = "GENENAME", 
                                             multiVals = "first"))
mapped_ids$Ensembl.ID = rownames(mapped_ids)
norm_counts$Gene.Symbol = mapped_ids$Gene.symbol[match(rownames(norm_counts), mapped_ids$Ensembl.ID)]
norm_counts$Gene.Name = mapped_ids$Gene.name[match(rownames(norm_counts), mapped_ids$Ensembl.ID)]
# Rename unmatched 
unmatched = which(is.na(norm_counts$Gene.Symbol))
for (j in 1:length(unmatched))
{
  norm_counts$Gene.Symbol[unmatched[j]] = ""
  norm_counts$Gene.Name[unmatched[j]] = ""
}
norm_counts = norm_counts[, c("Ensembl.ID", "Gene.Symbol", colnames(norm_counts)[1:(ncol(norm_counts) - 3)], "Gene.Name")]

# Generate histograms with FC distributions
print("Generate histograms with FC distributions")
dest = sprintf("%s/%s/%s", out_path, "preprocess", "LogFC_dist.pdf")
pdf(dest, title = "LogFC_dist.pdf")
for (i in 1:length(top_tables))
{
  hist(top_tables[[i]]$logFC, pch = 20, breaks = 100, prob = TRUE, 
       xlab = "LogFC", main = paste0("FC distribution ", names(top_tables[i])))
}
dev.off()
# TIFF version
for (i in 1:length(top_tables))
{
  dest = sprintf("%s/%s/%s_%s", out_path, "preprocess", names(top_tables[i]), "LogFC_dist.tiff")
  tiff(dest, title = sprintf("%s_%s", names(top_tables[i]), "LogFC_dist.pdf"), width = 2000, height = 2000, res = 300)
  hist(top_tables[[i]]$logFC, pch = 20, breaks = 100, prob = TRUE, 
       xlab = "LogFC", main = paste0("FC distribution ", names(top_tables[i])))
  dev.off()
}


# Generate volcano plots for data
print("Generate volcano plots for data")
# Volcano plot with B-statistic. Line >0
dest = sprintf("%s/%s/%s", out_path, "plots", "Volcano_plot_bstat_highlighted.pdf")
pdf(dest)
cutoff_FC = log2(1.5)
cutoff_B = 0.0
for (i in 1:length(top_tables))
{
  #To color by groups
  #Create new categorical column
  top_tables[[i]] = top_tables[[i]] %>%
    mutate(gene_type = case_when(logFC >= log2(1.5) & B > 0.0 ~ "up",
                                 logFC <= log2(1 / 1.5) & B > 0.0 ~ "down",
                                 TRUE ~ "ns"))
  # Highlight specific genes
  name.labels = c("cdca7a", "bcl11bb", "nkd2b", "saa", "mfap4.12", "col9a3", "mmp30",
                  "tgm5l", "mboat1", "plpp1a", "acsl4b") 
  #Define aesthetics
  cols = c("up" = "#ffad73", "down" = "#26b3ff", "ns" = "grey") 
  sizes = c("up" = 2, "down" = 2, "ns" = 1) 
  alphas = c("up" = 1, "down" = 1, "ns" = 0.5)
  
    #Layer more subplots
  sig_genes = top_tables[[i]]  %>%
    filter(Gene.Symbol %in% name.labels)
    # Temporarily replace Gene.Symbol by Ensembl.ID in case it is NA or ""
  sig_genes$Ensembl.ID = ifelse(is.na(sig_genes$Gene.Symbol) | sig_genes$Gene.Symbol == "", 
                                sig_genes$Ensembl.ID, 
                                sig_genes$Gene.Symbol)
  #Draw plot
  vol_plot = top_tables[[i]] %>%
    ggplot(aes(x = logFC,
               y = B)) +
    geom_point(aes(colour = gene_type), 
                   alpha = 0.8, 
                   shape = 16,
                   size = 2) + 
    geom_point(data = sig_genes,
               shape = 21,
               size = 2, 
               fill = "firebrick", 
               colour = "black") +
    geom_hline(yintercept = cutoff_B,
               linetype = "dashed",
               linewidth = 0.25) +
    geom_vline(xintercept = c(log2(1 / 1.5), log2(1.5)),
               linetype = "dashed",
               linewidth = 0.25) +
    geom_label_repel(data = sig_genes,  # Add labels last to appear as the top layer  
                     aes(label = Ensembl.ID),
                     size = 2.5,
                     segment.colour = "black",
                     force = 3,
                     nudge_y = 1.5,
                     alpha = 0.75,
                     fill = "white") +
    scale_colour_manual(values = cols) + 
    scale_x_continuous(breaks = c(seq(-6, 6, 2)), # Modify x-axis tick intervals    
                       limits = c(-6, 6)) +
    scale_y_continuous(breaks = c(seq(-6, 6, 1)), # Modify y-axis tick intervals    
                       limits = c(-6, 6)) +
    #guides(gene_type = FALSE, alpha = FALSE, size = FALSE, fill = FALSE) +   #  Remove legends
    #guides(gene_type = "none", alpha = "none", size = "none", fill = "none") +   #  Remove legends
    labs(title = sprintf("%s %s%s%s", "Volcano plot",
                         strsplit(names(top_tables[i]), fixed = T, ".")[[1]][1], " vs ", strsplit(names(top_tables[i]), fixed = T, ".")[[1]][2]),
         x = "log2FC",
         y = "B statistic",
         colour = "Expression \nchange") +
    theme_bw() + # Select theme with a white background  
    theme(panel.border = element_rect(colour = "black", fill = NA, size = 0.5),    
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          plot.title = element_text(hjust = 0.5)) 
  
  print(vol_plot)
}
dev.off()
# TIFF version
for (i in 1:length(top_tables))
{
  dest = sprintf("%s/%s/%s_%s%s", out_path, "plots", "Volcano_plot_bstat_highlighted", names(top_tables[i]), ".tiff")
  tiff(dest, width = 2000, height = 2000, res = 300)
  cutoff_FC = log2(1.5)
  cutoff_B = 0.0
  #To color by groups
  #Create new categorical column
  top_tables[[i]] = top_tables[[i]] %>%
    mutate(gene_type = case_when(logFC >= log2(1.5) & B > 0.0 ~ "up",
                                 logFC <= log2(1 / 1.5) & B > 0.0 ~ "down",
                                 TRUE ~ "ns"))
  # Highlight specific genes
  name.labels = c("cdca7a", "bcl11bb", "nkd2b", "saa", "mfap4.12", "col9a3", "mmp30",
                  "tgm5l", "mboat1", "plpp1a", "acsl4b")                                   
  #Define aesthetics
  cols = c("up" = "#ffad73", "down" = "#26b3ff", "ns" = "grey") 
  sizes = c("up" = 2, "down" = 2, "ns" = 1) 
  alphas = c("up" = 1, "down" = 1, "ns" = 0.5)
  
    #Layer more subplots
  sig_genes = top_tables[[i]]  %>%
    filter(Gene.Symbol %in% name.labels)
    # Temporarily replace Gene.Symbol by Ensembl.ID in case it is NA or ""
  sig_genes$Ensembl.ID = ifelse(is.na(sig_genes$Gene.Symbol) | sig_genes$Gene.Symbol == "", 
                                sig_genes$Ensembl.ID, 
                                sig_genes$Gene.Symbol)
  #Draw plot
  vol_plot = top_tables[[i]] %>%
    ggplot(aes(x = logFC,
               y = B)) +
    geom_point(aes(colour = gene_type), 
                   alpha = 0.8, 
                   shape = 16,
                   size = 2) + 
    geom_point(data = sig_genes,
               shape = 21,
               size = 2, 
               fill = "firebrick", 
               colour = "black") +
    geom_hline(yintercept = cutoff_B,
               linetype = "dashed",
               linewidth = 0.25) +
    geom_vline(xintercept = c(log2(1 / 1.5), log2(1.5)),
               linetype = "dashed",
               linewidth = 0.25) +
    geom_label_repel(data = sig_genes,  # Add labels last to appear as the top layer  
                     aes(label = Ensembl.ID),
                     size = 2.5,
                     segment.colour = "black",
                     force = 3,
                     nudge_y = 1.5,
                     alpha = 0.75,
                     fill = "white") +
    scale_colour_manual(values = cols) + 
    scale_x_continuous(breaks = c(seq(-6, 6, 2)), # Modify x-axis tick intervals    
                       limits = c(-6, 6)) +
    scale_y_continuous(breaks = c(seq(-6, 6, 1)), # Modify y-axis tick intervals    
                       limits = c(-6, 6)) +
    #guides(gene_type = FALSE, alpha = FALSE, size = FALSE, fill = FALSE) +   #  Remove legends
    #guides(gene_type = "none", alpha = "none", size = "none", fill = "none") +   #  Remove legends
    labs(title = sprintf("%s %s%s%s", "Volcano plot",
                         strsplit(names(top_tables[i]), fixed = T, ".")[[1]][1], " vs ", strsplit(names(top_tables[i]), fixed = T, ".")[[1]][2]),
         x = "log2FC",
         y = "B statistic",
         colour = "Expression \nchange") +
    theme_bw() + # Select theme with a white background  
    theme(panel.border = element_rect(colour = "black", fill = NA, size = 0.5),    
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          plot.title = element_text(hjust = 0.5)) 
  
  print(vol_plot)
}
dev.off()

######
# Write tables to file
######
print("Write tables")
write.table(norm_counts, file = sprintf("%s/%s/%s", out_path, "tables", "zebrafish_lactylation.normCounts.txt"), row.names = F, sep = "\t", quote = F)

for (i in 1:length(top_tables))
{
  # Write tab-delimited txt
  dest = sprintf("%s/%s/%s%s%s", out_path, "tables", "zebrafish_lactylation.DEG.", names(top_tables[i]), ".txt")
  write.table(top_tables[[i]], file = dest, row.names = F, sep = "\t", quote = F)
}
print("Write XLSX workbooks")
for (i in 1:length(top_tables))
{
  wb = createWorkbook()
  ws = addWorksheet(wb, names(top_tables)[i], gridLines = TRUE)
  writeData(wb, ws, top_tables[[i]])
  dest = sprintf("%s/%s/%s%s%s", out_path, "tables", "zebrafish_lactylation.DEG.", names(top_tables[i]), ".xlsx")
  success = saveWorkbook(wb, dest, overwrite = TRUE, returnValue = TRUE)
  if (!success)
  {
    printf("Error writing to %s", dest)
  }
}
wb = createWorkbook()
ws = addWorksheet(wb, "normCounts", gridLines = TRUE)
writeData(wb, ws, norm_counts)
dest = sprintf("%s/%s/%s", out_path, "tables", "zebrafish_lactylation.normCounts.xlsx")
success = saveWorkbook(wb, dest, overwrite = TRUE, returnValue = TRUE)
if (!success)
{
  printf("Error writing to %s", dest)
}

printf("\n********\n* DONE *\n********\n")