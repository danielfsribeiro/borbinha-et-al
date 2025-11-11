# Borbinha, et al. - zebrafish lactylation
# Code for GSEA analysis
#
#   Daniel Ribeiro, 2025
#

#######
# Libraries
#######
library(clusterProfiler)    # library for GSEA
library(enrichplot)
# Package that contains MSigDB gene sets in tidy format
library(msigdbr)
# Zebrafish annotation package for gene identifier conversion
library(org.Dr.eg.db)
library(openxlsx)     # For XLSX handling
library(R.utils)      # For printf function
library(rstudioapi)   # set WD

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

### Files
in_path = "../output/tables"
out_path = "../output/GSEA"
out_path_EMBO_remap = "../output/GSEA/remapped unique"
# Create directories
if (!dir.exists(out_path_EMBO_remap)) dir.create(out_path_EMBO_remap, recursive = TRUE)

# File names 
file.names = c("zebrafish_lactylation.DEG.GLLO.DMSO.txt")
analysis.names = c("GLLO.DMSO")
analyses = data.frame(file.names, analysis.names)


### Code
# Read tables
print("Read tables...")
df_table = list()
for (i in 1:length(file.names))
{
  df = read.csv(paste(in_path, file.names[i], sep = '/'), sep = '\t', header = TRUE, stringsAsFactors = FALSE)
  print(head(df))
  df_table[[analysis.names[i]]] = df
}

for (i in 1:length(df_table))
{
  # Remove unmapped genes Gene Symbols. GSEA only works with gene symbols
  printf("** Remove unmapped genes for '%s' **\n", names(df_table)[i])
  printf("\tNumber of \"\" (empty) Gene Symbols: %d\n", length(which(df_table[[i]]$Gene.Symbol == "")))
  drop = which(df_table[[i]]$Gene.Symbol == "")
  df_table[[i]] = df_table[[i]][-drop, ]
  # Remove duplicated Gene Symbols - GSEA does not like them
  dup =  length(which(duplicated(df_table[[i]]$Gene.Symbol)))
  printf("\tRemove duplicated Gene Symbols, found %d duplicates\n", dup)
    # Find duplicates
    # duplicated() shows objects are duplicates of elements with smaller subscripts
  dup = df_table[[i]]$Gene.Symbol[which(duplicated(df_table[[i]]$Gene.Symbol))]
  duplicates = df_table[[i]][df_table[[i]]$Gene.Symbol %in% dup, ]
  # Chose to keep the record of each gene with the best t-statistic
  printf("\tChoose to keep the record of each gene with the best t-statistic\n")
  df_table[[i]] = df_table[[i]][order(abs(df_table[[i]]$t), decreasing = TRUE), ]
  df_table[[i]] = df_table[[i]][!duplicated(df_table[[i]]$Gene.Symbol), ]
  # Check duplicates again
  dup = df_table[[i]]$Gene.Symbol[which(duplicated(df_table[[i]]$Gene.Symbol))]
  duplicates = df_table[[i]][df_table[[i]]$Gene.Symbol %in% dup, ]
  printf("\tGene.symbol duplicates found, after removal: %d\n\n", nrow(duplicates))
  # Save table
  write.table(df_table[[i]], 
              file = sprintf("%s/%s%s", out_path_EMBO_remap, names(df_table)[i], ".DEG.unique.txt"), 
              sep = "\t", row.names = FALSE)
}

# Perform GSEA
print("Perform GSEA...")
hallmark_collection = msigdbr(species = "Danio rerio", 
                              collection = "H",
                              subcollection = NULL
                              )
gobp_collection = msigdbr(species = "Danio rerio", 
                          collection = "C5",
                          subcollection = "GO:BP"
                          )
gomf_collection = msigdbr(species = "Danio rerio", 
                          collection = "C5",
                          subcollection = "GO:MF"
                          )

# Complex GSEA, takes time - comment/uncomment to use
GSEA_collections = list("hallmark_collection" = hallmark_collection, 
                        "GO.BP_collection" = gobp_collection,
                        "GO.MF_collection" = gomf_collection) 

df_GSEA = list()
gsea_results = list()
for (i in 1:length(df_table))
{
  # Prepare vector for GSEA
  printf("Prepare data for GSEA... '%s'\n", analysis.names[i])
  t_stat = df_table[[i]]$t
  names(t_stat) = df_table[[i]]$Gene.Symbol
  t_stat = t_stat[order(t_stat, decreasing = TRUE)]
  for (j in 1:length(GSEA_collections))
  {
    # Run GSEA
    printf("\tRun GSEA... '%s' for '%s' \n", analysis.names[i], names(GSEA_collections)[j])
    set.seed(2015854237)    # Set the seed for reproducible results
    selected_genes = GSEA_collections[[j]][, c("gs_name", "gene_symbol")]
    result = GSEA(geneList = t_stat,    # Ordered ranked gene list
                 minGSSize = 10,        # Minimum gene set size
                 maxGSSize = 1500,      # Maximum gene set size
                 pvalueCutoff = Inf,    # p-value cutoff
                 eps = 0,               # Boundary for calculating the p-value
                 seed = TRUE,           # Set seed to make results reproducible
                 pAdjustMethod = "BH",  # Benjamini-Hochberg correction
                 by = "fgsea",
                 #nperm = 10000,        # Number of permutations (>10000)
                 TERM2GENE = selected_genes
    )    
                 
    df_GSEA[[(i - 1) * length(GSEA_collections) + j]] = data.frame(result@result)
    gsea_results[[(i - 1) * length(GSEA_collections) + j]] = result
    names(df_GSEA)[(i - 1) * length(GSEA_collections) + j] = paste(analysis.names[i], 
                                                                   names(GSEA_collections)[j],
                                                                   sep = "_")
    names(gsea_results)[(i - 1) * length(GSEA_collections) + j] = paste(analysis.names[i], 
                                                                        names(GSEA_collections)[j],
                                                                        sep = "_")
  }
}

# Save GSEA
for (i in 1:length(gsea_results))
{
  # Order by NES
  df_GSEA[[i]] = df_GSEA[[i]][order(df_GSEA[[i]]$NES, decreasing = TRUE), ]
  write.table(df_GSEA[[i]], 
              file = sprintf("%s/%s%s", out_path, names(df_GSEA)[i], ".GSEA.txt"), 
              sep = "\t", row.names = FALSE)
}

# Update XLSX files with GSEA df
in_xlsx = sprintf("%s/%s", out_path, "GSEA")

print("Save XLSX workbooks")
for (i in 1:length(analysis.names))
{
  wb = createWorkbook()
  for (j in 1:length(names(GSEA_collections)))
  {
    ws = addWorksheet(wb, names(GSEA_collections)[j], gridLines = TRUE)
    writeData(wb, ws, df_GSEA[[grep(paste(analysis.names[i], names(GSEA_collections)[j], sep = '_'), names(df_GSEA))]])
  }
  dest = sprintf("%s/%s%s", out_path, analysis.names[i], ".GSEA.xlsx")
  success = saveWorkbook(wb, dest, overwrite = TRUE, returnValue = TRUE)
  if (!success)
  {
    printf("Error writing to %s", dest)
  }
}

printf("\n********\n* DONE *\n********\n")