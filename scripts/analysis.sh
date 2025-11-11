#!/bin/bash
# Borbinha, et al. - zebrafish lactylation
# Code for analysis
#
#   Daniel Ribeiro, 2025
#

# This script expects $PWD to be at the top level folder

conda activate py11     # Conda environment for analysis 

echo "PWD: ${PWD}"

# DEGs
Rscript scripts/DEG_analysis.r

# GSEA analysis
Rscript scripts/GSEA_analysis.r

# GSEA graphics
python scripts/GSEA_graphics.py
