#!/bin/bash
# Borbinha, et al. - zebrafish lactylation
# Code to prodice raw count matrix
#
#   Daniel Ribeiro, 2025
#

# This script expects $PWD to be at the top level folder

conda activate py11     # Conda environment for analysis

echo "PWD: ${PWD}"

# Create count matrix
python scripts/extract-raw-counts.py
