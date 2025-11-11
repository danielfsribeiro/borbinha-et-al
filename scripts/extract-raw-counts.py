# Borbinha, et al. - zebrafish lactylation
# Code to prodice raw count matrix
#
#   Daniel Ribeiro, 2025
#
import pandas as pd

# Paths and Files
out_dir = "input"
counts_dir = "output_star"
sample_info = "raw_data_description.tsv"

import os
print(os.path.abspath(sample_info))

# Get sample info
samples_df = pd.read_csv(sample_info, sep='\t', header=0)
print("Sample info:")
print(samples_df)
print()

df_rawcounts = pd.DataFrame()
df_list = []
gene_index_old = None
for i in samples_df.index:
    fname = samples_df.loc[i, 'External.ID']
    #for i in range(len(fname)):
    #    fname[i] = fname[i] if '-' not in fname[i] else ''.join(fname[i].split('-'))
    sample = samples_df.loc[i, 'Sample.name']
    print(f"Looking at sample: {fname}", end='')
    fname = f"{counts_dir}/{fname}/{fname}_ReadsPerGene.out.tab"
    # NOTE: Paired sequencing. Roche/KAPA mRNA HyperPrep kit: https://rochesequencingstore.com/catalog/kapa-mrna-hyperprep-kit/.
    # 'infer_experiment.py' from RSeQC indicates it second-strand (col:4) ~95% chance. Use col4.
    print(f" --> Reading file: {fname}")
    temp_df = pd.read_csv(fname,
                          sep='\t',
                          names=["Ensembl.ID", sample],
                          header=None,
                          index_col=0,
                          skiprows=4,  # Skip 4 rows, as they contain other info
                          usecols=[0, 3])
    print(temp_df.head(20))
    df_list.append(temp_df)

df_rawcounts = pd.concat(df_list, axis=1)
print(df_rawcounts)

#######
# Output
#######
df_rawcounts.to_csv(f"{out_dir}/zebrafish_lactylation_raw_counts.txt", sep="\t", index=True, index_label="Ensembl.ID")

print("\n********\n* Done *\n********")
