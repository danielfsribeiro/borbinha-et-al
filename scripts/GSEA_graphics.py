# Plot GSEA graphics of zebrafish and mouse DGE data from Isaura.
# Plot graphics of GSEA analysis from Isaura et al., 2022.
#
# Daniel Ribeiro, 2022
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('cairo')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


in_path = "output/GSEA"
out_path = "output/plots"

analysis_names = ["GLLO.DMSO"]
collection_names = ["GO.BP", "GO.MF", "hallmark"]


def make_nice_labels(labels: list, split: str) -> list:
    nice_labels = [label.split(split) for label in labels]
    nice_labels = [label[1:] for label in nice_labels]
    no_cap = ['of', 'and', 'in']
    for i in range(len(nice_labels)):
        for j, word in enumerate(nice_labels[i]):
            if word.lower() in no_cap:
                nice_labels[i][j] = nice_labels[i][j].lower()
            else:
                nice_labels[i][j] = nice_labels[i][j].capitalize()
        nice_labels[i] = ' '.join(nice_labels[i])

    return nice_labels


def plot_bars(bars: np.ndarray,     # bar values
              labels: list,         # labels for bars
              graph_title: str,     # graph title
              x_label: str,         # label for x axis
              save_path: str):
    import os
    # Create colors - #FFA92B (orange), #004D7F (blue)
    color = ['#FFA92B' if b >= 0 else '#004D7F' for b in bars]
    # Human readable labels
    labels = make_nice_labels(labels, '_')
    _, extension = os.path.splitext(save_path)
    # Create bars
    if extension == ".pdf":
        with PdfPages(save_path) as pdf:
            fig_size = (7, int(len(labels) / 4 + 1))
            fig = plt.figure(dpi=300, figsize=fig_size)
            plt.barh(np.arange(len(labels)), bars, color=color)
            plt.title(graph_title)
            plt.xlabel(x_label)
            # Create names on the y-axis
            plt.yticks(np.arange(len(labels)), labels)
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)
    else:
        fig_size = (7, int(len(labels) / 4 + 1))
        fig = plt.figure(dpi=300, figsize=fig_size)
        plt.barh(np.arange(len(labels)), bars, color=color)
        plt.title(graph_title)
        plt.xlabel(x_label)
        # Create names on the y-axis
        plt.yticks(np.arange(len(labels)), labels)
        plt.savefig(save_path, dpi='figure', format='tiff', bbox_inches='tight')
        plt.close(fig)


def start():
    # Load tables
    gsea_tables: dict[str, pd.DataFrame] = {}
    for analysis in analysis_names:
        for collection in collection_names:
            gsea_tables[f"{analysis}_{collection}"] = pd.read_csv(f"{in_path}/{analysis}_{collection}_collection.GSEA.txt",
                                                                  header=0, index_col=0, sep='\t')
            gsea_tables[f"{analysis}_{collection}"].sort_values(by='p.adjust', inplace=True)
    
    # Select p.adjust < 0.05
    for k in gsea_tables:
        gsea_tables[k] = gsea_tables[k][gsea_tables[k]['p.adjust'] < 0.05].copy()
        #print(gsea_tables[k])
    
    #col = ["NES"]
    col = ["NES", "p.adjust"]  # uncomment to plot p.adjust
    for k in gsea_tables:
        for c in col:
            print(f"Plot {k} by {c}...")
            labels = []
            bars = []
            #color = ''
            if c == "NES":
                # Sort by NES - if more than 20, plot only 20 top or down
                if gsea_tables[k].shape[0] > 20:
                    # All values
                    bars_all = np.zeros(0)
                    labels_all = []
                    # Just positive values
                    pos_values = gsea_tables[k][gsea_tables[k][c] > 0.0].copy()
                    pos_values.sort_values(by=c, ascending=False, inplace=True)
                    pos_values = pos_values.iloc[0:20, :]
                    pos_values = pos_values.iloc[::-1, :]
                    bars = pos_values[c].to_numpy()
                    labels = pos_values.index.to_list()
                    bars_all = np.concatenate([bars_all, bars[::-1]])
                    labels_all.extend(labels[::-1])
                    # PDF
                    dest = f"{out_path}/GSEA_{k}_{c}_pos.pdf"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # TIFF
                    dest = f"{out_path}/GSEA_{k}_{c}_pos.tiff"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # Just positive values
                    neg_values = gsea_tables[k][gsea_tables[k][c] < 0.0].copy()
                    neg_values.sort_values(by='NES', ascending=True, inplace=True)
                    neg_values = neg_values.iloc[0:20, :]
                    neg_values = neg_values.iloc[::-1, :]
                    bars = neg_values[c].to_numpy()
                    labels = neg_values.index.to_list()
                    bars_all = np.concatenate([bars_all, bars])
                    labels_all.extend(labels)
                    # PDF
                    dest = f"{out_path}/GSEA_{k}_{c}_neg.pdf"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # TIFF
                    dest = f"{out_path}/GSEA_{k}_{c}_neg.tiff"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # Do a version where both top UP/DOWN 20 are in the same graph
                    # PDF
                    dest = f"{out_path}/GSEA_{k}_{c}_all.pdf"
                    plot_bars(bars=bars_all[::-1],
                              labels=labels_all[::-1],
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # TIFF
                    dest = f"{out_path}/GSEA_{k}_{c}_all.tiff"
                    plot_bars(bars=bars_all[::-1],
                              labels=labels_all[::-1],
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                else:
                    gsea_tables[k].sort_values(by='NES', inplace=True)
                    #plt.axvline(0, c='black')
                    # Create horizontal bars
                    bars = gsea_tables[k][c].to_numpy()
                    labels = gsea_tables[k].index.to_list()
                    # PDF
                    dest = f"{out_path}/GSEA_{k}_{c}.pdf"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
                    # TIFF
                    dest = f"{out_path}/GSEA_{k}_{c}.tiff"
                    plot_bars(bars=bars,
                              labels=labels,
                              graph_title=f"Gene Set Enrichment - {k}\n",
                              x_label=c,
                              save_path=dest)
            if c == 'p.adjust':
                # Sort by p.adjust
                gsea_tables[k].sort_values(by='p.adjust', inplace=True)
                if gsea_tables[k].shape[0] > 20:
                    gsea_tables[k] = gsea_tables[k].iloc[0:20, :]
                # Create horizontal bars
                bars = -np.log10(gsea_tables[k][c].to_numpy())[::-1]  # invert order
                labels = gsea_tables[k].index.to_list()[::-1]         # invert order
                # PDF
                dest = f"{out_path}/GSEA_{k}_{c}.pdf"
                plot_bars(bars=bars,
                          labels=labels,
                          graph_title=f"Gene Set Significance - {k}\n",
                          x_label="-log10(adjusted p-value)",
                          save_path=dest)
                # TIFF
                dest = f"{out_path}/GSEA_{k}_{c}.tiff"
                plot_bars(bars=bars,
                          labels=labels,
                          graph_title=f"Gene Set Significance - {k}\n",
                          x_label="-log10(adjusted p-value)",
                          save_path=dest)


start()


print("\n******\n*DONE*\n******")
