"""Publication-style bar plots of Enrichr enrichment results.

Reads the Enrichr CSVs written by the analysis notebook and renders the
top-N terms per comparison as horizontal bar plots of -log10(adjusted p).

    python scripts/plot_enrichment.py

Run from the repository root; figures are written to ./figures/.
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot_enrichment_barplot(csv_path, title, top_n=10):
    """Generate a clean publication bar plot from an Enrichr CSV."""
    if not os.path.exists(csv_path):
        print(f"File not found: {csv_path}")
        return
    df = pd.read_csv(csv_path)
    if df.empty:
        print(f"Empty results: {csv_path}")
        return
    df = df.sort_values('Adjusted P-value').head(top_n)
    df['-log10p'] = -np.log10(df['Adjusted P-value'].clip(lower=1e-10))
    df['Term'] = df['Term'].str[:60]  # truncate long names

    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.barh(range(len(df)), df['-log10p'][::-1], color='#2166AC')
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df['Term'][::-1].tolist(), fontsize=9)
    ax.set_xlabel('-log10(Adjusted P-value)', fontsize=11)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    plt.tight_layout()
    safe = title.replace(' ', '_').replace('/', '_').replace(':', '')
    plt.savefig(f'./figures/Fig5_{safe}.pdf', bbox_inches='tight', dpi=300)
    plt.show()
    print(f"Saved: Fig5_{safe}.pdf")

# Panel A — RGC GO at 2w
plot_enrichment_barplot(
    './results/Enrichr_RGC_WIF1_2w_vs_Ctrl_GO_Biological_Process_2023.csv',
    'RGC: GO Biological Process (WIF1-2w vs Ctrl)')

# Panel B — RGC KEGG at 4w
plot_enrichment_barplot(
    './results/Enrichr_RGC_WIF1_4w_vs_Ctrl_KEGG_2019_Mouse.csv',
    'RGC: KEGG Pathways (WIF1-4w vs Ctrl)')

# Panel C — Cone KEGG at 2w
plot_enrichment_barplot(
    './results/Enrichr_Cone_photoreceptor_WIF1_2w_vs_Ctrl_KEGG_2019_Mouse.csv',
    'Cone Photoreceptor: KEGG Pathways (WIF1-2w vs Ctrl)')

# Panel D — Bipolar KEGG at 2w
plot_enrichment_barplot(
    './results/Enrichr_Bipolar_WIF1_2w_vs_Ctrl_KEGG_2019_Mouse.csv',
    'Bipolar Cells: KEGG Pathways (WIF1-2w vs Ctrl)')