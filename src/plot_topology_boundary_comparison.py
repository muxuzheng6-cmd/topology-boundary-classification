from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

OUT = Path(os.environ.get('PIPELINE_OUTPUT_DIR', Path(__file__).resolve().parent)).resolve()
for f in (Path.home() / '.local/share/fonts/mscorefonts').glob('arial*.ttf'):
    fm.fontManager.addfont(str(f))
mpl.rcParams.update({'font.family': 'Arial', 'pdf.fonttype': 42, 'font.size': 8,
                     'axes.linewidth': 0.8})

red, blue = '#B5222D', '#3B78A8'
classes = ['invasive_like_boundary', 'non_invasive_like_boundary']

means = pd.read_csv(OUT / 'topology_boundary_RCTD_composition_means.csv', index_col=0)
rc = pd.read_csv(OUT / 'topology_boundary_RCTD_composition_comparison.csv')
de = pd.read_csv(OUT / 'topology_boundary_DE_all.csv')

fig = plt.figure(figsize=(11.7, 8.3))
gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.25], hspace=0.42, wspace=0.34)

# Cell composition, ordered by absolute difference.
ax = fig.add_subplot(gs[0, 0])
top = rc.assign(absdiff=rc.difference.abs()).sort_values('absdiff', ascending=False).head(16)
top = top.sort_values('difference')
y = np.arange(len(top))
ax.barh(y - 0.19, top.invasive_mean * 100, height=0.36, color=red, label='Invasive-like')
ax.barh(y + 0.19, top.non_invasive_mean * 100, height=0.36, color=blue, label='Non-invasive-like')
ax.set_yticks(y)
ax.set_yticklabels(top.celltype)
ax.set_xlabel('Mean RCTD proportion (%)')
ax.set_title('Cell composition differences', fontweight='bold')
ax.legend(frameon=False, fontsize=7, loc='lower right')
ax.spines[['top', 'right']].set_visible(False)

# DE genes.
ax = fig.add_subplot(gs[0, 1])
up = de[(de.padj < 0.05) & (de.log2FC > 0)].sort_values(['padj', 'log2FC']).head(12)
dn = de[(de.padj < 0.05) & (de.log2FC < 0)].sort_values(['padj', 'log2FC'], ascending=[True, False]).head(12)
topde = pd.concat([dn, up]).sort_values('log2FC')
y = np.arange(len(topde))
ax.barh(y, topde.log2FC, color=[blue if x < 0 else red for x in topde.log2FC], height=0.7)
ax.set_yticks(y)
ax.set_yticklabels(topde.gene)
ax.axvline(0, color='black', lw=0.7)
ax.set_xlabel('log2 fold change\n(invasive-like versus non-invasive-like)')
ax.set_title('Differentially expressed genes', fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)

def enrich_panel(ax, direction, database, title, color):
    f = OUT / 'topology_boundary_enrichment' / direction / f'{database}_enrichment.csv'
    x = pd.read_csv(f)
    if database == 'GO':
        x = x[x.ONTOLOGY.eq('BP')].copy()
    x['score'] = -np.log10(np.maximum(x['p.adjust'], 1e-300))
    x = x.sort_values(['score', 'GeneRatio'], ascending=False).head(10).sort_values('score')
    y = np.arange(len(x))
    ax.barh(y, x.score, color=color, height=0.68)
    ax.set_yticks(y)
    names = x.Description.str.replace(r' \(GO:\d+\)', '', regex=True)
    ax.set_yticklabels(names, fontsize=7)
    ax.set_xlabel('-log10 adjusted P')
    ax.set_title(title, fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)

enrich_panel(fig.add_subplot(gs[1, 0]), 'invasive_like', 'GO', 'Invasive-like GO-BP enrichment', red)
enrich_panel(fig.add_subplot(gs[1, 1]), 'non_invasive_like', 'GO', 'Non-invasive-like GO-BP enrichment', blue)

fig.suptitle('Topology-defined N2/N5 boundary comparison', fontsize=15, fontweight='bold', y=0.98)
fig.text(0.5, 0.015,
         'DE genes were obtained from equally sampled spots across P1CRC, P2CRC and P5CRC. RCTD proportions were not used as DE input.',
         ha='center', fontsize=7, color='#52667D')
fig.savefig(OUT / 'topology_boundary_comparison.pdf', dpi=300, bbox_inches='tight')

# Separate KEGG figure for readability.
fig2, axs = plt.subplots(1, 2, figsize=(11.7, 4.8), constrained_layout=True)
enrich_panel(axs[0], 'invasive_like', 'KEGG', 'Invasive-like KEGG enrichment', red)
enrich_panel(axs[1], 'non_invasive_like', 'KEGG', 'Non-invasive-like KEGG enrichment', blue)
fig2.suptitle('Topology-defined N2/N5 boundary KEGG comparison', fontsize=14, fontweight='bold')
fig2.savefig(OUT / 'topology_boundary_KEGG_comparison.pdf', dpi=300, bbox_inches='tight')
print('wrote comparison PDFs')
