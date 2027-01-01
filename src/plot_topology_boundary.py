from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc
from matplotlib.lines import Line2D
from matplotlib import font_manager as fm

OUT = Path(os.environ.get('PIPELINE_OUTPUT_DIR', Path(__file__).resolve().parent)).resolve()
ROOT = Path(os.environ.get('PIPELINE_PROCESSED_DATA_DIR', OUT.parent)).resolve()
for f in (Path.home() / '.local/share/fonts/mscorefonts').glob('arial*.ttf'):
    fm.fontManager.addfont(str(f))
mpl.rcParams.update({'font.family': 'Arial', 'pdf.fonttype': 42,
                     'font.size': 9, 'axes.linewidth': 0.8})

spots = pd.read_csv(OUT / 'N2N5_topology_boundary_spot_assignments.csv.gz')
slides = ['P1CRC', 'P2CRC', 'P5CRC']
colors = {'invasive_like_boundary': '#B5222D',
          'non_invasive_like_boundary': '#3B78A8',
          'unassigned_boundary': '#BDBDBD'}
labels = {'invasive_like_boundary': 'Invasive-like boundary',
          'non_invasive_like_boundary': 'Non-invasive-like boundary'}

fig, axs = plt.subplots(2, 3, figsize=(11.2, 7.2), squeeze=False)
for j, slide in enumerate(slides):
    a = sc.read_h5ad(ROOT / slide / f'{slide}_processed.h5ad', backed='r')
    names = np.asarray(a.obs_names).astype(str)
    pos = np.asarray(a.obsm['spatial'][:], dtype=float)
    q = spots[spots.slide.eq(slide)].copy()
    idx = pd.Index(names).get_indexer(q.barcode.astype(str))
    keep = idx >= 0
    q = q.iloc[np.flatnonzero(keep)].copy()
    xy = pos[idx[keep]]
    img = a.uns['spatial'][slide]['images']['lowres']
    sf = a.uns['spatial'][slide]['scalefactors']['tissue_lowres_scalef']
    xmin, ymin = xy.min(axis=0)
    xmax, ymax = xy.max(axis=0)
    cx, cy = (xmin + xmax) / 2, (ymin + ymax) / 2
    span = max(xmax - xmin, ymax - ymin) * 1.08
    for i, cl in enumerate(['invasive_like_boundary', 'non_invasive_like_boundary']):
        ax = axs[i, j]
        ax.imshow(img, origin='upper', extent=(0, img.shape[1] / sf, img.shape[0] / sf, 0),
                  alpha=0.22, interpolation='bilinear')
        ax.scatter(xy[:, 0], xy[:, 1], c='#E5E5E5', s=0.10, linewidths=0,
                   rasterized=True)
        m = q.boundary_class.eq(cl).to_numpy()
        ax.scatter(xy[m, 0], xy[m, 1], c=colors[cl], s=0.28, linewidths=0,
                   rasterized=True)
        ax.set_xlim(cx - span / 2, cx + span / 2)
        ax.set_ylim(cy + span / 2, cy - span / 2)
        ax.set_aspect('equal')
        ax.set_box_aspect(1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'{labels[cl]}\n{int(m.sum()):,} spots', color=colors[cl],
                     fontsize=9, fontweight='bold', pad=4)
        for sp in ax.spines.values():
            sp.set_color('#222222')
            sp.set_linewidth(0.9)
    axs[0, j].text(0.5, 1.12, slide, transform=axs[0, j].transAxes,
                   ha='center', va='bottom', fontsize=12, fontweight='bold')

fig.suptitle('Topology-based N2/N5 boundary classification', fontsize=15,
             fontweight='bold', y=0.98)
fig.text(0.5, 0.015,
         'N2/N5 interface segments classified from tumor continuity, fragmentation, roughness, mixing and neighborhood entropy',
         ha='center', fontsize=7.5, color='#52667D')
legend = [Line2D([0], [0], marker='o', color='w', markerfacecolor=colors[k],
                 markersize=7, label=labels[k]) for k in colors if k != 'unassigned_boundary']
fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(0.5, 0.038),
           ncol=2, frameon=False, fontsize=8)
fig.subplots_adjust(left=0.035, right=0.985, bottom=0.085, top=0.87,
                    wspace=0.08, hspace=0.28)
fig.savefig(OUT / 'N2N5_topology_boundary_spatial.pdf', dpi=300)
print('wrote', OUT / 'N2N5_topology_boundary_spatial.pdf')
