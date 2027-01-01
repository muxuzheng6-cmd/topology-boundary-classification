from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.ndimage import label, binary_dilation, binary_erosion, distance_transform_edt
from scipy.spatial import ConvexHull
from sklearn.preprocessing import StandardScaler
from sklearn.mixture import GaussianMixture

OUT = Path(os.environ.get('PIPELINE_OUTPUT_DIR', Path(__file__).resolve().parent)).resolve()
ASSIGN = Path(os.environ.get('PIPELINE_ASSIGNMENTS', OUT / 'niche_assignments.csv.gz')).resolve()
slides = [x for x in os.environ.get('PIPELINE_SLIDES', 'P1CRC,P2CRC,P5CRC').split(',') if x]
NEIGH = np.ones((3, 3), dtype=np.int8)
TOPOLOGY_THRESHOLD = float(os.environ.get('PIPELINE_TUMOR_THRESHOLD', '0.50'))
MIN_INTERFACE_COMPONENT = int(os.environ.get('PIPELINE_MIN_INTERFACE_COMPONENT', '50'))
BAND = int(os.environ.get('PIPELINE_BAND_BINS', '12'))
SEGMENT_TILE = int(os.environ.get('PIPELINE_SEGMENT_TILE_BINS', '32'))
N2_LABEL = os.environ.get('PIPELINE_INNER_NICHE', 'N2')
N5_LABEL = os.environ.get('PIPELINE_OUTER_NICHE', 'N5')


def shannon(x):
    x = np.asarray(x, dtype=np.float64)
    x = x[x > 0]
    return float(-(x * np.log2(x)).sum()) if len(x) else 0.0


def component_roughness(mask):
    """Dimensionless perimeter-to-area roughness, with 1 for a circle."""
    pts = np.argwhere(mask)
    if len(pts) < 4:
        return 1.0
    eroded = binary_erosion(mask, structure=NEIGH, border_value=0)
    perimeter = float(np.sum(mask & ~eroded))
    area = float(len(pts))
    # The lower bound is close to 1 for a compact round component. Elongated,
    # jagged or fragmented components have larger perimeter-to-area values.
    return float((perimeter * perimeter) / (4.0 * np.pi * area)) if area > 0 else 1.0


def make_slide_features(q, tumor_p, frac, types, slide):
    q = q.reset_index().rename(columns={'index': 'spot_id'})
    r0, c0 = int(q.array_row.min()), int(q.array_col.min())
    nr = int(q.array_row.max() - r0 + 1)
    nc = int(q.array_col.max() - c0 + 1)
    grid_idx = np.full((nr, nc), -1, dtype=np.int32)
    rr = q.array_row.to_numpy(np.int32) - r0
    cc = q.array_col.to_numpy(np.int32) - c0
    grid_idx[rr, cc] = np.arange(len(q), dtype=np.int32)
    niche = q.niche.to_numpy()
    kind = np.zeros((nr, nc), dtype=np.int8)
    kind[rr, cc] = np.where(niche == N2_LABEL, 2, np.where(niche == N5_LABEL, 5, 0))
    pgrid = np.full((nr, nc), np.nan, dtype=np.float32)
    pgrid[rr, cc] = tumor_p.astype(np.float32)
    tissue = grid_idx >= 0

    # The tumor mask is inferred independently from all epithelial RCTD fractions.
    tumor_mask = tissue & np.isfinite(pgrid) & (pgrid >= TOPOLOGY_THRESHOLD)
    tumor_labels, _ = label(tumor_mask, structure=NEIGH)

    # N2-N5 interface spots. Eight-neighbor contact avoids dependence on one scan axis.
    interface = np.zeros((nr, nc), dtype=bool)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr == 0 and dc == 0:
                continue
            shifted = np.roll(np.roll(kind, dr, axis=0), dc, axis=1)
            interface |= ((kind == 2) & (shifted == 5)) | ((kind == 5) & (shifted == 2))
    interface &= tissue
    interface_components, ncomp = label(interface, structure=NEIGH)
    # Split long interfaces into approximately equal spatial tiles. This prevents a
    # single very long boundary from dominating the classifier.
    segment_labels = np.zeros_like(interface_components, dtype=np.int32)
    segment_sizes = [0]
    next_seg = 1
    for ty in range(0, nr, SEGMENT_TILE):
        for tx in range(0, nc, SEGMENT_TILE):
            ysl, xsl = slice(ty, min(ty + SEGMENT_TILE, nr)), slice(tx, min(tx + SEGMENT_TILE, nc))
            local = interface[ysl, xsl]
            if not local.any():
                continue
            ll, nn = label(local, structure=NEIGH)
            for lc in range(1, nn + 1):
                npx = int((ll == lc).sum())
                if npx < MIN_INTERFACE_COMPONENT:
                    continue
                mask = ll == lc
                segment_view = segment_labels[ysl, xsl]
                segment_view[mask] = next_seg
                segment_sizes.append(npx)
                next_seg += 1
    sizes = np.asarray(segment_sizes, dtype=np.int32)
    keep = np.where(sizes >= MIN_INTERFACE_COMPONENT)[0]
    keep = keep[keep > 0]
    rows = []
    for seg_id, comp_id in enumerate(keep, 1):
        cy, cx = np.where(segment_labels == comp_id)
        y0, y1 = max(0, cy.min() - BAND), min(nr, cy.max() + BAND + 1)
        x0, x1 = max(0, cx.min() - BAND), min(nc, cx.max() + BAND + 1)
        patch_idx = grid_idx[y0:y1, x0:x1]
        present = patch_idx >= 0
        patch_kind = kind[y0:y1, x0:x1]
        patch_p = pgrid[y0:y1, x0:x1]
        patch_tumor_labels = tumor_labels[y0:y1, x0:x1]
        boundary_band = (patch_kind > 0) & present
        n2 = boundary_band & (patch_kind == 2)
        n5 = boundary_band & (patch_kind == 5)
        tumor_spots = boundary_band & (patch_tumor_labels > 0)
        labs = patch_tumor_labels[tumor_spots]
        labs = labs[labs > 0]
        if len(labs):
            _, counts = np.unique(labs, return_counts=True)
            lcf = float(counts.max() / counts.sum())
            n_tumor_components = int(len(counts))
        else:
            lcf, n_tumor_components = 0.0, 0
        pvals = patch_p[boundary_band]
        pvals = pvals[np.isfinite(pvals)]
        tsmi = float(np.mean(4 * pvals * (1 - pvals))) if len(pvals) else 0.0
        frac_idx = patch_idx[boundary_band]
        frac_idx = frac_idx[frac_idx >= 0]
        comp_mean = frac[frac_idx].mean(axis=0) if len(frac_idx) else np.zeros(frac.shape[1])
        entropy = shannon(comp_mean / max(comp_mean.sum(), 1e-12))
        p5 = patch_p[n5]
        p5 = p5[np.isfinite(p5)]
        p2 = patch_p[n2]
        p2 = p2[np.isfinite(p2)]
        outer_mean = float(p5.mean()) if len(p5) else 0.0
        outer_tumor_fraction = float(np.mean(p5 >= TOPOLOGY_THRESHOLD)) if len(p5) else 0.0
        inner_mean = float(p2.mean()) if len(p2) else 0.0
        outward_extension = outer_mean - inner_mean
        # Local topology of the N2/N5 interface component itself.
        local_tumor = patch_tumor_labels > 0
        if local_tumor.any():
            tlab, tcount = np.unique(patch_tumor_labels[local_tumor], return_counts=True)
            largest_tumor = tlab[int(np.argmax(tcount))]
            rough = component_roughness(patch_tumor_labels == largest_tumor)
        else:
            rough = component_roughness(segment_labels[y0:y1, x0:x1] == comp_id)
        rows.append({
            'slide': slide, 'segment_id': f'{slide}_B{seg_id:04d}',
            'interface_component': int(comp_id), 'interface_spots': int(sizes[comp_id]),
            'tumor_spots_in_band': int(len(labs)), 'tumor_components': n_tumor_components,
            'LCF': lcf, 'FI': 1.0 - lcf, 'boundary_roughness': rough,
            'TSMI': tsmi, 'neighborhood_entropy': entropy,
            'outer_tumor_mean': outer_mean, 'outer_tumor_fraction': outer_tumor_fraction,
            'outward_extension': outward_extension,
            'row_min': int(y0 + r0), 'row_max': int(y1 - 1 + r0),
            'col_min': int(x0 + c0), 'col_max': int(x1 - 1 + c0),
        })
    seg = pd.DataFrame(rows)
    if len(seg):
        # Classify segments from topology only. Expression modules are deliberately excluded.
        feature_cols = ['LCF', 'FI', 'boundary_roughness', 'TSMI', 'neighborhood_entropy',
                        'outer_tumor_mean', 'outer_tumor_fraction', 'outward_extension']
        X = seg[feature_cols].replace([np.inf, -np.inf], np.nan).fillna(0).to_numpy(float)
        Xz = StandardScaler().fit_transform(X)
        gmm = GaussianMixture(n_components=2, covariance_type='diag', n_init=20,
                              random_state=20270102, reg_covar=1e-4)
        raw = gmm.fit_predict(Xz)
        # Positive topology direction is high FI, roughness, mixing and outer extension,
        # with low LCF. This only assigns the biological name after unsupervised clustering.
        score = (-Xz[:, 0] + Xz[:, 1] + Xz[:, 2] + Xz[:, 3] + Xz[:, 4]
                 + Xz[:, 5] + Xz[:, 6] + Xz[:, 7]) / 8.0
        score_means = {int(k): float(score[raw == k].mean()) for k in np.unique(raw)}
        invasive_cluster = max(score_means, key=score_means.get)
        seg['cluster'] = raw
        seg['topology_score'] = score
        seg['boundary_class'] = np.where(raw == invasive_cluster,
                                         'invasive_like_boundary',
                                         'non_invasive_like_boundary')
        seg['posterior_invasive'] = gmm.predict_proba(Xz)[:, invasive_cluster]
        seg.attrs['feature_cols'] = feature_cols
        seg.attrs['score_means'] = score_means
        seg.attrs['invasive_cluster'] = int(invasive_cluster)
        seg.attrs['Xz'] = Xz
        seg.attrs['gmm'] = gmm

        # Project segment labels to every N2/N5 spot by nearest retained interface
        # segment. Small interface fragments are therefore retained in the final map
        # while their noisy topology is borrowed from the nearest stable segment.
        nearest_dist, nearest_idx = distance_transform_edt(segment_labels == 0, return_distances=True,
                                                           return_indices=True)
        nearest_comp = segment_labels[nearest_idx[0], nearest_idx[1]]
        seg_class = dict(zip(seg.interface_component, seg.boundary_class))
        seg_id_map = {int(k): str(v) for k, v in zip(seg.interface_component, seg.segment_id)}
        out_class, out_seg, out_dist = [], [], []
        kind_spots = kind[rr, cc]
        for i, (r, c, k) in enumerate(zip(rr, cc, kind_spots)):
            if k <= 0:
                continue
            comp = int(nearest_comp[r, c])
            out_class.append(seg_class.get(comp, 'unassigned_boundary'))
            out_seg.append(seg_id_map.get(comp, 'unassigned'))
            out_dist.append(float(nearest_dist[r, c]))
        spot = q.loc[kind_spots > 0, ['spot_id', 'slide', 'barcode', 'array_row', 'array_col', 'niche']].copy()
        spot['boundary_class'] = out_class
        spot['segment_id'] = out_seg
        spot['distance_to_interface_bins'] = out_dist
    else:
        spot = pd.DataFrame()
    return seg, spot, {'niche': niche, 'kind': kind, 'pgrid': pgrid, 'interface': interface,
                       'interface_labels': segment_labels, 'grid_idx': grid_idx,
                       'r0': r0, 'c0': c0, 'tumor_p': tumor_p, 'frac': frac}


def main():
    A = pd.read_csv(ASSIGN, index_col=0)
    feature_path = Path(os.environ.get('PIPELINE_DECONVOLUTION_FEATURES', OUT / 'deconvolution_features.npz'))
    D = np.load(feature_path, allow_pickle=True)
    ids = pd.Index(D['ids'].astype(str))
    ep_idx = np.array([str(x).startswith('EP_') for x in D['types']], dtype=bool)
    tumor_all = D['fractions'][:, ep_idx].sum(axis=1).astype(np.float32)
    frac_all = np.asarray(D['fractions'], dtype=np.float32)
    segs, spots = [], []
    diagnostics = []
    for slide in slides:
        q = A[A.slide == slide].copy()
        ix = ids.get_indexer(q.index.astype(str))
        if np.any(ix < 0):
            raise RuntimeError(f'Missing RCTD fractions for {slide}: {(ix < 0).sum()}')
        seg, spot, state = make_slide_features(q, tumor_all[ix], frac_all[ix], D['types'], slide)
        if len(seg):
            segs.append(seg)
            spots.append(spot)
            diagnostics.append({'slide': slide, 'all_n2_n5_spots': int((q.niche.isin([N2_LABEL, N5_LABEL])).sum()),
                                'interface_spots': int(state['interface'].sum()),
                                'segments_kept': len(seg),
                                'invasive_segments': int((seg.boundary_class == 'invasive_like_boundary').sum()),
                                'non_invasive_segments': int((seg.boundary_class == 'non_invasive_like_boundary').sum()),
                                'topology_threshold': TOPOLOGY_THRESHOLD,
                                'min_interface_component': MIN_INTERFACE_COMPONENT,
                                'band_bins': BAND})
    seg = pd.concat(segs, ignore_index=True)
    spot = pd.concat(spots, ignore_index=True)
    seg.to_csv(OUT / 'N2N5_topology_boundary_segments.csv', index=False)
    spot.to_csv(OUT / 'N2N5_topology_boundary_spot_assignments.csv.gz', index=False, compression='gzip')
    pd.DataFrame(diagnostics).to_csv(OUT / 'N2N5_topology_boundary_summary.csv', index=False)
    # Diagnostic feature means and class counts.
    feature_cols = ['LCF', 'FI', 'boundary_roughness', 'TSMI', 'neighborhood_entropy',
                    'outer_tumor_mean', 'outer_tumor_fraction', 'outward_extension',
                    'topology_score', 'posterior_invasive']
    means = seg.groupby(['slide', 'boundary_class'], observed=True)[feature_cols].agg(['size', 'mean', 'median']).round(5)
    means.to_csv(OUT / 'N2N5_topology_boundary_feature_summary.csv')
    print('Wrote topology boundary outputs to', OUT)
    print(pd.DataFrame(diagnostics).to_string(index=False))
    print(means.to_string())


if __name__ == '__main__':
    main()
