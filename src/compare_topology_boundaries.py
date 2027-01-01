from pathlib import Path
import os
import numpy as np
import pandas as pd
import scanpy as sc
import gseapy as gp
from scipy import sparse
from scipy.stats import mannwhitneyu

OUT = Path(os.environ.get('PIPELINE_OUTPUT_DIR', Path(__file__).resolve().parent)).resolve()
ROOT = Path(os.environ.get('PIPELINE_PROCESSED_DATA_DIR', OUT.parent)).resolve()
slides = [x for x in os.environ.get('PIPELINE_SLIDES', 'P1CRC,P2CRC,P5CRC').split(',') if x]
rng = np.random.default_rng(int(os.environ.get('PIPELINE_RANDOM_SEED', '20270102')))
DE_SAMPLE_PER_CLASS_PER_SLIDE = int(os.environ.get('PIPELINE_DE_SAMPLE_PER_CLASS_PER_SLIDE', '5000'))
classes = ['invasive_like_boundary', 'non_invasive_like_boundary']


def composition_comparison(assign):
    feature_path = Path(os.environ.get('PIPELINE_DECONVOLUTION_FEATURES', OUT / 'deconvolution_features.npz'))
    D = np.load(feature_path, allow_pickle=True, mmap_mode='r')
    ids = pd.Index(D['ids'].astype(str))
    q = assign.copy()
    ix = ids.get_indexer(q.index.astype(str))
    if np.any(ix < 0):
        raise RuntimeError(f'Missing RCTD fractions for {(ix < 0).sum()} spots')
    F = np.asarray(D['fractions'][ix], dtype=np.float32)
    types = D['types'].astype(str)
    comp = pd.DataFrame(F, columns=types, index=q.index)
    comp['boundary_class'] = q.boundary_class.to_numpy()
    comp['slide'] = q.slide.to_numpy()
    means = comp.groupby(['boundary_class'], observed=True)[types].mean()
    means.to_csv(OUT / 'topology_boundary_RCTD_composition_means.csv')
    # Spot-level descriptive test plus per-slide mean differences.
    rows = []
    for ct in types:
        x = comp.loc[comp.boundary_class.eq(classes[0]), ct].to_numpy()
        y = comp.loc[comp.boundary_class.eq(classes[1]), ct].to_numpy()
        stat, p = mannwhitneyu(x, y, alternative='two-sided')
        slide_means = comp.groupby(['slide', 'boundary_class'], observed=True)[ct].mean().unstack()
        d = slide_means.get(classes[0], pd.Series(dtype=float)) - slide_means.get(classes[1], pd.Series(dtype=float))
        rows.append({'celltype': ct, 'invasive_mean': float(x.mean()),
                     'non_invasive_mean': float(y.mean()),
                     'difference': float(x.mean() - y.mean()),
                     'fold_change': float((x.mean() + 1e-6) / (y.mean() + 1e-6)),
                     'pvalue_spot': float(p),
                     'slide_mean_difference': float(d.mean()),
                     'slide_positive_fraction': float((d > 0).mean()) if len(d) else np.nan,
                     'P1CRC_difference': float(d.get('P1CRC', np.nan)),
                     'P2CRC_difference': float(d.get('P2CRC', np.nan)),
                     'P5CRC_difference': float(d.get('P5CRC', np.nan))})
    rc = pd.DataFrame(rows)
    rc['padj_spot'] = np.minimum(rc.pvalue_spot * len(rc), 1.0)
    rc = rc.sort_values('difference', ascending=False)
    rc.to_csv(OUT / 'topology_boundary_RCTD_composition_comparison.csv', index=False)
    return comp, rc


def expression_de(assign):
    Xs, obs, genes = [], [], None
    for slide in slides:
        a = sc.read_h5ad(ROOT / slide / f'{slide}_processed.h5ad', backed='r')
        names = np.asarray(a.obs_names).astype(str)
        q = assign[assign.slide.eq(slide)]
        idx = pd.Index(names).get_indexer(q.barcode.astype(str))
        good = idx >= 0
        q = q.iloc[np.flatnonzero(good)].copy()
        idx = idx[good]
        for cl in classes:
            ii = np.flatnonzero(q.boundary_class.to_numpy() == cl)
            take = rng.choice(ii, size=min(DE_SAMPLE_PER_CLASS_PER_SLIDE, len(ii)), replace=False)
            Xs.append(a.layers['counts'][idx[take]])
            obs.extend([cl] * len(take))
        genes = np.asarray(a.var_names).astype(str) if genes is None else genes
        print(slide, 'selected spots', len(obs), flush=True)
    X = sparse.vstack(Xs, format='csr')
    ad = sc.AnnData(X=X, obs=pd.DataFrame({'boundary_class': obs}),
                    var=pd.DataFrame(index=genes))
    ad.obs['boundary_class'] = pd.Categorical(ad.obs.boundary_class, categories=classes)
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.tl.rank_genes_groups(ad, groupby='boundary_class', groups=[classes[0]],
                            reference=classes[1], method='wilcoxon', n_genes=ad.n_vars,
                            tie_correct=False, key_added='topology_boundary_de')
    de = sc.get.rank_genes_groups_df(ad, group=classes[0], key='topology_boundary_de')
    de = de.rename(columns={'names': 'gene', 'logfoldchanges': 'log2FC',
                            'pvals_adj': 'padj'})
    de.to_csv(OUT / 'topology_boundary_DE_all.csv', index=False)
    de['direction'] = np.where(de.log2FC > 0, 'invasive_like_up', 'non_invasive_like_up')
    filt = de[(de.padj < 0.05) & (de.log2FC.abs() > 0.25)].copy()
    filt.sort_values(['direction', 'padj', 'log2FC'], ascending=[True, True, False]).to_csv(
        OUT / 'topology_boundary_DE_filtered_log2FC025_padj005.csv', index=False)
    return de, filt


def enrichment(de):
    out = OUT / 'topology_boundary_enrichment'
    out.mkdir(exist_ok=True)
    all_results = []
    for label, query in [('invasive_like', de[de.log2FC > 0]),
                         ('non_invasive_like', de[de.log2FC < 0])]:
        genes = list(dict.fromkeys(query.loc[query.padj < 0.05, 'gene'].astype(str).str.upper()))
        od = out / label
        od.mkdir(exist_ok=True)
        pd.DataFrame({'gene': genes}).to_csv(od / 'input_genes.csv', index=False)
        if len(genes) < 3:
            continue
        go = gp.enrich(gene_list=genes,
                       gene_sets=['GO_Biological_Process_2023',
                                  'GO_Cellular_Component_2023',
                                  'GO_Molecular_Function_2023'],
                       outdir=None, cutoff=0.05)
        g = go.results.copy().rename(columns={'Term': 'Description', 'Overlap': 'GeneRatio',
                                              'P-value': 'pvalue', 'Adjusted P-value': 'p.adjust',
                                              'Odds Ratio': 'OddsRatio', 'Combined Score': 'Combined.Score',
                                              'Genes': 'geneID'})
        g['ONTOLOGY'] = g.Gene_set.map({'GO_Biological_Process_2023': 'BP',
                                        'GO_Cellular_Component_2023': 'CC',
                                        'GO_Molecular_Function_2023': 'MF'})
        g = g[(g.pvalue < 0.05) & (g['p.adjust'] < 0.05)].sort_values('p.adjust')
        g['direction'] = label
        g.to_csv(od / 'GO_enrichment.csv', index=False)
        k = gp.enrich(gene_list=genes, gene_sets='KEGG_2021_Human', outdir=None, cutoff=0.05)
        k = k.results.copy().rename(columns={'Term': 'Description', 'Overlap': 'GeneRatio',
                                             'P-value': 'pvalue', 'Adjusted P-value': 'p.adjust',
                                             'Odds Ratio': 'OddsRatio', 'Combined Score': 'Combined.Score',
                                             'Genes': 'geneID'})
        k = k[(k.pvalue < 0.05) & (k['p.adjust'] < 0.05)].sort_values('p.adjust')
        k['direction'] = label
        k.to_csv(od / 'KEGG_enrichment.csv', index=False)
        g2 = g.copy(); g2['database'] = 'GO'; all_results.append(g2)
        k2 = k.copy(); k2['database'] = 'KEGG'; all_results.append(k2)
        print(label, 'input genes', len(genes), 'GO', len(g), 'KEGG', len(k), flush=True)
    if all_results:
        pd.concat(all_results, ignore_index=True).to_csv(out / 'topology_boundary_GO_KEGG_all.csv', index=False)


def main():
    spots = pd.read_csv(OUT / 'N2N5_topology_boundary_spot_assignments.csv.gz')
    spots = spots[spots.boundary_class.isin(classes)].copy().set_index('spot_id')
    comp, rc = composition_comparison(spots)
    de, filt = expression_de(spots)
    enrichment(de)
    print('\nTop RCTD composition increases in invasive-like boundary')
    print(rc.head(15)[['celltype', 'invasive_mean', 'non_invasive_mean', 'difference',
                       'padj_spot', 'slide_positive_fraction']].to_string(index=False))
    print('\nTop RCTD composition increases in non-invasive-like boundary')
    print(rc.tail(15).sort_values('difference')[['celltype', 'invasive_mean', 'non_invasive_mean',
                                                   'difference', 'padj_spot', 'slide_positive_fraction']].to_string(index=False))
    print('\nFiltered DE genes', len(filt))
    print(filt.sort_values('padj').head(30)[['gene', 'log2FC', 'padj', 'direction']].to_string(index=False))


if __name__ == '__main__':
    main()
