#!/usr/bin/env python3
"""Run the complete topology-defined N2/N5 boundary pipeline."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def read_config(path: Path) -> dict:
    with path.open() as handle:
        cfg = json.load(handle)
    base = path.parent
    for key in ('assignments', 'deconvolution_features', 'processed_data_dir', 'output_dir'):
        if key in cfg:
            p = Path(cfg[key]).expanduser()
            cfg[key] = str((base / p).resolve()) if not p.is_absolute() else str(p.resolve())
    return cfg


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='config/config.example.json',
                        help='JSON configuration file')
    parser.add_argument('--steps', nargs='+',
                        choices=['classify', 'spatial', 'compare', 'plots', 'all'],
                        default=['all'])
    args = parser.parse_args()
    cfg = read_config(Path(args.config).resolve())
    required = ['assignments', 'deconvolution_features', 'processed_data_dir']
    missing = [k for k in required if not Path(cfg[k]).exists()]
    if missing:
        raise FileNotFoundError('Missing configured paths: ' + ', '.join(missing))
    Path(cfg['output_dir']).mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    mapping = {
        'PIPELINE_ASSIGNMENTS': cfg['assignments'],
        'PIPELINE_DECONVOLUTION_FEATURES': cfg['deconvolution_features'],
        'PIPELINE_PROCESSED_DATA_DIR': cfg['processed_data_dir'],
        'PIPELINE_OUTPUT_DIR': cfg['output_dir'],
        'PIPELINE_SLIDES': ','.join(cfg.get('slides', ['P1CRC', 'P2CRC', 'P5CRC'])),
        'PIPELINE_INNER_NICHE': cfg.get('inner_niche', 'N2'),
        'PIPELINE_OUTER_NICHE': cfg.get('outer_niche', 'N5'),
        'PIPELINE_TUMOR_THRESHOLD': str(cfg.get('tumor_threshold', 0.50)),
        'PIPELINE_SEGMENT_TILE_BINS': str(cfg.get('segment_tile_bins', 32)),
        'PIPELINE_MIN_INTERFACE_COMPONENT': str(cfg.get('min_interface_component', 50)),
        'PIPELINE_BAND_BINS': str(cfg.get('band_bins', 12)),
        'PIPELINE_DE_SAMPLE_PER_CLASS_PER_SLIDE': str(cfg.get('de_sample_per_class_per_slide', 5000)),
        'PIPELINE_RANDOM_SEED': str(cfg.get('random_seed', 20270102)),
    }
    env.update(mapping)
    wanted = set(args.steps)
    if 'all' in wanted:
        wanted = {'classify', 'spatial', 'compare', 'plots'}
    scripts = {
        'classify': ROOT / 'src/topology_boundary_classification.py',
        'spatial': ROOT / 'src/plot_topology_boundary.py',
        'compare': ROOT / 'src/compare_topology_boundaries.py',
        'plots': ROOT / 'src/plot_topology_boundary_comparison.py',
    }
    for step in ('classify', 'spatial', 'compare', 'plots'):
        if step not in wanted:
            continue
        print(f'\n=== {step} ===', flush=True)
        subprocess.run([sys.executable, str(scripts[step])], env=env, check=True)
    print(f'\nPipeline completed. Results are in {cfg["output_dir"]}')


if __name__ == '__main__':
    main()
