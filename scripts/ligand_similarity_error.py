#!/usr/bin/env python3
"""Exploratory frozen-model error vs nearest-training ligand similarity."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read_unique(path, id_field):
    with path.open(newline='') as fh:
        rows = list(csv.DictReader(fh))
    result = {}
    for row in rows:
        key = row[id_field].strip().lower()
        if not key or key in result:
            raise ValueError(f'{path}: empty or duplicate ID {key!r}')
        result[key] = row
    return result


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--similarity-dir', type=Path, required=True)
    p.add_argument('--internal-run', type=Path, required=True)
    p.add_argument('--bdb-run', type=Path, required=True)
    p.add_argument('--output-prefix', type=Path, required=True)
    args = p.parse_args()
    groups = [('validation', 'val', args.internal_run), ('test', 'test', args.internal_run), ('bdb2020', 'predictions', args.bdb_run)]
    bins = [0, 0.4, 0.6, 0.8, 1.0]
    rng = np.random.default_rng(20261130)
    report = {'analysis': 'Exploratory; bins chosen before inspecting this analysis; not confirmatory', 'seeds': [0, 1, 2], 'bins': bins, 'bootstrap': {'resamples': 2000, 'seed': 20261130, 'unit': 'complex', 'interval': 'percentile 95%', 'estimand': 'RMSE pooling squared errors across three seeds; fixed models'}, 'cohorts': {}}
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), sharey=True)
    for ax, (cohort, stem, run) in zip(axes, groups):
        simpath = args.similarity_dir / f'ligand-{cohort}-rdkit2023.csv'
        similarities = read_unique(simpath, 'query_id')
        paths = [run / f'{stem}-seed-{seed}.csv' for seed in range(3)]
        preds = [read_unique(path, 'id') for path in paths]
        ids = set(similarities)
        for path, rows in zip(paths, preds):
            if set(rows) != ids:
                raise ValueError(f'{cohort}: ID mismatch in {path}; missing {len(ids-set(rows))}, extra {len(set(rows)-ids)}')
        ids = sorted(ids)
        sims = np.array([float(similarities[k]['similarity']) for k in ids])
        if any(similarities[k]['status'] != 'ok' for k in ids) or not np.isfinite(sims).all() or ((sims < 0) | (sims > 1)).any():
            raise ValueError(f'{cohort}: invalid similarity or status')
        labels = np.array([[float(rows[k]['label_p_affinity']) for rows in preds] for k in ids])
        values = np.array([[float(rows[k]['prediction_p_affinity']) for rows in preds] for k in ids])
        if not np.isfinite(labels).all() or not np.isfinite(values).all() or not np.allclose(labels, labels[:, :1], rtol=0, atol=1e-12):
            raise ValueError(f'{cohort}: invalid or inconsistent labels/predictions')
        sq = (values - labels) ** 2
        out = {'n': len(ids), 'inputs_sha256': {path.name: sha(path) for path in [simpath, *paths]}, 'bins': []}
        for i, (lo, hi) in enumerate(zip(bins[:-1], bins[1:])):
            mask = (sims >= lo) & ((sims <= hi) if i == len(bins)-2 else (sims < hi))
            subset = sq[mask]
            item = {'range': f'[{lo},{hi}{"]" if i == len(bins)-2 else ")"}', 'n': int(mask.sum())}
            if len(subset):
                per_complex = subset.mean(axis=1)
                estimate = float(np.sqrt(per_complex.mean()))
                samples = rng.integers(0, len(subset), size=(2000, len(subset)))
                low, high = np.percentile(np.sqrt(per_complex[samples].mean(axis=1)), [2.5, 97.5])
                item.update(pooled_rmse=estimate, bootstrap_95_ci=[float(low), float(high)], per_seed_rmse=np.sqrt(subset.mean(axis=0)).tolist())
                ax.errorbar(i, estimate, yerr=[[estimate-low], [high-estimate]], fmt='o', capsize=4, color='#245f8c')
                ax.annotate(f'n={len(subset)}', (i, estimate), xytext=(0, 8), textcoords='offset points', ha='center', fontsize=8)
            out['bins'].append(item)
        report['cohorts'][cohort] = out
        ax.set_xlim(-0.3, 3.3)
        ax.set_title(f'{cohort} (n={len(ids)})')
        ax.set_xticks(range(4), ['0–<0.4', '0.4–<0.6', '0.6–<0.8', '0.8–1.0'], rotation=25, ha='right')
        ax.set_xlabel('Nearest-training ligand Dice similarity')
        ax.grid(axis='y', alpha=0.25)
    axes[0].set_ylabel('Pooled RMSE (p-affinity units)')
    fig.suptitle('Exploratory ligand similarity and frozen-model error\n95% complex bootstrap intervals; fixed model seeds')
    fig.tight_layout()
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(args.output_prefix)+'.png', dpi=180)
    Path(str(args.output_prefix)+'.json').write_text(json.dumps(report, indent=2) + '\n')

if __name__ == '__main__':
    main()
