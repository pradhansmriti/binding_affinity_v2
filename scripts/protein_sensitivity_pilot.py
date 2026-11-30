#!/usr/bin/env python3
"""Run a small, deterministic protein-method sensitivity pilot.

Inputs are the released metadata and frozen train/validation prediction CSVs.
The first three sorted IDs from each delimiter stratum are selected before
scoring. This intentionally small convenience sample is not representative.
"""
import argparse
import csv
import subprocess
import sys
from pathlib import Path


def read_ids(path):
    with open(path, newline='') as handle:
        return [row['id'] for row in csv.DictReader(handle)]


def write_ids(path, values):
    with open(path, 'w', newline='') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['id'])
        writer.writerows((value,) for value in values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', required=True)
    parser.add_argument('--train', required=True)
    parser.add_argument('--validation', required=True)
    parser.add_argument('--output-dir', required=True)
    args = parser.parse_args()
    with open(args.metadata, newline='') as handle:
        metadata = {row['']: row for row in csv.DictReader(handle)}
    validation = sorted(read_ids(args.validation))
    single = [i for i in validation if ':' not in metadata[i]['seq']][:3]
    multi = [i for i in validation if ':' in metadata[i]['seq']][:3]
    if len(single) != 3 or len(multi) != 3:
        raise ValueError('need at least three validation IDs in each stratum')
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    train, query = output / 'training-ids.csv', output / 'query-ids.csv'
    write_ids(train, read_ids(args.train))
    write_ids(query, sorted(single + multi))
    worker = Path(__file__).with_name('protein_nearest_neighbor.py')
    for chain, order in [('reject', 'query-first'), ('strip', 'query-first'),
                         ('strip', 'metadata-order')]:
        subprocess.run([sys.executable, str(worker), '--metadata', args.metadata,
                        '--train', str(train), '--query', str(query),
                        '--chain-policy', chain, '--alignment-order', order,
                        '--output', str(output / f'{chain}-{order}.csv')], check=True)


if __name__ == '__main__':
    main()
