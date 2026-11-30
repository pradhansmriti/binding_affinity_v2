#!/usr/bin/env python3
"""Run an explicitly exploratory IFPscore candidate on copied structures.

The supplied toolkit must already contain the documented scratch compatibility
adaptations. It is NOT a recovered LP-PDBBind implementation. Every complex
is processed in its own temporary directory, because IFPscore writes caches next
to its inputs. Run in separate processes to check reproducibility.
"""
import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--toolkit', required=True, type=Path)
    parser.add_argument('--structures', required=True, type=Path)
    parser.add_argument('--ids', required=True, nargs='+')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    toolkit = args.toolkit.resolve()
    sys.path.insert(0, str(toolkit))
    from IFP import pro_lig_ifp
    params = dict(contact_bins=[(0, 4.5)], ifptype='ecfp', alg_type='classic',
                  ecfp_radius=[1, 1], heavy_atoms=1,
                  base_prop=['AtomicNumber', 'TotalConnections', 'HeavyNeighborCount', 'HCount', 'FormalCharge'],
                  hash_type='vec', idf_power=64, folding_para={'power': 7, 'counts': 1})
    modules = ['IFP.py', 'PDB_rdkit_util.py', 'PDB_rdkit_util_avg.py',
               'concave_hull.py', 'geometry_alg.py', 'pickle5.py',
               'deepchem/__init__.py', 'deepchem/feat/__init__.py',
               'deepchem/feat/rdkit_grid_featurizer.py',
               'deepchem/utils/__init__.py', 'deepchem/utils/rdkit_util.py']
    result = {'qualification': 'exploratory candidate; not verified paper implementation',
              'rdkit_version': rdBase.rdkitVersion, 'numpy_version': np.__version__,
              'python_version': sys.version, 'python_hash_seed': os.environ.get('PYTHONHASHSEED'),
              'parameters': params, 'toolkit_sha256': {name: digest(toolkit / name) for name in modules}, 'records': []}
    for ident in args.ids:
        protein = args.structures / ident / f'{ident}_protein.pdb'
        ligand = args.structures / ident / f'{ident}_ligand.sdf'
        record = {'id': ident}
        try:
            record.update(protein_sha256=digest(protein), ligand_sdf_sha256=digest(ligand))
            with tempfile.TemporaryDirectory(prefix=f'ifp-{ident}-') as tmp:
                # IFPscore constructs cache names by replacing these suffixes.
                pfile = Path(tmp) / f'{ident}_protein.pdb'
                lfile = Path(tmp) / f'{ident}_ligand.pdb'
                shutil.copyfile(protein, pfile)
                mol = Chem.MolFromMolFile(str(ligand), sanitize=False, removeHs=False)
                if mol is None:
                    raise ValueError('SDF parse failed')
                Chem.MolToPDBFile(mol, str(lfile))
                record['converted_ligand_sha256'] = digest(lfile)
                obj = pro_lig_ifp(str(pfile), str(lfile), pdb=ident, contact_bins=[(0, 4.5)])
                obj.find_contacts()
                vector = np.asarray(obj.featurize_ifp(**params))
                if vector.shape != (256,) or not np.isfinite(vector).all() or (vector < 0).any() or not np.equal(vector, np.floor(vector)).all():
                    raise ValueError('invalid candidate count fingerprint')
                values = [int(x) for x in vector]
                encoded = json.dumps(values, separators=(',', ':')).encode()
                record.update(status='ok', counts=values,
                              vector_sha256=hashlib.sha256(encoded).hexdigest(),
                              sum=int(vector.sum()), nonzero=int(np.count_nonzero(vector)))
        except Exception as exc:
            record.update(status='failed', error=f'{type(exc).__name__}: {exc}')
        result['records'].append(record)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    if any(record['status'] != 'ok' for record in result['records']):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
