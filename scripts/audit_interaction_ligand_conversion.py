#!/usr/bin/env python3
"""Audit RDKit SDF-to-PDB round trips for exploratory IFPscore inputs.

Writes only to a fresh temporary directory. Atom-index comparisons assume RDKit
preserves atom order; element/connectivity mismatches explicitly flag failure.
This audit does not establish equivalence to the authors' preparation.
"""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bonds(mol):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): b
            for b in mol.GetBonds()}


def atom_record(atom):
    return {"element": atom.GetAtomicNum(), "isotope": atom.GetIsotope(),
            "formal_charge": atom.GetFormalCharge(),
            "explicit_hydrogens": atom.GetNumExplicitHs(),
            "chiral_tag": str(atom.GetChiralTag()),
            "cip": atom.GetProp('_CIPCode') if atom.HasProp('_CIPCode') else None}


def examine(path):
    src = Chem.MolFromMolFile(str(path), sanitize=False, removeHs=False)
    if src is None:
        raise ValueError('SDF parse failed')
    with tempfile.TemporaryDirectory(prefix='ifp-ligand-audit-') as tmp:
        out = Path(tmp) / 'ligand.pdb'
        Chem.MolToPDBFile(src, str(out))
        dst = Chem.MolFromPDBFile(str(out), sanitize=False, removeHs=False)
        if dst is None:
            raise ValueError('PDB parse failed')
        pdb_hash = sha256(out)
    coords1 = src.GetConformer().GetPositions()
    coords2 = dst.GetConformer().GetPositions()
    original_bonds, converted_bonds = bonds(src), bonds(dst)
    common = original_bonds.keys() & converted_bonds.keys()
    changes = []
    for key in sorted(common):
        first, second = original_bonds[key], converted_bonds[key]
        a = (str(first.GetBondType()), str(first.GetStereo()))
        b = (str(second.GetBondType()), str(second.GetStereo()))
        if a != b:
            changes.append({'atoms': list(key), 'sdf': a, 'pdb': b})
    raw_atoms = []
    for i, (a, b) in enumerate(zip(src.GetAtoms(), dst.GetAtoms())):
        before, after = atom_record(a), atom_record(b)
        if before != after:
            raw_atoms.append({'index': i, 'sdf': before, 'pdb': after})
    # Sanitize copies to compare chemical representation after aromaticity and
    # stereochemistry perception. Retain raw comparisons as well.
    s1, s2 = Chem.Mol(src), Chem.Mol(dst)
    Chem.SanitizeMol(s1)
    Chem.SanitizeMol(s2)
    Chem.AssignStereochemistry(s1, cleanIt=True, force=True)
    Chem.AssignStereochemistry(s2, cleanIt=True, force=True)
    smiles1 = Chem.MolToSmiles(s1, isomericSmiles=True)
    smiles2 = Chem.MolToSmiles(s2, isomericSmiles=True)
    return {'source_sha256': sha256(path), 'converted_pdb_sha256': pdb_hash,
            'sdf_atoms': src.GetNumAtoms(), 'pdb_atoms': dst.GetNumAtoms(),
            'index_atomic_numbers_equal': [a.GetAtomicNum() for a in src.GetAtoms()] == [a.GetAtomicNum() for a in dst.GetAtoms()],
            'sdf_only_bonds': sorted(map(list, original_bonds.keys() - converted_bonds.keys())),
            'pdb_only_bonds': sorted(map(list, converted_bonds.keys() - original_bonds.keys())),
            'raw_atom_differences': raw_atoms, 'raw_bond_differences': changes,
            'max_abs_coordinate_delta_angstrom': float(np.max(np.abs(coords1-coords2))) if coords1.shape == coords2.shape else None,
            'sdf_isomeric_smiles': smiles1, 'pdb_isomeric_smiles': smiles2,
            'sanitized_isomeric_smiles_equal': smiles1 == smiles2}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sdf', nargs='+', type=Path)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    results = []
    for path in args.sdf:
        try:
            results.append({'path': str(path), 'status': 'ok', **examine(path)})
        except Exception as exc:
            results.append({'path': str(path), 'status': 'failed', 'error': f'{type(exc).__name__}: {exc}'})
    args.output.write_text(json.dumps({'rdkit_version': rdBase.rdkitVersion, 'results': results}, indent=2) + '\n')
    if any(record['status'] != 'ok' for record in results):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
