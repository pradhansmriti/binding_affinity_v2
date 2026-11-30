"""Compare an upstream-prepared IGN example pocket with a center-distance selection.

Only unpickle trusted inputs. This diagnostic does not reproduce Chimera's
selection semantics and must not be used as validated benchmark preprocessing.
"""
import argparse
import hashlib
import json
import pickle
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase


def residue(atom):
    info = atom.GetPDBResidueInfo()
    if info is None:
        raise ValueError('protein atom lacks PDB residue information')
    return (info.GetChainId().strip(), info.GetResidueNumber(),
            info.GetInsertionCode().strip(), info.GetResidueName().strip())


def atom_key(atom):
    info = atom.GetPDBResidueInfo()
    return residue(atom) + (info.GetName(), info.GetAltLoc())


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protein', required=True, type=Path)
    parser.add_argument('--ligand', required=True, type=Path)
    parser.add_argument('--example', required=True, type=Path)
    parser.add_argument('--cutoff', type=float, default=10.0)
    args = parser.parse_args()
    if args.cutoff <= 0:
        parser.error('cutoff must be positive')
    protein = Chem.MolFromPDBFile(str(args.protein), sanitize=False, removeHs=False)
    ligand = Chem.MolFromMolFile(str(args.ligand))
    with args.example.open('rb') as stream:
        reference_ligand, pocket = pickle.load(stream)
    if any(m is None or m.GetNumConformers() == 0 for m in (protein, ligand, reference_ligand, pocket)):
        raise ValueError('all molecules must parse and contain coordinates')
    lp = ligand.GetConformer().GetPositions()
    rp = reference_ligand.GetConformer().GetPositions()
    if lp.shape != rp.shape or not np.isfinite(lp).all() or not np.isfinite(rp).all():
        raise ValueError('ligand coordinate shapes or values differ')
    if [a.GetSymbol() for a in ligand.GetAtoms()] != [a.GetSymbol() for a in reference_ligand.GetAtoms()]:
        raise ValueError('ligand atom order or elements differ')
    displacement = np.linalg.norm(lp-rp, axis=1)
    if displacement.max(initial=0) > 1e-3:
        raise ValueError('reference ligand coordinates do not match ligand file')
    coords = protein.GetConformer().GetPositions()
    protein_atoms = {atom_key(atom): idx for idx, atom in enumerate(protein.GetAtoms())}
    if len(protein_atoms) != protein.GetNumAtoms():
        raise ValueError('protein atom identifiers are not unique')
    pocket_coords = pocket.GetConformer().GetPositions()
    if any(atom_key(atom) not in protein_atoms for atom in pocket.GetAtoms()):
        raise ValueError('reference pocket contains atoms absent from protein')
    pocket_displacement = max((np.linalg.norm(pocket_coords[i] - coords[protein_atoms[atom_key(atom)]])
                               for i, atom in enumerate(pocket.GetAtoms())), default=0.0)
    if pocket_displacement > 1e-3:
        raise ValueError('reference pocket coordinates do not match protein')
    heavy_ligand = lp[[a.GetAtomicNum() > 1 for a in ligand.GetAtoms()]]
    if not len(heavy_ligand):
        raise ValueError('ligand has no heavy atoms')
    mind = np.linalg.norm(coords[:, None, :] - heavy_ligand[None, :, :], axis=2).min(axis=1)
    minima = {}
    for atom, dist in zip(protein.GetAtoms(), mind):
        if atom.GetAtomicNum() > 1:
            key = residue(atom)
            minima[key] = min(minima.get(key, float('inf')), float(dist))
    observed = {residue(a) for a in pocket.GetAtoms() if a.GetAtomicNum() > 1}
    missing_in_protein = observed - minima.keys()
    if missing_in_protein:
        raise ValueError(f'reference residues absent in protein: {sorted(missing_in_protein)}')
    selected = {key for key, dist in minima.items() if dist < args.cutoff}
    def detail(keys):
        return [{'chain': k[0], 'number': k[1], 'insertion': k[2], 'name': k[3],
                 'minimum_heavy_atom_distance_angstrom': round(minima[k], 6)} for k in sorted(keys)]
    result = {'inputs_sha256': {name: sha256(getattr(args, name)) for name in ('protein', 'ligand', 'example')},
              'rdkit_version': rdBase.rdkitVersion, 'selection': 'whole residues with any heavy atom strictly within cutoff of a ligand heavy atom',
              'cutoff_angstrom': args.cutoff, 'ligand_max_displacement_angstrom': float(displacement.max(initial=0)),
              'pocket_max_displacement_angstrom': float(pocket_displacement),
              'reference_residues': len(observed), 'selected_residues': len(selected),
              'reference_only': detail(observed-selected), 'selected_only': detail(selected-observed)}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
