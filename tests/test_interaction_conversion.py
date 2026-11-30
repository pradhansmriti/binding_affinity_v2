import importlib.util
import tempfile
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


spec = importlib.util.spec_from_file_location('conversion_audit', Path(__file__).resolve().parents[1] / 'scripts' / 'audit_interaction_ligand_conversion.py')
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class ConversionAuditTests(unittest.TestCase):
    def test_simple_explicit_hydrogen_round_trip(self):
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'ligand.sdf'
            writer = Chem.SDWriter(str(source))
            writer.write(mol)
            writer.close()
            result = audit.examine(source)
        self.assertTrue(result['index_atomic_numbers_equal'])
        self.assertEqual(result['sdf_only_bonds'], [])
        self.assertEqual(result['pdb_only_bonds'], [])
        self.assertTrue(result['sanitized_isomeric_smiles_equal'])
        self.assertLessEqual(result['max_abs_coordinate_delta_angstrom'], 0.00051)


if __name__ == '__main__':
    unittest.main()
