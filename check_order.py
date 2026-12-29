"""Standalone regression checks for rdkit/rdkit#10085.

Run with python check_order.py. Each subtest starts with fresh objects.
A failing assertion reports a discrepancy. No minimization or data files.
"""
import math
import unittest

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

A = (0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0)
B = (0.0, 0.0, 0.0, 0.97, 0.0, 0.0, -0.24, 0.93, 0.0)


def water(variant, coords):
    mol = Chem.AddHs(Chem.MolFromSmiles("O"))
    conf = Chem.Conformer(3)
    for i in range(3):
        conf.SetAtomPosition(i, coords[3 * i : 3 * i + 3])
    mol.AddConformer(conf)
    if variant == "UFF":
        ff = AllChem.UFFGetMoleculeForceField(mol)
    else:
        prop = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=variant)
        ff = AllChem.MMFFGetMoleculeForceField(mol, prop)
    ff.Initialize()
    return mol, ff


def read(ff, op):
    # A is the stored geometry. B is always supplied explicitly.
    args = (list(B),) if op[1] == "B" else ()
    if op[0] == "E":
        return (ff.CalcEnergy(*args),)
    return tuple(ff.CalcGrad(*args))


class TestOrder(unittest.TestCase):
    def test_independent_call_pairs(self):
        for variant in ("MMFF94", "MMFF94s", "UFF"):
            for first in ("EA", "GA", "EB", "GB"):
                for second in ("EA", "GA", "EB", "GB"):
                    with self.subTest(variant=variant, first=first, second=second):
                        mol, ff = water(variant, A)
                        ref_mol, ref = water(variant, A if second[1] == "A" else B)
                        expected = read(ref, second[0] + "A")
                        read(ff, first)
                        actual = read(ff, second)
                        self.assertEqual(tuple(ff.Positions()), A)
                        self.assertEqual(len(actual), 1 if second[0] == "E" else 9)
                        self.assertEqual(len(actual), len(expected))
                        self.assertTrue(all(map(math.isfinite, actual + expected)))
                        error = max(abs(x - y) for x, y in zip(actual, expected))
                        self.assertLessEqual(error, 1e-10 if second[0] == "E" else 1e-8)


if __name__ == "__main__":
    print("RDKit", rdBase.rdkitVersion, flush=True)
    unittest.main()
