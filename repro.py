"""Standalone reproducer for rdkit/rdkit#10085. Each call pair uses a fresh field."""
import math
import platform

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

A = ((0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0))
B = ((0.0, 0.0, 0.0), (0.97, 0.0, 0.0), (-0.24, 0.93, 0.0))


def make_water_ff(coords, variant):
    mol = Chem.AddHs(Chem.MolFromSmiles("O"))
    conf = Chem.Conformer(3)
    for i, pt in enumerate(coords):
        conf.SetAtomPosition(i, pt)
    mol.AddConformer(conf)
    if variant == "UFF":
        ff = AllChem.UFFGetMoleculeForceField(mol)
    else:
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=variant)
        ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    ff.Initialize()
    return mol, ff


def compare_gradients(actual, expected):
    if not (len(actual) == len(expected) == 9):
        raise ValueError("Expected nine Cartesian components")
    if not all(map(math.isfinite, tuple(actual) + tuple(expected))):
        raise ValueError("A gradient contains a non-finite component")
    return max(abs(x - y) for x, y in zip(actual, expected))


def check_positions(mol, ff, expected):
    if list(ff.Positions()) != expected:
        raise AssertionError("Stored ForceField coordinates changed")
    if mol.GetConformer().GetPositions().ravel().tolist() != expected:
        raise AssertionError("Stored conformer coordinates changed")


def main():
    print(f"Python {platform.python_version()} | RDKit {rdBase.rdkitVersion} | {platform.platform()}")
    print("-" * 88)
    for variant in ("MMFF94", "MMFF94s", "UFF"):
        # Keep each parent molecule alive while the field is in use.
        mol_a, ref_a = make_water_ff(A, variant)
        mol_b, ref_b = make_water_ff(B, variant)
        pos_a = list(ref_a.Positions())
        pos_b = list(ref_b.Positions())
        e_a, g_a = ref_a.CalcEnergy(), ref_a.CalcGrad()
        e_b, g_b = ref_b.CalcEnergy(), ref_b.CalcGrad()

        m1, f1 = make_water_ff(A, variant)
        baseline = f1.CalcEnergy()
        measured_b = f1.CalcGrad(pos_b)
        err_b = compare_gradients(measured_b, g_b)

        m2, f2 = make_water_ff(A, variant)
        explicit_b = f2.CalcEnergy(pos_b)
        measured_a = f2.CalcEnergy()

        # No intervening CalcEnergy() here. It could mask a gradient regression.
        m3, f3 = make_water_ff(A, variant)
        f3.CalcEnergy(pos_b)
        grad_a = f3.CalcGrad()
        err_a = compare_gradients(grad_a, g_a)

        for mol, ff in ((mol_a, ref_a), (m1, f1), (m2, f2), (m3, f3)):
            check_positions(mol, ff, pos_a)
        check_positions(mol_b, ref_b, pos_b)
        recovered = f2.CalcEnergy(pos_a)
        again = f2.CalcEnergy()
        f3.Initialize()
        if compare_gradients(f3.CalcGrad(), g_a) > 1e-8:
            raise AssertionError("Reinitialized gradient disagrees with the reference")
        if not math.isfinite(measured_a):
            raise ValueError("Energy is non-finite")
        for value, ref in ((baseline, e_a), (explicit_b, e_b), (recovered, e_a), (again, e_a)):
            if not math.isclose(value, ref, abs_tol=1e-10, rel_tol=0):
                raise AssertionError("A control calculation disagrees with the reference")

        # Keep the output format of the original example. "True" means the fresh-field reference.
        print(f"[{variant}]")
        print(f"  True E(A) = {e_a:.12f} | True E(B) = {e_b:.12f} kcal/mol")
        print(f"  Case 1 — CalcGrad(B) right after CalcEnergy(): max |grad error| = {err_b:.12e} kcal/(mol*A)")
        print(f"  Case 2 — no-arg CalcEnergy() after CalcEnergy(B): {measured_a:.12f} (error = {measured_a-e_a:+.12e} kcal/mol)")
        print(f"  Case 2 — no-arg CalcGrad()   after CalcEnergy(B): max |grad error| = {err_a:.12e} kcal/(mol*A)")
        print()


if __name__ == "__main__":
    main()
