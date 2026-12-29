"""Minimal standalone reproduction of stale dp_distMat caching in RDKit ForceField.

Demonstrates that in both MMFF94/MMFF94s and UFF:
1. Calling ff.CalcEnergy(B) populates ForceField::dp_distMat with distances from B
   without invalidating dp_distMat on return; a subsequent no-arg ff.CalcEnergy()
   (or ff.CalcGrad()) evaluates stored coordinates A mixed with cached distances B.
2. ForceField::calcGrad(double *pos, double *grad) does not set
   df_distMatNeedsReset = true even on entry, so calling ff.CalcGrad(B) after
   ff.CalcEnergy() evaluates gradients at B mixed with cached distances from A!
"""
import platform
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem


def make_water_ff(coords, variant="MMFF94"):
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


def main():
    pts_a = [(0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)]
    pts_b = [(0.0, 0.0, 0.0), (0.97, 0.0, 0.0), (-0.24, 0.93, 0.0)]

    print(f"Python {platform.python_version()} | RDKit {rdBase.rdkitVersion} | {platform.platform()}")
    print("-" * 88)

    for variant in ("MMFF94", "MMFF94s", "UFF"):
        mol_a, ff_a = make_water_ff(pts_a, variant)
        _, ff_b_ref = make_water_ff(pts_b, variant)

        pos_a = list(ff_a.Positions())
        pos_b = list(ff_b_ref.Positions())

        e_a_true = ff_a.CalcEnergy()
        g_a_true = list(ff_a.CalcGrad())
        e_b_true = ff_b_ref.CalcEnergy()
        g_b_true = list(ff_b_ref.CalcGrad())

        # Case 1: ff_a already cached dp_distMat at A via e_a_true above.
        # Now call ff_a.CalcGrad(pos_b) directly without CalcEnergy(pos_b) first:
        g_b_stale_from_a = list(ff_a.CalcGrad(pos_b))
        max_grad_err_b = max(abs(x - y) for x, y in zip(g_b_true, g_b_stale_from_a))

        # Case 2: Call ff_a.CalcEnergy(pos_b), then no-arg ff_a.CalcEnergy() and ff_a.CalcGrad():
        e_b_on_ffa = ff_a.CalcEnergy(pos_b)
        e_a_stale_from_b = ff_a.CalcEnergy()
        g_a_stale_from_b = list(ff_a.CalcGrad())
        energy_err_a = e_a_stale_from_b - e_a_true
        max_grad_err_a = max(abs(x - y) for x, y in zip(g_a_true, g_a_stale_from_b))

        # Stored coordinates in mol_a and ff_a never moved from A:
        assert list(ff_a.Positions()) == pos_a
        assert mol_a.GetConformer().GetPositions().ravel().tolist() == pos_a

        # Passing pos_a explicitly (or calling ff_a.Initialize()) restores A's distance cache:
        e_a_restored = ff_a.CalcEnergy(pos_a)
        e_a_noarg_after = ff_a.CalcEnergy()
        assert abs(e_a_restored - e_a_true) < 1e-12
        assert abs(e_a_noarg_after - e_a_true) < 1e-12
        assert abs(e_b_on_ffa - e_b_true) < 1e-12

        print(f"[{variant}]")
        print(f"  True E(A) = {e_a_true:.12f} | True E(B) = {e_b_true:.12f} kcal/mol")
        print(f"  Case 1 — CalcGrad(B) right after CalcEnergy(): max |grad error| = {max_grad_err_b:.12e} kcal/(mol*A)")
        print(f"  Case 2 — no-arg CalcEnergy() after CalcEnergy(B): {e_a_stale_from_b:.12f} (error = {energy_err_a:+.12e} kcal/mol)")
        print(f"  Case 2 — no-arg CalcGrad()   after CalcEnergy(B): max |grad error| = {max_grad_err_a:.12e} kcal/(mol*A)")
        print()


if __name__ == "__main__":
    main()
