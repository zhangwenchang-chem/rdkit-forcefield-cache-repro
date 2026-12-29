# RDKit ForceField stale distance-cache reproducer

This repository contains a minimal standalone reproducer for a stale pairwise-distance cache in RDKit `ForceField` evaluation.

## Scope

The reproducer uses a three-atom water molecule and tests the public Python APIs `CalcEnergy(pos)`, `CalcGrad(pos)`, `CalcEnergy()`, and `CalcGrad()` with MMFF94, MMFF94s, and UFF.

It does not use the thesis project, external molecular data, random seeds, minimization, or network access.

## Environment used for the reference output

- Python 3.12.10
- RDKit 2026.09.3
- Windows 11 10.0.26300
- Installation: `pip install rdkit`

## Run

```text
python repro.py
```

The script prints the RDKit version, the maximum gradient discrepancies, and the stale no-argument energy values. A fresh ForceField built at the reference geometry is used as the comparison.

## Source anchor

The relevant implementation is in `Code/ForceField/ForceField.cpp` at commit `5c2e529f8fefbd0fdce88164209b19cf5a59a08f`.

https://github.com/rdkit/rdkit/blob/5c2e529f8fefbd0fdce88164209b19cf5a59a08f/Code/ForceField/ForceField.cpp#L287-L377

## Status

This is a focused bug reproducer prepared for review. It is not an RDKit patch and does not claim that every optimization run is affected.
