# RDKit ForceField distance cache reproducer

This example accompanies [RDKit issue #10085](https://github.com/rdkit/rdkit/issues/10085).
See [pull request #10091](https://github.com/rdkit/rdkit/pull/10091) for the proposed fix and its current status.

A water molecule stays at geometry A. Geometry B moves a single hydrogen by 0.01 Å. A calculation at B can change the next result at A, even though the stored coordinates stay unchanged.

## Run the example

From a Python 3.12 environment, install the pinned RDKit release and run the script.

```sh
python -m pip install -r requirements.txt
python -X utf8 repro.py
```

Once RDKit is installed, the script runs offline with no input files, random seeds or optimization.

## How to read the results

The script builds a separate force field for each pair of calls. Each result is compared with a fresh force field at the requested geometry. The output label `True` refers to this internal reference.

| First call | Immediately following call | Expected result |
| --- | --- | --- |
| `CalcEnergy()` | `CalcGrad(B)` | Gradient at B |
| `CalcEnergy(B)` | `CalcEnergy()` | Energy at A |
| `CalcEnergy(B)` | `CalcGrad()` | Gradient at A |

On affected releases, both gradient errors and the energy difference are nonzero. The script also checks that the stored coordinates stay at A and that an explicit evaluation at A or reinitialization restores the respective reference result.

The [reference output](reference_output_windows_2026.09.3.txt) is from Python 3.12.10, RDKit 2026.09.3 and Windows 11 build 26300. The same discrepancies were observed at the printed precision on Windows with RDKit 2024.09.6 and 2025.09.6. MMFF94, MMFF94s and UFF were tested. This example makes no claim about how often the problem occurs in other workloads.

The [original script and output](https://github.com/zhangwenchang-chem/rdkit-forcefield-cache-repro/tree/dcbb6d06c40e1dd46a648c0b237e8732cfcdae7a) remain available. This revision measures the two readbacks in Case 2 on separate objects. Checking the energy at A first can hide a regression in the gradient readback. The printed output is unchanged on the three releases above.

## Check a different RDKit build

With the build to be tested already active, run the following command directly.

```sh
python -X utf8 check_order.py
```

This optional regression test checks 16 ordered pairs per force field, including a direct gradient read after an external evaluation. Each pair starts on fresh objects. On the three affected releases above, 18 of the 48 subtests fail. A build that handles all these cases should pass every subtest.

For the original implementation, see [ForceField.cpp at 5c2e529](https://github.com/rdkit/rdkit/blob/5c2e529f8fefbd0fdce88164209b19cf5a59a08f/Code/ForceField/ForceField.cpp#L287-L377).

AI tools, including OpenAI Codex, assisted with drafting the example and running the checks.
