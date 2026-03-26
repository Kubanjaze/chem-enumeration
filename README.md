# chem-enumeration

**Phase 29 — Chemical Enumeration from Core + R-groups**
Track 1 — Cheminformatics Core

Enumerates a virtual compound library by combining scaffold cores (with a
`[*:1]` attachment point) with a list of R-groups. Computes key properties
for each enumerated compound and reports RO5 pass/fail statistics.

## Quickstart

```bash
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt

PYTHONUTF8=1 .venv\Scripts\python main.py --cores data/cores.csv --rgroups data/rgroups.csv
```

## Input format

**data/cores.csv** — `core_name, smiles` (SMILES must contain one `[*:1]` placeholder)

**data/rgroups.csv** — `r_group_name, smiles` (R-group SMILES attached at `[*:1]`)

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--cores` | required | Cores CSV |
| `--rgroups` | required | R-groups CSV |
| `--output-dir` | `output` | Output directory |

## Outputs

| File | Description |
|---|---|
| `output/virtual_library.csv` | All enumerated compounds with MolWt, LogP, TPSA, HBD, HBA, RO5_pass |
| `output/property_scatter.png` | LogP vs MolWt scatter; RO5 pass=blue, fail=red; Lipinski limits annotated |
| `output/property_histograms.png` | Distributions of MolWt, LogP, TPSA across the virtual library |
