# Phase 29 — Chemical Enumeration from Core + R-groups

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-26
**Track:** Track 1 — Cheminformatics Core
**Tier:** Standard (3–5 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib

---

## 1. Project Overview

### Goal

Enumerate a virtual compound library by combining scaffold cores (marked with
`[*:1]` attachment points) with a list of R-groups. Compute key properties
for every enumerated compound and report library-level statistics (size,
RO5 pass rate, property distributions).

```bash
python main.py --cores data/cores.csv --rgroups data/rgroups.csv
```

Outputs:
- `output/virtual_library.csv` — all enumerated compounds with properties
- `output/property_scatter.png` — LogP vs MolWt; RO5 limits annotated
- `output/property_histograms.png` — distributions of MolWt, LogP, TPSA

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Virtual library enumeration | `AllChem.ReplaceSubstructs(core, dummy_query, rg_mol)` |
| Attachment point convention | `[*:1]` in core SMILES maps to RDKit dummy atom (#0) |
| Library-level property profiling | Mean/min/max of MolWt, LogP, TPSA across all enumerated compounds |
| RO5 pass/fail at scale | Flag each compound; report % compliant |

---

## Key Concepts
- **Virtual library enumeration**: Combinatorial generation of compounds by attaching R-groups to scaffold cores at defined attachment points
- **Dummy atom replacement**: `AllChem.ReplaceSubstructs(core, Chem.MolFromSmarts("[#0]"), rg_mol, replaceAll=True)` swaps `[*:1]` placeholder atoms with R-group fragments
- **Attachment point convention**: `[*:1]` in core SMILES maps to RDKit dummy atom (atomic number 0), queried via `[#0]` SMARTS pattern
- **Library-level property profiling**: Aggregate statistics (mean/min/max of MolWt, LogP, TPSA) across all enumerated compounds characterize the chemical space covered
- **RO5 compliance at scale**: Batch application of Lipinski filters (MW <= 500, LogP <= 5, HBD <= 5, HBA <= 10) to every enumerated compound reports library-wide drug-likeness rate

---

## 2. Architecture

```
chem-enumeration/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   ├── cores.csv          — 3 scaffold cores with [*:1] placeholder
│   └── rgroups.csv        — 20 R-groups
└── output/
    ├── virtual_library.csv
    ├── property_scatter.png
    └── property_histograms.png
```

---

## 3. Input Files

### `data/cores.csv`
```
core_name,smiles
benz_core,C=CC(=O)Nc1ccc([*:1])cc1
naph_core,C=CC(=O)Nc1ccc2ccccc2c([*:1])1
quin_core,[*:1]c1ccc2ncccc2c1
```

### `data/rgroups.csv`
20 R-groups: H, F, Cl, Br, CF3, CN, NO2, Me, Et, iPr, OMe, OEt, OH, NH2,
NHMe, NMe2, SMe, SO2Me, CONH2, COOMe

---

## 4. Enumeration Logic

```python
DUMMY_QUERY = Chem.MolFromSmarts("[#0]")
products = AllChem.ReplaceSubstructs(core_mol, DUMMY_QUERY, rg_mol, replaceAll=True)
prod_mol = Chem.RemoveHs(products[0])
smi = Chem.MolToSmiles(prod_mol)
```

For each (core, R-group) pair:
1. Replace dummy atom with R-group fragment
2. Remove explicit H atoms
3. Canonicalize SMILES
4. Compute MolWt, LogP, TPSA, HBD, HBA
5. Flag RO5 pass: MW≤500, LogP≤5, HBD≤5, HBA≤10

---

## 5. Expected vs Actual Results

| Metric | Expected | Actual |
|---|---|---|
| Total enumerated | 3×20=60 | **60** |
| RO5 pass | ~70–80% | **100%** (all fragments are small) |
| Mean MolWt | ~250 | **195.7 Da** |
| Mean LogP | ~2.5 | **2.5** |
| Mean TPSA | ~50 | **36.2 Å²** |

### Key insights
- 100% RO5 pass — all 3 cores are small acrylamide/heteroaryl fragments (MW≤200 without R-group); even the heaviest R-group (COOMe) produces MW=276 Da
- Mean MW=195.7 places this firmly in lead-like space (MW≤350)
- LogP range 0.9–4.1 — well controlled; no compound exceeds LogP=5
- TPSA range 12.9–72.2 — polar R-groups (SO2Me, CONH2, OH) push TPSA up but stay well below 140

### Deviations from plan
- None — clean first run

---

## 6. Verification Checklist

```bash
python main.py --cores data/cores.csv --rgroups data/rgroups.csv
# Expected: 60 enumerated, 100% RO5 pass, 3 output files
```

---

## 7. Risks / Assumptions / Next Step

**Risks:**
- `[*:1]` in SMILES maps to atomic number 0 (dummy atom) — queried via `[#0]` SMARTS
- `replaceAll=True` needed if core has one dummy atom; omit if multi-attachment

**Next step:** Phase 30 — Lead-likeness vs Drug-likeness Comparison
