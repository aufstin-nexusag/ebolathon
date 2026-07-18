# Ebolathon: Compute to Cheat Sheet

## Target Biology

**Bundibugyo ebolavirus (BDBV) glycoprotein (GP)**
- Mediates viral entry into host cells
- Key druggable site: **DFF/inhibitor-binding cavity** at GP1-GP2 interface
- Conserved across all ebolavirus species -- "pan-ebolavirus vulnerability"
- Small molecules binding here displace the DFF lid (D192, F193, F194 residues), destabilizing the fusion-competent conformation

### Known Inhibitors (Positive Controls)
| Compound | Target | Potency | Notes |
|---|---|---|---|
| Inhibitor 118 | DFF cavity | IC50 50 nM | Most potent known GP binder |
| Toremifene | IFL/DFF cavity | EC50 162 nM | SERM, FDA-approved |
| Clomiphene | IFL/DFF cavity | EC50 2.42 uM | SERM, FDA-approved |
| Benzylpiperazine adamantane | NPC1-RBS | Sub-uM | Different mechanism |

### Key PDB Structures
| PDB | Resolution | What |
|---|---|---|
| **6DZM** | 3.4A | BDBV GP mucin-deleted + antibody |
| **6HRO** | 2.3A | EBOV GP + inhibitor 118a (DFF cavity) |
| **6HS4** | 2.7A | EBOV GP + inhibitor 118 (DFF cavity) |
| **5HJ3** | 3.3A | Cleaved EBOV GP (exposes RBS) |
| **7KEW** | -- | BDBV GP + antibody Fab |

## Rowan API Quick Reference

### Setup
```bash
pip install rowan-python rdkit-pypi pandas
export ROWAN_API_KEY=rowan-sk-YOUR_KEY
```

### Upload Protein
```python
import rowan
protein = rowan.create_protein_from_pdb_id("6DZM", name="BDBV_GP")
protein.sanitize()
protein.prepare()
```

### Detect Pockets
```python
wf = rowan.submit_pocket_detection_workflow(protein=protein)
result = wf.wait_for_result().result()
pockets = result.pockets
```

### Batch Docking
```python
wf = rowan.submit_batch_docking_workflow(
    ligands=["SMILES1", "SMILES2", ...],
    protein=protein,
    pocket=[[cx, cy, cz], [sx, sy, sz]],  # center, size
    executable="qvina2",
    scoring_function="vina",
)
result = wf.wait_for_result().fetch_latest(in_place=True)
scores = result.data["best_scores"]
```

### ADMET
```python
from rowan import Molecule
mol = Molecule.from_smiles("CC(=O)NC1=CC=C(O)C=C1")
wf = rowan.submit_admet_workflow(molecule=mol)
result = wf.wait_for_result().result()
print(result.properties)
```

### Conformer Search
```python
wf = rowan.submit_conformer_search_workflow(initial_molecule=mol)
result = wf.wait_for_result().result()
```

### Binding Affinity (Boltz-2)
```python
wf = rowan.submit_protein_cofolding_workflow(
    protein=protein,
    ligand=mol,
)
result = wf.wait_for_result().result()
# Check: result.posebusters_valid, result.affinity_score, result.strain
```

### Strain Analysis
```python
wf = rowan.submit_strain_workflow(
    initial_molecule=mol,
    protein=protein,
    pocket=pocket,
)
result = wf.wait_for_result().result()
print(result.strain)  # kcal/mol -- lower is better
```

## Pipeline Order (for 7.5 hour hackathon)

| Time | Step | Tool | Output |
|---|---|---|---|
| 0:00-0:30 | Protein prep + pocket detection | Rowan | Validated pocket |
| 0:30-1:30 | Batch dock CORE compounds | Rowan batch docking | Ranked list |
| 1:30-2:30 | Strain-corrected dock top 20 | Rowan docking | Refined poses |
| 2:30-3:00 | ADMET filter top 10 | Rowan ADMET | Drug-like candidates |
| 3:00-4:00 | Boltz-2 affinity top 5 | Rowan/Boltz | Predicted Kd |
| 4:00-4:30 | Conformer analysis | Rowan | Strain assessment |
| 4:30-5:30 | Final ranking + rationale | Analysis | Ranked list with justification |
| 5:30-7:30 | Presentation prep | Slides/demo | Final submission |

## Scoring Criteria (What Judges Want)

1. **Novelty** -- not just repurposing known inhibitors
2. **Rationale** -- why did you pick these compounds? structural arguments
3. **Ranking quality** -- composite scoring (docking + affinity + ADMET)
4. **Feasibility** -- compounds actually synthesizable in onepot CORE
5. **Presentation** -- clear walkthrough of approach and results
