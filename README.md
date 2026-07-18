# Ebolathon: Compute to Cure

Computational pipeline for designing antiviral candidates targeting **Bundibugyo ebolavirus (BDBV) glycoprotein (GP)**-mediated entry.

Built for the [Ebolathon hackathon](https://luma.com/2rbgfn69) (July 18, 2026, SF). Top submissions will be synthesized through [onepot CORE](https://www.onepot.ai/core) and evaluated in an entry inhibition assay.

## Target

BDBV GP mediates viral entry into host cells. The **DFF/inhibitor-binding cavity** at the GP1-GP2 interface is a conserved druggable pocket validated by crystal structures with small-molecule inhibitors (PDB: 6HRO, 6HS4). Known inhibitors include toremifene (EC50 162nM) and inhibitor 118 (IC50 50nM).

## Pipeline

```
Protein Prep (PDB 6DZM) --> Pocket Detection --> Batch Docking (CORE library)
    --> Strain-Corrected Docking (top 20) --> ADMET Filter (top 10)
    --> Boltz-2 Binding Affinity (top 5) --> Final Ranking
```

## Quick Start

```bash
# 1. Clone
git clone https://github.com/YOUR_USERNAME/ebolathon.git
cd ebolathon

# 2. Create environment
python -m venv .venv
.venv\Scripts\activate          # Windows
# source .venv/bin/activate    # macOS/Linux

# 3. Install dependencies
pip install -r requirements.txt

# 4. Set your Rowan API key in .env
#    Get one at: https://labs.rowansci.com/account/api-keys
echo ROWAN_API_KEY=rowan-sk-YOUR_KEY > .env

# 5. Verify everything works
python quickstart.py

# 6. Add your onepot CORE compounds to pipeline.py
#    (paste SMILES into the core_compounds list)

# 7. Run the full pipeline
python pipeline.py
```

## Files

| File | Purpose |
|---|---|
| `quickstart.py` | Verify API key, test protein upload + single docking |
| `pipeline.py` | Full screening pipeline: batch dock -> strain -> ADMET -> Boltz-2 |
| `CHEATSHEET.md` | API reference, target biology, hackathon timeline |
| `.env` | Your API key (gitignored, never committed) |
| `.gitignore` | Excludes secrets, venv, generated results |

## Tools Used

- **[Rowan](https://rowansci.com)** -- Molecular simulation platform (docking, FEP, ADMET, conformers)
- **[Boltz](https://boltz.bio)** -- Protein structure prediction and binding affinity (via Rowan)
- **[muni](https://muni.bio)** -- GPU tool model hub (55+ tools for structure prediction, docking, design)
- **[onepot CORE](https://www.onepot.ai)** -- 2.7B make-on-demand compounds with automated synthesis

## Target Biology Reference

| PDB | Resolution | Description |
|---|---|---|
| 6DZM | 3.4A | BDBV GP mucin-deleted + ADI-15878 Fab |
| 6HRO | 2.3A | EBOV GP + inhibitor 118a (DFF cavity) |
| 6HS4 | 2.7A | EBOV GP + inhibitor 118 (DFF cavity, IC50 50nM) |
| 5HJ3 | 3.3A | Cleaved EBOV GP (exposes RBS) |
| 7KEW | -- | BDBV GP + antibody BDBV-43 |

## License

MIT
