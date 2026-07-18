"""
Quick-start script for Ebolathon.
Run this first to verify your Rowan API key works and test with
a single compound before running the full pipeline.
"""

import rowan
from rowan import Molecule
from dotenv import load_dotenv
import os

load_dotenv()
rowan.api_key = os.getenv("ROWAN_API_KEY")

# ============================================================
# 1. Check API key
# ============================================================
print("Checking Rowan API key...")
if not rowan.api_key:
    print("  ERROR: ROWAN_API_KEY not found.")
    print("  Create a .env file with: ROWAN_API_KEY=rowan-sk-...")
    exit(1)

try:
    user = rowan.whoami()
    print(f"  Logged in as: {user}")
    print(f"  Credits: {user.credits_available_string()}")
except Exception as e:
    print(f"  ERROR: {e}")
    exit(1)

# ============================================================
# 2. Test: Upload BDBV GP from PDB
# ============================================================
print("\nUploading BDBV GP (PDB: 6DZM)...")
protein = rowan.create_protein_from_pdb_id("6DZM", name="BDBV_GP_test")
print(f"  Chains: {protein.chains}")

# Select only chain A (BDBV GP) — 6DZM has 18 chains including non-GP
protein.select_chains(["A"])
print(f"  Selected chain A only: {protein.chains}")

# Sanitize and prepare
protein.sanitize()
protein.prepare()
print("  Protein prepared (sanitize + prepare done)")

# ============================================================
# 3. Test: Pocket detection
# ============================================================
print("\nDetecting pockets...")
pocket_wf = rowan.submit_pocket_detection_workflow(
    protein=protein,
    name="test_pocket",
)
pocket_result = pocket_wf.wait_for_result().result()
pockets = pocket_result.pockets
print(f"  Found {len(pockets)} pockets")
for i, p in enumerate(pockets[:3]):
    print(f"    Pocket {i}: center={p.pocket_center}, volume={p.volume} A^3")

# ============================================================
# 4. Test: Single docking (known inhibitor)
# ============================================================
print("\nTest docking: toremifene (known EBOV GP inhibitor)...")
toremifene = "CCC1=CC(=CC=C1)C2=C(C(=CN2CCN(CCO)C)C3=CC=CC=C3Cl)C4=CC=CC=C42"
molecule = Molecule.from_smiles(toremifene)

best_pocket = pockets[0]
# pocket_sides is a flat tuple of floats: [cx, cy, cz, sx, sy, sz]
# Convert to [[cx,cy,cz],[sx,sy,sz]] format for batch docking
ps = best_pocket.pocket_sides
pocket_coords = [list(ps[:3]), list(ps[3:])]
print(f"  Pocket coords: center={pocket_coords[0]}, size={pocket_coords[1]}")

dock_wf = rowan.submit_batch_docking_workflow(
    ligands=[toremifene],
    protein=protein,
    pocket=pocket_coords,
    executable="qvina2",
    scoring_function="vina",
    name="test_dock",
)
dock_result = dock_wf.wait_for_result().fetch_latest(in_place=True)
scores = dock_result.data.get("best_scores", [])
print(f"  Toremifene docking score: {scores}")

# ============================================================
# 5. Test: ADMET
# ============================================================
print("\nTest ADMET on toremifene...")
admet_wf = rowan.submit_admet_workflow(
    molecule=molecule,
    name="test_admet",
)
admet_result = admet_wf.wait_for_result().result()
print(f"  ADMET properties: {admet_result.properties}")

print("\n" + "=" * 50)
print("ALL TESTS PASSED")
print("You're ready to run pipeline.py")
print("=" * 50)
