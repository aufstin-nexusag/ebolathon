"""
Ebolathon: Compute to Cure
BDBV GP Entry Inhibition - Rowan API Pipeline

Target: Bundibugyo ebolavirus glycoprotein (GP)
Mechanism: Small molecule inhibition of GP-mediated viral entry
Binding site: DFF/inhibitor-binding cavity (conserved across filoviruses)

PDB references:
  - 6DZM: BDBV GP mucin-deleted with antibody (3.4A)
  - 6HRO: EBOV GP + inhibitor 118a (2.3A) -- DFF cavity bound
  - 6HS4: EBOV GP + inhibitor 118 (2.7A) -- DFF cavity bound, IC50 50nM
  - 5HJ3: Cleaved EBOV GP (3.3A) -- exposes receptor binding site

Usage:
  1. Get API key: https://labs.rowansci.com/account/api-keys
  2. Set environment variable: export ROWAN_API_KEY=rowan-sk-...
  3. Run: python pipeline.py
"""

import rowan
from rowan import Molecule
from dotenv import load_dotenv
import pandas as pd
import json
import os
import time

# ============================================================
# CONFIG
# ============================================================
load_dotenv()  # loads .env file into environment
rowan.api_key = os.getenv("ROWAN_API_KEY")
if not rowan.api_key:
    raise SystemExit("Missing ROWAN_API_KEY. Set it in .env or as env var.")

# Protein: BDBV GP structure from PDB
# Option A: Upload directly if you have the PDB file
# Option B: Create from PDB ID (Rowan fetches it)
PDB_ID = "6DZM"  # BDBV GP (mucin-deleted) - the actual BDBV target

# Alternative: use EBOV GP with known inhibitor-bound cavity
# PDB_ID = "6HRO"  # EBOV GP + inhibitor 118a (2.3A, high res)

# Docking pocket center and size (will be detected automatically,
# or set manually from known cavity coordinates)
# DFF cavity approximate center from 6HRO:
POCKET_CENTER = None  # Will auto-detect, or set [x, y, z]
POCKET_SIZE = None    # Will auto-detect, or set [x, y, z]

# Compounds to screen -- replace with onepot CORE SMILES
# These are known EBOV GP inhibitors as positive controls
CONTROL_COMPOUNDS = [
    # Toremifene (SERM, EC50 162nM against EBOV)
    "CCC1=CC(=CC=C1)C2=C(C(=CN2CCN(CCO)C)C3=CC=CC=C3Cl)C4=CC=CC=C42",
    # Clomiphene (SERM, EC50 2.42uM)
    "CCC(=C(C1=CC=CC=C1)C2=CC=CC=C2)C3=CC=C(C=C3)N(CCCl)CCO",
    # Benztropine (known GP binder)
    "CN1C2CCC1CC(C2)OC(=O)C(CO)(C3=CC=CC=C3)C4=CC=CC=C4",
    # Imipramine (known GP binder)
    "CN(C)CCCN1C2=CC=CC=C2SC3=C1C=CC=C3",
    # Add more from onepot CORE here
]


# ============================================================
# STEP 1: PROTEIN PREPARATION
# ============================================================
def prepare_protein(pdb_id=None, pdb_file=None):
    """
    Upload and prepare the BDBV GP protein structure.
    Rowan handles protonation, missing residues, etc.
    """
    print("=" * 60)
    print("STEP 1: Protein Preparation")
    print("=" * 60)

    if pdb_file:
        protein = rowan.upload_protein(
            pdb_file,
            name="BDBV_GP",
        )
    elif pdb_id:
        protein = rowan.create_protein_from_pdb_id(
            pdb_id,
            name="BDBV_GP",
        )
    else:
        raise ValueError("Provide either pdb_id or pdb_file")

    # Sanitize: add missing atoms, fix bond orders
    print(f"  Uploaded protein: {protein.chains}")

    # Select only chain A (BDBV GP) — 6DZM has 18 chains including non-GP
    protein.select_chains(["A"])
    print(f"  Selected chain A only: {protein.chains}")

    # Sanitize: add missing atoms, fix bond orders
    protein.sanitize()
    print("  Sanitized (added missing atoms/bond orders)")

    # Prepare: optimize protonation states at pH 7.4
    protein.prepare()
    print("  Prepared (protonation states optimized)")

    return protein


# ============================================================
# STEP 2: POCKET DETECTION
# ============================================================
def detect_pockets(protein):
    """
    Auto-detect binding pockets on the protein surface.
    Rowan uses geometry-based pocket detection.
    """
    print("\n" + "=" * 60)
    print("STEP 2: Pocket Detection")
    print("=" * 60)

    workflow = rowan.submit_pocket_detection_workflow(
        protein=protein,
        name="BDBV_GP_pockets",
    )
    result = workflow.wait_for_result().result()

    pockets = result.pockets
    print(f"  Found {len(pockets)} pockets:")
    for i, pocket in enumerate(pockets):
        print(f"    Pocket {i}: center={pocket.pocket_center}, "
              f"volume={pocket.volume} A^3")

    return pockets


# ============================================================
# STEP 3: BATCH DOCKING
# ============================================================
def batch_dock(protein, ligands, pocket, name="batch_dock"):
    """
    Screen a list of SMILES against the protein pocket.
    Uses QVina2 for fast docking.
    """
    print("\n" + "=" * 60)
    print(f"STEP 3: Batch Docking ({len(ligands)} compounds)")
    print("=" * 60)

    # Convert SMILES to stjames format if needed
    smiles_list = []
    for lig in ligands:
        if isinstance(lig, str):
            smiles_list.append(lig)
        elif hasattr(lig, 'smiles'):
            smiles_list.append(lig.smiles)

    workflow = rowan.submit_batch_docking_workflow(
        ligands=smiles_list,
        protein=protein,
        pocket=pocket,
        executable="qvina2",
        scoring_function="vina",
        name=name,
    )

    print("  Submitted. Waiting for results...")
    result = workflow.wait_for_result().fetch_latest(in_place=True)

    scores = result.data.get("best_scores", [])
    print(f"  Complete. {len(scores)} compounds docked.")

    return scores


# ============================================================
# STEP 4: STRAIN-CORRECTED DOCKING (Top Hits)
# ============================================================
def strain_corrected_dock(protein, ligand_smiles, pocket, name="strain_dock"):
    """
    Run high-quality docking with conformer search, geometry
    optimization, and strain analysis on individual compounds.
    Use this for your top 10-20 hits after batch screening.
    """
    print(f"\n  Running strain-corrected dock: {ligand_smiles[:40]}...")

    molecule = Molecule.from_smiles(ligand_smiles)

    workflow = rowan.submit_docking_workflow(
        initial_molecule=molecule,
        protein=protein,
        pocket=pocket,
        name=name,
    )

    result = workflow.wait_for_result().result()
    return result


# ============================================================
# STEP 5: BINDING AFFINITY (Boltz-2 Co-folding)
# ============================================================
def predict_binding_affinity(protein, ligand_smiles, name="affinity"):
    """
    Use Boltz-2 co-folding to predict binding affinity.
    Returns pLDDT, iPTM, and predicted Kd.
    """
    print(f"\n  Running Boltz-2 affinity: {ligand_smiles[:40]}...")

    molecule = Molecule.from_smiles(ligand_smiles)

    workflow = rowan.submit_protein_cofolding_workflow(
        protein=protein,
        ligand=molecule,
        name=name,
    )

    result = workflow.wait_for_result().result()

    # Check PoseBusters validity
    if hasattr(result, 'posebusters_valid'):
        print(f"    PoseBusters valid: {result.posebusters_valid}")
    if hasattr(result, 'affinity_score'):
        print(f"    Affinity score: {result.affinity_score}")
    if hasattr(result, 'strain'):
        print(f"    Strain: {result.strain:.2f} kcal/mol")

    return result


# ============================================================
# STEP 6: ADMET FILTERING
# ============================================================
def run_admet(ligand_smiles, name="admet"):
    """
    Predict ADMET properties: solubility, permeability,
    BBB penetration, toxicity flags.
    """
    print(f"\n  Running ADMET: {ligand_smiles[:40]}...")

    molecule = Molecule.from_smiles(ligand_smiles)

    workflow = rowan.submit_admet_workflow(
        molecule=molecule,
        name=name,
    )

    result = workflow.wait_for_result().result()
    return result


# ============================================================
# STEP 7: CONFORMATIONAL SEARCH
# ============================================================
def conformer_search(ligand_smiles, name="conf_search"):
    """
    Generate conformational ensemble to assess ligand strain
    and flexibility.
    """
    print(f"\n  Running conformer search: {ligand_smiles[:40]}...")

    molecule = Molecule.from_smiles(ligand_smiles)

    workflow = rowan.submit_conformer_search_workflow(
        initial_molecule=molecule,
        name=name,
    )

    result = workflow.wait_for_result().result()
    return result


# ============================================================
# MAIN PIPELINE
# ============================================================
def main():
    print("=" * 60)
    print("EBOLATHON: COMPUTE TO CURE")
    print("BDBV GP Entry Inhibition Pipeline")
    print("=" * 60)

    # --- Step 1: Prepare protein ---
    protein = prepare_protein(pdb_id=PDB_ID)

    # --- Step 2: Detect pockets ---
    pockets = detect_pockets(protein)

    # Select the pocket closest to the DFF cavity
    # For BDBV GP, this is typically the largest druggable pocket
    if POCKET_CENTER and POCKET_SIZE:
        pocket = [POCKET_CENTER, POCKET_SIZE]
        print(f"\n  Using manual pocket: center={POCKET_CENTER}")
    else:
        # Use the top-ranked pocket (usually largest/most druggable)
        best_pocket = pockets[0]
        # pocket_sides is a flat tuple: [cx,cy,cz,sx,sy,sz]
        ps = best_pocket.pocket_sides
        pocket = [list(ps[:3]), list(ps[3:])]
        print(f"\n  Using top pocket: center={pocket[0]}, size={pocket[1]}")

    # --- Step 3: Batch dock control compounds ---
    print("\n--- Positive Controls ---")
    control_scores = batch_dock(
        protein, CONTROL_COMPOUNDS, pocket,
        name="controls_batch"
    )

    # Print control scores
    print("\n  Control compound docking scores:")
    for smiles, score in zip(CONTROL_COMPOUNDS, control_scores):
        print(f"    {smiles[:50]:50s}  Vina: {score:.2f}")

    # --- Step 4: Screen onepot CORE compounds ---
    # REPLACE THIS with your actual onepot CORE SMILES list
    core_compounds = [
        # Paste your onepot CORE SMILES here
        # Example format:
        # "CC(=O)NC1=CC=C(O)C=C1",  # acetaminophen analog
        # "CC1=CC=C(NC(=O)C2=CC=CC=C2)C=C1",  # example
    ]

    if core_compounds:
        print(f"\n--- Screening {len(core_compounds)} CORE Compounds ---")
        core_scores = batch_dock(
            protein, core_compounds, pocket,
            name="core_batch"
        )

        # Combine results into a DataFrame
        results_df = pd.DataFrame({
            "SMILES": core_compounds,
            "docking_score": core_scores,
        })
        results_df = results_df.sort_values("docking_score")
        print("\n  Top 10 hits:")
        print(results_df.head(10).to_string(index=False))

        # --- Step 5: Rescore top hits with strain-corrected docking ---
        top_hits = results_df.head(10)["SMILES"].tolist()
        print("\n--- Strain-Corrected Docking (Top 10) ---")
        for i, smiles in enumerate(top_hits):
            try:
                dock_result = strain_corrected_dock(
                    protein, smiles, pocket,
                    name=f"strain_dock_{i}"
                )
                results_df.loc[
                    results_df["SMILES"] == smiles, "strain_score"
                ] = dock_result.scores[0].score if dock_result.scores else None
            except Exception as e:
                print(f"    Failed for {smiles[:40]}: {e}")

        # --- Step 6: ADMET on top 5 ---
        print("\n--- ADMET Filtering (Top 5) ---")
        for i, smiles in enumerate(results_df.head(5)["SMILES"]):
            try:
                admet_result = run_admet(smiles, name=f"admet_{i}")
                # Extract key properties
                props = admet_result.properties if hasattr(admet_result, 'properties') else {}
                print(f"    {smiles[:40]}: {props}")
            except Exception as e:
                print(f"    ADMET failed for {smiles[:40]}: {e}")

        # --- Step 7: Binding affinity on top 3 ---
        print("\n--- Boltz-2 Binding Affinity (Top 3) ---")
        for i, smiles in enumerate(results_df.head(3)["SMILES"]):
            try:
                aff_result = predict_binding_affinity(
                    protein, smiles, name=f"affinity_{i}"
                )
            except Exception as e:
                print(f"    Affinity failed for {smiles[:40]}: {e}")

        # --- Save results ---
        output_file = "ebolathon_results.csv"
        results_df.to_csv(output_file, index=False)
        print(f"\n{'=' * 60}")
        print(f"RESULTS SAVED TO {output_file}")
        print(f"{'=' * 60}")

    else:
        print("\n  No CORE compounds loaded. Add SMILES to core_compounds list.")
        print("  Pipeline validated with control compounds only.")

    print("\nDone. Good luck at the Ebolathon!")


if __name__ == "__main__":
    main()
