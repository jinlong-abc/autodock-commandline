#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Step 4: Extract Best Ligand Pose and Identify Nearby Residues
------------------------------------------------------------

Workflow:
1. Parse docking log to find best-scoring ligand pose.
2. Extract corresponding pose from PDBQT.
3. Load protein and ligand in PyMOL.
4. Select residues within cutoff distance of ligand.
5. Save residue list to file.

Dependencies:
- PyMOL (with pymol module)
- Python >= 3.8
- Regular expressions (re)
- Standard Python modules: os
"""

import os
import re
from pymol import cmd

# ============================================================
# 🔴 USER CONFIGURATION (must update before running)
# ============================================================

# 1️⃣ Directory containing cleaned protein PDB files
PROTEIN_DIR = "./clean_proteins"  # e.g., clean_proteins/<pdbid>_clean.pdb

# 2️⃣ Directory containing docking outputs (PDBQT + log)
DOCKING_RESULTS_DIR = "./docking_results"  # e.g., docking_results/vina/<pdbid>/out.pdbqt & log.txt

# 3️⃣ Directory to save extracted best ligand poses
OUTPUT_LIGAND_DIR = "./best_ligands"       # e.g., best_ligands/<pdbid>_best_ligand.pdb

# 4️⃣ Distance cutoff for selecting nearby residues (Å)
CUTOFF_DISTANCE = 8.0

# ============================================================
# 🛠 Setup output directory
# ============================================================

os.makedirs(OUTPUT_LIGAND_DIR, exist_ok=True)

# ============================================================
# 🔄 Main processing loop
# ============================================================

for pdbid in os.listdir(DOCKING_RESULTS_DIR):
    protein_file = os.path.join(PROTEIN_DIR, f"{pdbid}_clean.pdb")
    ligand_pdbqt_file = os.path.join(DOCKING_RESULTS_DIR, pdbid, "out.pdbqt")
    log_file = os.path.join(DOCKING_RESULTS_DIR, pdbid, "log.txt")
    output_ligand_file = os.path.join(OUTPUT_LIGAND_DIR, f"{pdbid}_best_ligand.pdb")

    # Verify input files exist
    if not (os.path.exists(protein_file) and os.path.exists(ligand_pdbqt_file) and os.path.exists(log_file)):
        print(f"[WARN] Missing files for {pdbid}, skipping...")
        continue

    # -----------------------------
    # 1️⃣ Parse log file to get best-scoring mode
    # -----------------------------
    with open(log_file) as f:
        lines = f.readlines()

    best_affinity = None
    best_mode = None
    for line in lines:
        m = re.match(r'\s*(\d+)\s+(-?\d+\.\d+)\s+', line)
        if m:
            mode = int(m.group(1))
            affinity = float(m.group(2))
            if best_affinity is None or affinity < best_affinity:
                best_affinity = affinity
                best_mode = mode

    print(f"[INFO] {pdbid}: Best mode = {best_mode}, Affinity = {best_affinity} kcal/mol")

    # -----------------------------
    # 2️⃣ Extract best ligand pose from PDBQT
    # -----------------------------
    with open(ligand_pdbqt_file) as f:
        lines = f.readlines()

    ligand_blocks = []
    block = []
    for line in lines:
        if line.startswith("MODEL"):
            block = [line]
        elif line.startswith("ENDMDL"):
            block.append(line)
            ligand_blocks.append(block)
        elif block:
            block.append(line)

    best_ligand_block = ligand_blocks[best_mode - 1]

    with open(output_ligand_file, 'w') as f:
        f.writelines(best_ligand_block)

    print(f"[INFO] Saved best ligand pose to {output_ligand_file}")

    # -----------------------------
    # 3️⃣ Use PyMOL to find nearby residues
    # -----------------------------
    cmd.reinitialize()
    cmd.load(protein_file, "protein")
    cmd.load(output_ligand_file, "ligand")

    # Select residues within cutoff distance of ligand
    selection_name = "near_ligand"
    cmd.select(selection_name, f"br. protein within {CUTOFF_DISTANCE} of ligand")

    # Extract residue identifiers
    residues = set()
    model = cmd.get_model(selection_name)
    for atom in model.atom:
        residues.add((atom.chain, atom.resi))
    residues = sorted(residues)

    print(f"[INFO] Residues within {CUTOFF_DISTANCE} Å of ligand for {pdbid}:")
    print(residues)

    # -----------------------------
    # 4️⃣ Save residue list to file
    # -----------------------------
    residue_file = os.path.join(OUTPUT_LIGAND_DIR, f"{pdbid}_nearby_residues.txt")
    with open(residue_file, "w") as f:
        for chain, resi in residues:
            f.write(f"{chain}:{resi}\n")

    print(f"[INFO] Saved nearby residues to {residue_file}")

