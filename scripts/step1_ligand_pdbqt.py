# -*- coding: utf-8 -*-
"""
Protein–Ligand Preprocessing Script
----------------------------------

Functions:
1. Copy protein PDB and ligand MOL2 files from a raw dataset
2. Remove water, salts, and solvents from protein structures
3. Convert ligands from MOL2 to PDBQT format (multi-threaded)

Requirements:
- OpenBabel (obabel)
- pandas
- Python >= 3.8
"""

import os
import subprocess
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

# ============================================================
# 🔴 USER CONFIGURATION (REQUIRED)
# ============================================================

# [INPUT 1] CSV file containing PDB IDs
# - Must contain a column named "ID"
TEST_CSV_PATH = "/path/to/your/test.csv"

# [INPUT 2] Root directory of raw PDB dataset
# Expected structure:
# raw_pdb_dir/
# └── 1a30/
#     ├── 1a30_protein.pdb
#     └── 1a30_ligand.mol2
RAW_PDB_DIR = "/path/to/raw_pdb_dataset"

# [INPUT 3] Output directory for all generated files
OUTPUT_BASE_DIR = "/path/to/output_directory"

# [INPUT 4] Number of parallel threads for ligand conversion
N_THREADS = 4

# ============================================================
# 📁 Output subdirectories (auto-created)
# ============================================================

PROTEIN_DIR = os.path.join(OUTPUT_BASE_DIR, "proteins")
LIGAND_DIR = os.path.join(OUTPUT_BASE_DIR, "ligands")
CLEAN_PROTEIN_DIR = os.path.join(OUTPUT_BASE_DIR, "clean_proteins")
PROTEIN_PDBQT_DIR = os.path.join(OUTPUT_BASE_DIR, "proteins_pdbqt")
LIGAND_PDBQT_DIR = os.path.join(OUTPUT_BASE_DIR, "ligands_pdbqt")

for d in [
    PROTEIN_DIR,
    LIGAND_DIR,
    CLEAN_PROTEIN_DIR,
    PROTEIN_PDBQT_DIR,
    LIGAND_PDBQT_DIR
]:
    os.makedirs(d, exist_ok=True)

# ============================================================
# 🧂 Residues to remove (waters, salts, solvents)
# ============================================================

REMOVE_RESIDUES = [
    "HOH", "SO4", "CL", "NA", "K",
    "PO4", "GOL", "PEG", "MPD"
]

# ============================================================
# 📥 Load PDB ID list
# ============================================================

df = pd.read_csv(TEST_CSV_PATH)
pdbid_list = df["ID"].tolist()

# ============================================================
# STEP 1: Copy protein and ligand files
# ============================================================

for pdbid in pdbid_list:
    protein_src = os.path.join(
        RAW_PDB_DIR, pdbid, f"{pdbid}_protein.pdb"
    )
    ligand_src = os.path.join(
        RAW_PDB_DIR, pdbid, f"{pdbid}_ligand.mol2"
    )

    protein_dst = os.path.join(PROTEIN_DIR, f"{pdbid}.pdb")
    ligand_dst = os.path.join(LIGAND_DIR, f"{pdbid}.mol2")

    subprocess.run(["cp", protein_src, protein_dst], check=True)
    subprocess.run(["cp", ligand_src, ligand_dst], check=True)

    print(f"[INFO] Copied protein & ligand for {pdbid}")

# ============================================================
# STEP 2: Remove waters and salts from protein PDB
# ============================================================

for pdbid in pdbid_list:
    input_pdb = os.path.join(PROTEIN_DIR, f"{pdbid}.pdb")
    output_pdb = os.path.join(CLEAN_PROTEIN_DIR, f"{pdbid}.pdb")

    with open(input_pdb) as fin, open(output_pdb, "w") as fout:
        for line in fin:
            if line.startswith(("ATOM", "HETATM")):
                if any(res in line for res in REMOVE_RESIDUES):
                    continue
            fout.write(line)

    print(f"[INFO] Cleaned protein structure: {pdbid}")

# ============================================================
# STEP 3: Convert ligands from MOL2 to PDBQT (parallel)
# ============================================================

def convert_ligand(pdbid):
    input_file = os.path.join(LIGAND_DIR, f"{pdbid}.mol2")
    output_file = os.path.join(LIGAND_PDBQT_DIR, f"{pdbid}.pdbqt")

    subprocess.run(
        ["obabel", "-i", "mol2", input_file, "-o", "pdbqt", "-O", output_file],
        check=True
    )

    print(f"[INFO] Converted ligand to PDBQT: {pdbid}")

with ThreadPoolExecutor(max_workers=N_THREADS) as executor:
    executor.map(convert_ligand, pdbid_list)

print("[DONE] All ligands converted to PDBQT format.")
