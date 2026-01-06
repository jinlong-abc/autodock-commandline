#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Batch Protein PDB → PDBQT Conversion
-----------------------------------

This script converts cleaned protein PDB files into PDBQT format
using AutoDockTools' prepare_receptor4.py executed via
UCSF Chimera's bundled Python 2.7.

Design choices:
- Python 2 is required (AutoDockTools / MolKit dependency)
- Single-threaded execution to avoid MolKit / NumPy crashes
- No pandas dependency

Requirements:
- UCSF Chimera (with AutoDockTools installed)
- Python 2.7 (bundled with Chimera)
"""

import os
import subprocess
import csv

# ============================================================
# 🔴 USER CONFIGURATION (REQUIRED BEFORE RUNNING)
# ============================================================

# [INPUT 1] CSV file containing protein IDs
# - Must contain a column named "ID"
TEST_CSV_PATH = "/path/to/your/test.csv"

# [INPUT 2] Base output directory of preprocessing pipeline
# Expected structure:
# output_base_dir/
# ├── clean_proteins/
# │   └── <pdbid>_clean.pdb
# └── proteins_pdbqt/   (will be created automatically)
OUTPUT_BASE_DIR = "/path/to/output_directory"

# [INPUT 3] Path to Chimera-bundled Python 2.7 executable
CHIMERA_PYTHON2 = "/path/to/chimera/bin/python2.7"

# [INPUT 4] Path to prepare_receptor4.py
# Usually located inside Chimera's AutoDockTools installation
PREPARE_RECEPTOR_SCRIPT = (
    "/path/to/chimera/lib/python2.7/"
    "site-packages/AutoDockTools/Utilities24/"
    "prepare_receptor4.py"
)

# ============================================================
# 📁 Derived directories (do not modify unless necessary)
# ============================================================

CLEAN_PROTEIN_DIR = os.path.join(OUTPUT_BASE_DIR, "clean_proteins")
PROTEIN_PDBQT_DIR = os.path.join(OUTPUT_BASE_DIR, "proteins_pdbqt")

if not os.path.exists(PROTEIN_PDBQT_DIR):
    os.makedirs(PROTEIN_PDBQT_DIR)

# ============================================================
# 📥 Load PDB ID list from CSV
# ============================================================

pdbid_list = []
with open(TEST_CSV_PATH, "r") as f:
    reader = csv.DictReader(f)
    for row in reader:
        pdbid_list.append(row["ID"].strip())

# ============================================================
# STEP: Convert cleaned protein PDB to PDBQT
# ============================================================

def convert_protein(pdbid):
    """
    Convert a single cleaned protein PDB file to PDBQT format.
    
    Input:
        clean_proteins/<pdbid>_clean.pdb
    Output:
        proteins_pdbqt/<pdbid>.pdbqt
    """
    input_file = os.path.join(
        CLEAN_PROTEIN_DIR, pdbid + "_clean.pdb"
    )
    output_file = os.path.join(
        PROTEIN_PDBQT_DIR, pdbid + ".pdbqt"
    )

    subprocess.call([
        CHIMERA_PYTHON2,
        PREPARE_RECEPTOR_SCRIPT,
        "-r", input_file,
        "-o", output_file,
        "-A", "checkhydrogens"
    ])

    print("[INFO] Converted protein to PDBQT:", pdbid)

# ============================================================
# 🔁 Sequential execution (intentionally single-threaded)
# ============================================================

for pdbid in pdbid_list:
    convert_protein(pdbid)

print("[DONE] All cleaned proteins have been converted to PDBQT.")
