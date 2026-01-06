#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Batch Protein-Ligand Blind Docking
----------------------------------

Supports:
- AutoDock Vina
- Smina
- iDock

Features:
- Automatically calculates protein bounding box center & size
- Generates per-case output directory with log and docked ligand
- Handles multiple proteins/ligands in batch

Dependencies:
- Python >= 3.8
- Biopandas
- OpenBabel (optional for ligand preprocessing)
- Vina / Smina / iDock installed in PATH
"""

import os
import argparse
import subprocess
import numpy as np
from biopandas.pdb import PandasPdb

# ============================================================
# 🔴 USER CONFIGURATION (RUNNING PRE-REQUISITES)
# ============================================================

# 1️⃣ Docking tool: 'vina', 'smina', or 'idock'
# 2️⃣ Directory structure assumptions:
#    proteins_pdbqt/      - prepared protein PDBQT files
#    clean_proteins/      - cleaned protein PDB files (used to compute box)
#    ligands_pdbqt/       - ligand PDBQT files
# Output directory will contain subfolders per protein
# Each subfolder: config.txt, out.pdbqt, log.txt

# Default parameters (can be overridden via CLI)
DEFAULT_EXHAUSTIVENESS = 16
DEFAULT_NUM_MODES = 20
DEFAULT_SEED = 2024
DEFAULT_MARGIN = 10  # Å added to bounding box size

# ============================================================
# 🧮 Protein box calculation
# ============================================================

def get_protein_center(pdb_file):
    """Calculate protein bounding box center"""
    ppdb = PandasPdb().read_pdb(pdb_file)
    coords = ppdb.df['ATOM'][['x_coord','y_coord','z_coord']].values
    min_xyz = coords.min(axis=0)
    max_xyz = coords.max(axis=0)
    return tuple((min_xyz + max_xyz) / 2)

def get_box_size(pdb_file, margin=DEFAULT_MARGIN):
    """Calculate bounding box size with margin"""
    ppdb = PandasPdb().read_pdb(pdb_file)
    coords = ppdb.df['ATOM'][['x_coord','y_coord','z_coord']].values
    min_xyz = coords.min(axis=0)
    max_xyz = coords.max(axis=0)
    return tuple(max_xyz - min_xyz + margin)

# ============================================================
# 🔄 Docking runner
# ============================================================

def run_docking(tool, proteins_dir, clean_proteins_dir, ligands_dir, out_dir,
                exhaustiveness=DEFAULT_EXHAUSTIVENESS,
                num_modes=DEFAULT_NUM_MODES,
                seed=DEFAULT_SEED):

    os.makedirs(out_dir, exist_ok=True)

    for prot_file in sorted(os.listdir(proteins_dir)):
        if not prot_file.endswith(".pdbqt"):
            continue
        base = os.path.splitext(prot_file)[0]

        prot_pdbqt_path = os.path.join(proteins_dir, prot_file)
        prot_clean_path = os.path.join(clean_proteins_dir, base + "_clean.pdb")
        lig_path = os.path.join(ligands_dir, base + ".pdbqt")

        if not os.path.exists(lig_path):
            print(f"[WARN] Ligand not found for {base}, skipping.")
            continue

        # Create output case folder
        case_dir = os.path.join(out_dir, base)
        os.makedirs(case_dir, exist_ok=True)

        # Compute box
        cx, cy, cz = get_protein_center(prot_clean_path)
        sx, sy, sz = get_box_size(prot_clean_path)

        if tool in ["vina", "smina"]:
            # Write config file
            config_file = os.path.join(case_dir, "config.txt")
            with open(config_file, "w") as f:
                f.write(f"receptor = {prot_pdbqt_path}\n")
                f.write(f"ligand = {lig_path}\n")
                f.write(f"center_x = {cx}\ncenter_y = {cy}\ncenter_z = {cz}\n")
                f.write(f"size_x = {sx}\nsize_y = {sy}\nsize_z = {sz}\n")
                f.write(f"out = {os.path.join(case_dir, 'out.pdbqt')}\n")
                f.write(f"log = {os.path.join(case_dir, 'log.txt')}\n")

            cmd = [tool, "--config", config_file,
                   "--exhaustiveness", str(exhaustiveness),
                   "--num_modes", str(num_modes)]

        elif tool == "idock":
            cmd = ["idock",
                   "--receptor", prot_pdbqt_path,
                   "--ligand", lig_path,
                   "--center_x", str(cx),
                   "--center_y", str(cy),
                   "--center_z", str(cz),
                   "--size_x", str(sx),
                   "--size_y", str(sy),
                   "--size_z", str(sz),
                   "--seed", str(seed),
                   "--num_modes", str(num_modes),
                   "--out", os.path.join(case_dir, "out.pdbqt"),
                   "--log", os.path.join(case_dir, "log.txt")]
        else:
            raise ValueError("[ERROR] Tool must be one of: vina, smina, idock")

        print(f"[INFO] Running {tool} for {base} ...")
        subprocess.run(cmd)

    print(f"[DONE] All docking tasks completed. Results in {out_dir}")

# ============================================================
# 🔧 Command-line interface
# ============================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Batch protein-ligand blind docking (vina/smina/idock)"
    )
    parser.add_argument("--tool", type=str, required=True,
                        choices=["vina","smina","idock"],
                        help="Docking tool to use")
    parser.add_argument("--proteins", type=str, required=True,
                        help="Protein PDBQT directory")
    parser.add_argument("--clean_proteins", type=str, required=True,
                        help="Clean protein PDB directory (for box calculation)")
    parser.add_argument("--ligands", type=str, required=True,
                        help="Ligand PDBQT directory")
    parser.add_argument("--out", type=str, required=True,
                        help="Output directory for docking results")
    parser.add_argument("--exhaustiveness", type=int, default=DEFAULT_EXHAUSTIVENESS)
    parser.add_argument("--num_modes", type=int, default=DEFAULT_NUM_MODES)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    run_docking(
        args.tool,
        args.proteins,
        args.clean_proteins,
        args.ligands,
        args.out,
        exhaustiveness=args.exhaustiveness,
        num_modes=args.num_modes,
        seed=args.seed
    )
