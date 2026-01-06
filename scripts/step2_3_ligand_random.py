#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Ligand Randomization via RDKit
------------------------------

This script performs ligand perturbation for blind docking by:
1. Generating multiple RDKit conformers (ETKDG)
2. Selecting a random conformer
3. Applying random rigid-body rotation and translation
4. Exporting the ligand back to PDBQT format

Purpose:
- Increase search space for global blind docking
- Avoid initial pose bias

Requirements:
- RDKit
- OpenBabel (obabel)
- NumPy
- Python >= 3.8
"""

import os
import numpy as np
import subprocess
from rdkit import Chem
from rdkit.Chem import AllChem

# ============================================================
# 🔴 USER CONFIGURATION (OPTIONAL DEFAULTS)
# ============================================================

# Maximum translation distance (Å) for rigid-body perturbation
TRANSLATE_RANGE = 8.0

# Number of RDKit conformers to generate
NUM_CONFS = 10

# Random seed for reproducibility
RANDOM_SEED = 2024

# ============================================================
# 🔄 Coordinate perturbation utilities
# ============================================================

def randomize_coords(coords, translate_range=TRANSLATE_RANGE):
    """
    Apply random rigid-body rotation and translation to coordinates.

    Args:
        coords (np.ndarray): shape (N, 3)
        translate_range (float): max translation in Å

    Returns:
        np.ndarray: transformed coordinates
    """
    rand_angles = np.random.uniform(0, 2 * np.pi, 3)

    Rx = np.array([
        [1, 0, 0],
        [0, np.cos(rand_angles[0]), -np.sin(rand_angles[0])],
        [0, np.sin(rand_angles[0]),  np.cos(rand_angles[0])]
    ])
    Ry = np.array([
        [ np.cos(rand_angles[1]), 0, np.sin(rand_angles[1])],
        [0, 1, 0],
        [-np.sin(rand_angles[1]), 0, np.cos(rand_angles[1])]
    ])
    Rz = np.array([
        [np.cos(rand_angles[2]), -np.sin(rand_angles[2]), 0],
        [np.sin(rand_angles[2]),  np.cos(rand_angles[2]), 0],
        [0, 0, 1]
    ])

    R = Rz @ Ry @ Rx
    coords = coords @ R.T

    shift = np.random.uniform(
        -translate_range, translate_range, size=3
    )
    return coords + shift

# ============================================================
# 🧪 Core ligand randomization logic
# ============================================================

def rdkit_generate_conformer(
    pdbqt_file,
    out_file,
    num_confs=NUM_CONFS,
    seed=RANDOM_SEED
):
    """
    Generate a randomized ligand pose from a PDBQT file.

    Workflow:
        PDBQT → MOL2 → RDKit conformers → random selection
        → rigid-body perturbation → SDF → PDBQT

    Input:
        pdbqt_file (str): input ligand in PDBQT format

    Output:
        out_file (str): randomized ligand in PDBQT format
    """
    # Temporary files
    tmp_mol2 = out_file.replace(".pdbqt", "_tmp.mol2")
    tmp_sdf = out_file.replace(".pdbqt", "_tmp.sdf")

    # Convert PDBQT → MOL2
    subprocess.run(
        ["obabel", pdbqt_file, "-O", tmp_mol2],
        check=True
    )

    mol = Chem.MolFromMol2File(tmp_mol2, removeHs=False)
    if mol is None:
        raise ValueError("RDKit failed to read MOL2 file")

    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = seed

    conf_ids = AllChem.EmbedMultipleConfs(
        mol, numConfs=num_confs, params=params
    )

    # Geometry optimization
    for cid in conf_ids:
        AllChem.MMFFOptimizeMolecule(mol, confId=cid)

    # Randomly select one conformer
    chosen = np.random.choice(conf_ids)
    conf = mol.GetConformer(chosen)

    coords = np.array([
        list(conf.GetAtomPosition(i))
        for i in range(mol.GetNumAtoms())
    ])

    coords = randomize_coords(coords)

    # Update coordinates
    for i, pos in enumerate(coords):
        conf.SetAtomPosition(i, pos)

    # Write temporary SDF
    writer = Chem.SDWriter(tmp_sdf)
    writer.write(mol, confId=chosen)
    writer.close()

    # Convert back to PDBQT
    subprocess.run(
        ["obabel", tmp_sdf, "-O", out_file, "--gen3d"],
        check=True
    )

    # Cleanup
    os.remove(tmp_mol2)
    os.remove(tmp_sdf)

    print("[INFO] Generated randomized ligand:", out_file)

# ============================================================
# 🔁 Batch processing
# ============================================================

def batch_process(in_dir, out_dir):
    """
    Batch process all PDBQT ligands in a directory.

    Args:
        in_dir (str): input directory containing *.pdbqt
        out_dir (str): output directory
    """
    os.makedirs(out_dir, exist_ok=True)

    for fname in os.listdir(in_dir):
        if not fname.endswith(".pdbqt"):
            continue

        in_file = os.path.join(in_dir, fname)
        out_file = os.path.join(out_dir, fname)

        try:
            rdkit_generate_conformer(in_file, out_file)
        except Exception as e:
            print("[WARN] Skipped {}: {}".format(fname, e))

# ============================================================
# 🚀 Command-line interface
# ============================================================

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Batch ligand randomization "
                    "(RDKit conformers + rigid-body perturbation)"
    )
    parser.add_argument(
        "--in_dir", type=str, required=True,
        help="Input directory containing ligand PDBQT files"
    )
    parser.add_argument(
        "--out_dir", type=str, required=True,
        help="Output directory for randomized PDBQT files"
    )

    args = parser.parse_args()
    batch_process(args.in_dir, args.out_dir)
