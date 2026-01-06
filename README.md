# 🧬 AutoDocking Pipeline

**Automated Protein–Ligand Preprocessing, Blind Docking, and Pocket Extraction**

This repository provides a **fully automated pipeline** for protein–ligand docking, covering:

> **structure cleaning → ligand preparation → conformational perturbation → global blind docking → binding pocket extraction**

It is designed for **large-scale docking**, **method development**, and **downstream binding site analysis**.

---

## ✨ Features

* 📂 Automatic organization of protein and ligand files
* 🧹 Protein structure cleanup using **AmberTools / pdb4amber**

  * Removal of alternate conformations
  * Removal of duplicated atoms
  * Hydrogen stripping and force-field–consistent renaming
* 🔄 Conversion of proteins and ligands to **PDBQT** format (AutoDock-compatible)
* 🎲 Optional ligand coordinate & conformational perturbation
* 📦 Automatic generation of **global blind docking boxes**
* ⚡ Batch docking using **AutoDock Vina**
* 🔍 Post-docking analysis
* 🧬 Automatic extraction of **binding pocket residues (within 8 Å of ligand)**

---

## 🧪 Software Requirements

We recommend installing all dependencies via **Conda**.

| Software             | Purpose                                 |
| -------------------- | --------------------------------------- |
| **AmberTools**       | Protein structure cleanup (`pdb4amber`) |
| **AutoDockTools**    | PDB → PDBQT conversion                  |
| **AutoDock Vina**    | Blind docking                           |
| **smina** (optional) | Alternative docking/scoring             |
| **idock** (optional) | GPU-accelerated docking                 |
| **Python ≥ 3.8**     | Pipeline scripts                        |
| **RDKit** (optional) | Ligand perturbation                     |

---

## 🔧 Environment Setup

### 1️⃣ Create Conda Environment

```bash
conda create -n docking_env python=3.9
conda activate docking_env
```

### 2️⃣ Install Docking Engines

```bash
conda install -c bioconda autodock-vina
conda install -c bioconda smina
conda install -c bioconda idock
```

Verify installation:

```bash
vina --version
smina --version
idock --version
```

All three tools can coexist in the **same Conda environment**.

---

### 🔋 GPU Acceleration (Optional)

* **Vina** and **smina**: CPU only
* **idock**: supports GPU (CUDA)

To build GPU-enabled idock:

```bash
git clone https://github.com/HongjianLi/idock.git
cd idock
mkdir build && cd build
cmake .. -DUSE_CUDA=ON
make -j
```

Place the compiled `idock` binary into the Conda environment `bin/` directory.

---

## 📁 Recommended Directory Structure

```text
project_root/
├── clean_proteins/
├── ligands/
├── ligands_pdbqt/
├── docking_results/
├── pockets/
├── scripts/
│   ├── step2_1_clean_protein_2.sh
│   ├── step2_2_clean_proteins_to_pdbqt.py
│   ├── step2_3_ligand_random.py
│   ├── step3_docking_batch.py
│   └── step4_pocket_extraction.py
└── README.md
```

---

## 🚀 Workflow Overview

### **Step 1 — Protein & Ligand Preparation**

* Place protein PDB files in `clean_proteins/`
* Place ligand PDB files in `ligands/`

Convert ligands to PDBQT:

```bash
prepare_ligand4.py -l ligand.pdb -o ligand.pdbqt
```

---

### **Step 2 — Protein PDB Cleanup & Standardization**

#### **Step 2.1 — Clean Protein with pdb4amber**

Removes alternate conformations, duplicated atoms, and hydrogens:

```bash
pdb4amber -i 1a30.pdb -o receptor_clean.pdb --nohyd
```

Remove terminal atoms for proper re-construction by `tleap`:

```bash
grep -v ' HXT ' receptor_clean.pdb | grep -v ' OXT ' > 1a30_clean.pdb
```

Automated version:

```bash
./scripts/step2_1_clean_protein_2.sh
```

---

#### **Step 2.2 — Convert Protein to PDBQT**

```bash
python scripts/step2_2_clean_proteins_to_pdbqt.py
```

Uses `prepare_receptor4.py` internally.

---

### **Step 2.3 — Ligand Conformation & Coordinate Perturbation (Optional)**

To enlarge the search space for blind docking, ligand coordinates and conformations can be randomly perturbed (e.g., via RDKit):

```bash
python scripts/step2_3_ligand_random.py
```

---

### **Step 3 — Global Blind Docking**

* Automatically computes docking box based on protein bounding box
* Or uses user-defined box center and size

Batch docking with Vina:

```bash
python scripts/step3_docking_batch.py
```

---

### **Step 4 — Docking Analysis & Pocket Extraction**

* Analyze docking poses
* Extract residues within **8 Å** of docked ligand
* Output binding pocket residues for downstream analysis

```bash
python scripts/step4_pocket_extraction.py
```

---

## 📌 Notes & Best Practices

* Protein preprocessing **strongly affects docking quality**
* Blind docking is computationally expensive — consider GPU idock for large datasets
* Ligand perturbation is recommended for unbiased pocket discovery
* Extracted pockets can be used for:

  * Focused redocking
  * Pocket similarity analysis
  * Machine learning datasets
