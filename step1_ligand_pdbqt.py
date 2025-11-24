# -*- coding: utf-8 -*-
import pandas as pd
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

test_csv_path = "/home/wjl/data/DTI_prj/Arch_Lab/docking_value/评估数据集准备/test.csv"
df = pd.read_csv(test_csv_path)

pdbid_list = df['ID'].tolist()

pdb_files_dir = "/home/wjl/data/DTI_prj/ChemSeqFusion/data/RAW_data/CASF/CASF-2016/coreset"

# 输出目录
base_out_dir = "/home/wjl/data/DTI_prj/Arch_Lab/docking_value"
protein_dir = os.path.join(base_out_dir, "proteins")
ligand_dir = os.path.join(base_out_dir, "ligands")
clean_protein_dir = os.path.join(base_out_dir, "clean_proteins")  # 新增：去水去盐后的 pdb
protein_pdbqt_dir = os.path.join(base_out_dir, "proteins_pdbqt")
ligand_pdbqt_dir = os.path.join(base_out_dir, "ligands_pdbqt")

# 确保目录存在
for d in [protein_dir, ligand_dir, clean_protein_dir, protein_pdbqt_dir, ligand_pdbqt_dir]:
    os.makedirs(d, exist_ok=True)

# 常见无机盐/溶剂
REMOVE_RESIDUES = ["HOH", "SO4", "CL", "NA", "K", "PO4", "GOL", "PEG", "MPD"]

# 第一步：复制 protein 和 ligand
for pdbid in pdbid_list:
    ligand_mol2_file_path = os.path.join(pdb_files_dir, pdbid, f"{pdbid}_ligand.mol2")
    protein_pdb_file_path = os.path.join(pdb_files_dir, pdbid, f"{pdbid}_protein.pdb")

    # 拷贝 protein
    target_protein_file_path = os.path.join(protein_dir, f"{pdbid}.pdb")
    subprocess.run(["cp", protein_pdb_file_path, target_protein_file_path])
    
    # 拷贝 ligand
    target_ligand_file_path = os.path.join(ligand_dir, f"{pdbid}.mol2")
    subprocess.run(["cp", ligand_mol2_file_path, target_ligand_file_path])
    
    print(f"Copied {pdbid} protein and ligand.")

# 第二步：统一去水去盐，生成 clean_proteins
for pdbid in pdbid_list:
    target_protein_file_path = os.path.join(protein_dir, f"{pdbid}.pdb")
    clean_protein_file_path = os.path.join(clean_protein_dir, f"{pdbid}.pdb")
    with open(target_protein_file_path) as f_in, open(clean_protein_file_path, "w") as f_out:
        for line in f_in:
            if line.startswith(("HETATM", "ATOM")):
                if any(res in line for res in REMOVE_RESIDUES):
                    continue
            f_out.write(line)
    print(f"Cleaned {pdbid} protein (removed waters/salts).")

# -----------------------------
# 第三步：转换 ligand 到 pdbqt（多线程）
# -----------------------------
def convert_ligand(pdbid):
    input_file = os.path.join(ligand_dir, f"{pdbid}.mol2")
    output_file = os.path.join(ligand_pdbqt_dir, f"{pdbid}.pdbqt")
    subprocess.run([
        "obabel", "-i", "mol2", input_file,
        "-o", "pdbqt", "-O", output_file  # 去掉 --gen3d
    ])
    print(f"Converted {pdbid} ligand to pdbqt format.")

with ThreadPoolExecutor(max_workers=4) as executor:  # 根据CPU核数调整
    executor.map(convert_ligand, pdbid_list)


print("All ligands have been converted to pdbqt format.")



# /home/wjl/chimera/lib/python2.7/site-packages/AutoDockTools/Utilities24/prepare_receptor4.py