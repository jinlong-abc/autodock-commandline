# #!/usr/bin/env python2
# # -*- coding: utf-8 -*-
# """
# 批量将 clean_proteins 目录下的 pdb 文件转换为 pdbqt
# 使用 Chimera 自带 Python2 执行 prepare_receptor4.py
# 不依赖 pandas
# 单线程顺序执行，避免多线程导致 MolKit/numpy 崩溃
# """

import os
import subprocess
import csv

# -----------------------------
# 配置路径
# -----------------------------
# CSV 文件路径，假设第一列是 pdbid
test_csv_path = "./autodock-commandline/test.csv"

# 读取 pdbid 列（假设列名是 ID）
pdbid_list = []
with open(test_csv_path, 'r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        pdbid_list.append(row['ID'].strip())


# 目录
base_out_dir = "./autodock-commandline"
clean_protein_dir = os.path.join(base_out_dir, "clean_proteins_2")
protein_pdbqt_dir = os.path.join(base_out_dir, "proteins_pdbqt")

# Chimera 自带 Python2 路径
CHIMERA_PYTHON2 = "./chimera/bin/python2.7"

# prepare_receptor4.py 的绝对路径
AD4TOOLS = "./chimera/lib/python2.7/site-packages/AutoDockTools/Utilities24/prepare_receptor4.py"

# 确保输出目录存在
if not os.path.exists(protein_pdbqt_dir):
    os.makedirs(protein_pdbqt_dir)

# -----------------------------
# 函数：转换单个 protein
# -----------------------------
def convert_protein(pdbid):
    input_file = os.path.join(clean_protein_dir, pdbid + "_clean.pdb")
    output_file = os.path.join(protein_pdbqt_dir, pdbid + ".pdbqt")
    
    # 调用 Chimera 自带 Python2 执行 prepare_receptor4.py
    subprocess.call([
        CHIMERA_PYTHON2, AD4TOOLS,
        "-r", input_file,
        "-o", output_file,
        "-A", "checkhydrogens"
    ])
    
    print("Converted {} protein (cleaned) to pdbqt format.".format(pdbid))

# -----------------------------
# 顺序处理所有 pdb
# -----------------------------
for pdbid in pdbid_list:
    convert_protein(pdbid)

print("All clean proteins have been converted to pdbqt format.")
