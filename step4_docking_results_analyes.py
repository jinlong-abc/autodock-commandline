import os
import re
from pymol import cmd

base_protein_pdb_path = './autodock-commandline/clean_proteins_2'
base_ligand_pdbqt_log_path = './autodock-commandline/results_2_3/vina'
base_best_output_ligand_path = './autodock-commandline/step4_output/best_ligand'

for dir in os.listdir(base_ligand_pdbqt_log_path):
    protein_file = os.path.join(base_protein_pdb_path, f'{dir}_clean.pdb')
    ligand_pdbqt_file = os.path.join(base_ligand_pdbqt_log_path, dir, 'out.pdbqt')
    log_file = os.path.join(base_ligand_pdbqt_log_path, dir, 'log.txt')
    output_ligand_file = os.path.join(base_best_output_ligand_path, f'{dir}_best_ligand.pdb')
    if not (os.path.exists(protein_file) and os.path.exists(ligand_pdbqt_file) and os.path.exists(log_file)):
        raise FileNotFoundError(f"Missing files for {dir}")
    
    # -----------------------------
    # 用户配置
    # -----------------------------
    # protein_file = "./autodock-commandline/clean_proteins_2/1a30_clean.pdb"      # 蛋白结构
    # ligand_pdbqt_file = "./autodock-commandline/results_2_3/vina/1a30/out.pdbqt"  # Vina 输出包含多个构象的 pdbqt
    # log_file = "./autodock-commandline/results_2_3/vina/1a30/log.txt"           # Vina log 文件
    # output_ligand_file = "best_ligand.pdb"  # 保存最佳构象的 pdb 文件
    cutoff_distance = 8.0             # 8 Å范围

    # -----------------------------
    # 1. 从 log 文件获取得分最高构象编号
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

    print(f"Best mode: {best_mode}, Affinity: {best_affinity} kcal/mol")

    # -----------------------------
    # 2. 从 pdbqt 提取最佳构象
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

    best_ligand_block = ligand_blocks[best_mode-1]

    with open(output_ligand_file, 'w') as f:
        f.writelines(best_ligand_block)

    print(f"Saved best ligand pose to {output_ligand_file}")

    # -----------------------------
    # 3. 使用 PyMOL 找周围残基
    # -----------------------------
    cmd.reinitialize()
    cmd.load(protein_file, "protein")
    cmd.load(output_ligand_file, "ligand")

    # 获取 ligand 名称
    ligand_name = "ligand"

    # 选择 ligand 周围 cutoff_distance Å 的蛋白残基
    selection_name = "near_ligand"
    cmd.select(selection_name, f"br. protein within {cutoff_distance} of {ligand_name}")

    # 提取选择的残基编号列表
    residues = []
    model = cmd.get_model(selection_name)
    for atom in model.atom:
        resid = atom.resi
        chain = atom.chain
        residues.append((chain, resid))

    # 去重
    residues = list(set(residues))
    residues.sort()

    print(f"Residues within {cutoff_distance} Å of ligand:")
    print(residues)

    # -----------------------------
    # 4. 保存到文件
    # -----------------------------
    with open(f"{dir}_nearby_residues.txt", "w") as f:
        for chain, resi in residues:
            f.write(f"{chain}:{resi}\n")

    # 有所有预测的残基中，如果有百分之五十以上在真实蛋白口袋的残基中，则认为预测成功