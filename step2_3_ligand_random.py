import os
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import subprocess


def randomize_coords(coords, translate_range=8.0):
    """对坐标做随机旋转 + 平移"""
    rand_angles = np.random.uniform(0, 2*np.pi, 3)

    Rx = np.array([[1, 0, 0],
                   [0, np.cos(rand_angles[0]), -np.sin(rand_angles[0])],
                   [0, np.sin(rand_angles[0]), np.cos(rand_angles[0])]])
    Ry = np.array([[np.cos(rand_angles[1]), 0, np.sin(rand_angles[1])],
                   [0, 1, 0],
                   [-np.sin(rand_angles[1]), 0, np.cos(rand_angles[1])]])
    Rz = np.array([[np.cos(rand_angles[2]), -np.sin(rand_angles[2]), 0],
                   [np.sin(rand_angles[2]), np.cos(rand_angles[2]), 0],
                   [0, 0, 1]])
    R = Rz @ Ry @ Rx

    coords = coords @ R.T
    shift = np.random.uniform(-translate_range, translate_range, size=3)
    coords = coords + shift
    return coords


def rdkit_generate_conformer(pdbqt_file, out_file, num_confs=10, seed=2024):
    """
    从 pdbqt 生成一个随机构象，再随机旋转平移
    最后保存为新的 pdbqt
    """
    # 用 obabel 转换 pdbqt -> mol2
    tmp_mol2 = out_file.replace(".pdbqt", "_tmp.mol2")
    subprocess.run(["obabel", pdbqt_file, "-O", tmp_mol2], check=True)

    # 读入 RDKit
    mol = Chem.MolFromMol2File(tmp_mol2, removeHs=False)
    if mol is None:
        raise ValueError(f"❌ RDKit 无法读取 {tmp_mol2}")

    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    conf_ids = AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params)

    # 优化
    for cid in conf_ids:
        AllChem.MMFFOptimizeMolecule(mol, confId=cid)

    # 选一个构象
    chosen = np.random.choice(conf_ids)
    conf = mol.GetConformer(chosen)

    coords = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    coords = randomize_coords(coords, translate_range=8.0)

    # 更新坐标
    for i, pos in enumerate(coords):
        conf.SetAtomPosition(i, pos)

    # 保存到临时 SDF
    tmp_sdf = out_file.replace(".pdbqt", "_tmp.sdf")
    w = Chem.SDWriter(tmp_sdf)
    w.write(mol, confId=chosen)
    w.close()

    # obabel 转 pdbqt
    subprocess.run(["obabel", tmp_sdf, "-O", out_file, "--gen3d"], check=True)

    # 清理临时文件
    os.remove(tmp_mol2)
    os.remove(tmp_sdf)

    print(f"✅ 已生成: {out_file}")


def batch_process(in_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    for fname in os.listdir(in_dir):
        if not fname.endswith(".pdbqt"):
            continue
        in_file = os.path.join(in_dir, fname)
        out_file = os.path.join(out_dir, fname)
        try:
            rdkit_generate_conformer(in_file, out_file)
        except Exception as e:
            print(f"⚠️ 跳过 {fname}: {e}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="批量扰动配体 (RDKit 构象 + 平移旋转)")
    parser.add_argument("--in_dir", type=str, required=True, help="输入配体目录 (pdbqt)")
    parser.add_argument("--out_dir", type=str, required=True, help="输出目录 (pdbqt)")
    args = parser.parse_args()

    batch_process(args.in_dir, args.out_dir)

'''
python step2_3_ligand_random.py \
  --in_dir ./autodock-commandline/ligands_pdbqt \
  --out_dir ./autodock-commandline/ligands_2_3_random
'''