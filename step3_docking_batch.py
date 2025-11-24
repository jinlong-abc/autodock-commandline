import os
import argparse
import subprocess
import numpy as np
from biopandas.pdb import PandasPdb


def get_protein_center(pdbqt_file):
    '''
    找到最左最右、最上、最下、最前、最后的原子坐标，计算中心点
    两个坐标的中点即为中心点
    '''
    ppdb = PandasPdb().read_pdb(pdbqt_file)
    coords = ppdb.df['ATOM'][['x_coord','y_coord','z_coord']].values
    # 用极值来计算包围盒中点
    min_xyz = coords.min(axis=0)
    max_xyz = coords.max(axis=0)
    center = (min_xyz + max_xyz) / 2
    return tuple(center)

def get_box_size(pdbqt_file, margin=10):
    ppdb = PandasPdb().read_pdb(pdbqt_file)
    coords = ppdb.df['ATOM'][['x_coord','y_coord','z_coord']].values
    min_xyz = coords.min(axis=0)
    max_xyz = coords.max(axis=0)
    size = max_xyz - min_xyz + margin
    return tuple(size)

def run_docking(tool, proteins_dir, proteins_pdb_dir, ligands_dir, out_dir,
                center=(0,0,0), size=(50,50,50), exhaustiveness=16, num_modes=20, seed=2024):

    os.makedirs(out_dir, exist_ok=True)

    for prot_file in sorted(os.listdir(proteins_dir)):
        if not prot_file.endswith(".pdbqt"):
            continue
        base = os.path.splitext(prot_file)[0]
        prot_path = os.path.join(proteins_dir, prot_file)
        lig_path = os.path.join(ligands_dir, base + ".pdbqt")

        if not os.path.exists(lig_path):
            print(f"❌ No ligand found for {prot_file}")
            continue

        # 输出目录
        case_dir = os.path.join(out_dir, base)
        os.makedirs(case_dir, exist_ok=True)

        # 配置参数
        prot_pdb_path = os.path.join(proteins_pdb_dir, base + "_clean.pdb")
        center = get_protein_center(prot_pdb_path)
        size = get_box_size(prot_pdb_path, margin=10)
        cx, cy, cz = center
        sx, sy, sz = size

        if tool == "vina":
            config_file = os.path.join(case_dir, "config.txt")
            with open(config_file, "w") as f:
                f.write(f"receptor = {prot_path}\n")
                f.write(f"ligand = {lig_path}\n")
                f.write(f"center_x = {cx}\ncenter_y = {cy}\ncenter_z = {cz}\n")
                f.write(f"size_x = {sx}\nsize_y = {sy}\nsize_z = {sz}\n")
                f.write(f"out = {os.path.join(case_dir, 'out.pdbqt')}\n")
                f.write(f"log = {os.path.join(case_dir, 'log.txt')}\n")

            cmd = ["vina", "--config", config_file,
                   "--exhaustiveness", str(exhaustiveness),
                   "--num_modes", str(num_modes)]
        
        elif tool == "smina":
            config_file = os.path.join(case_dir, "config.txt")
            with open(config_file, "w") as f:
                f.write(f"receptor = {prot_path}\n")
                f.write(f"ligand = {lig_path}\n")
                f.write(f"center_x = {cx}\ncenter_y = {cy}\ncenter_z = {cz}\n")
                f.write(f"size_x = {sx}\nsize_y = {sy}\nsize_z = {sz}\n")
                f.write(f"out = {os.path.join(case_dir, 'out.pdbqt')}\n")
                f.write(f"log = {os.path.join(case_dir, 'log.txt')}\n")

            cmd = ["smina", "--config", config_file,
                   "--exhaustiveness", str(exhaustiveness),
                   "--num_modes", str(num_modes)]
        
        elif tool == "idock":
            cmd = ["idock",
                   "--receptor", prot_path,
                   "--ligand", lig_path,
                   "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
                   "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
                   "--seed", str(seed),
                   "--num_modes", str(num_modes),
                   "--out", os.path.join(case_dir, "out.pdbqt"),
                   "--log", os.path.join(case_dir, "log.txt")]
        else:
            raise ValueError("❌ tool 必须是 vina / smina / idock")

        print(f"▶ Running {tool} for {base} ...")
        subprocess.run(cmd)

    print(f"✅ 全部完成！结果在 {out_dir}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="批量蛋白-小分子盲对接 (vina/smina/idock)")
    parser.add_argument("--tool", type=str, required=True, choices=["vina","smina","idock"], help="选择对接工具")
    parser.add_argument("--proteins", type=str, default="proteins", help="蛋白目录 (pdbqt)")
    parser.add_argument("--clean_proteins_2", type=str, default="clean_proteins_2", help="蛋白目录 (pdb)")
    parser.add_argument("--ligands", type=str, default="ligands", help="小分子目录 (pdbqt)")
    parser.add_argument("--out", type=str, default="results", help="输出目录")
    args = parser.parse_args()

    run_docking(args.tool, args.proteins, args.clean_proteins_2, args.ligands, os.path.join(args.out, args.tool))


# conda activate docking_env
# pip install biopandas -i https://pypi.tuna.tsinghua.edu.cn/simple
# cd ./autodock-commandline
# python step3_docking_batch.py --tool vina --proteins proteins_pdbqt --ligands ligands_pdbqt --out results
# python step3_docking_batch.py --tool vina --proteins proteins_pdbqt --ligands ligands_pdbqt_2_3 --out results_2_3