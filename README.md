step1：提取蛋白和配体pdb文件到相应文件夹，将ligand转化为pdbqt格式。
step2_1：使用ambertools的pdb4amber软件规范化pdb文件
step2_2：使用vina的prepare_receptor4.py准备蛋白配体为pdbqt
step2_3：扰动了配体的构象和坐标
step3：设置对接盒子中心和大小开始全局盲对接
step4：全局盲对接结果分析，提取配体周围8埃的氨基酸为口袋

备注：
1、预处理蛋白PDB文件
①使用 pdb4amber 清理PDB文件中的交替构象和重复原子，并将H原子删除，根据力场形成新的H原子命名：
/data/miniconda3/envs/ambertools/bin/pdb4amber -i 1a30.pdb -o receptor_clean.pdb --nohyd
②在PDB文件中删除所有HXT和OXT原子，让tLEAP自动添加:
grep -v ' HXT ' receptor_clean.pdb | grep -v ' OXT ' > 1a30.pdb

/data/miniconda3/envs/ambertools/bin/pdb4amber -h