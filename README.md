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

# 🧬 AutoDocking Pipeline

**Protein–Ligand Automatic Preprocessing, Blind Docking & Pocket Extraction**

本项目提供了一套从 **蛋白/配体预处理 → 构象扰动 → 全局盲对接 → 结合口袋识别** 的自动化流程脚本，可用于快速构建批量对接任务，生成用于分析的对接结果与结合口袋残基。

---

## 🔧 功能 Features

* 自动提取蛋白与配体 PDB 文件
* 配体自动转化为 **PDBQT**
* 使用 `pdb4amber` 清洗蛋白结构：

  * 删除交替构象
  * 删除重复原子
  * 删除 H 原子并重新命名
* 使用 `prepare_receptor4.py` 生成用于 Vina 的标准化 **pdbqt**
* 配体构象与坐标扰动（增加对接搜索空间）
* 自动设置盲对接搜索盒（全局扫描）
* 全局对接结果分析
* 自动提取“配体 8 Å 内的氨基酸残基”作为结合口袋

---

## 📦 环境依赖 Environment

建议使用 Conda 安装以下软件：

| 软件                | 用途                                               |
| ----------------- | ------------------------------------------------ |
| **AmberTools**    | 使用 `pdb4amber` 清理并标准化 PDB                        |
| **AutoDockTools** | 使用 `prepare_receptor4.py` 和 `prepare_ligand4.py` |
| **AutoDock Vina** | 进行全局盲对接                                          |
| **Python 3.8+**   | 运行自动化脚本                                          |

---

# 📘 使用流程 Workflow

下面是完整的自动化流程说明，与脚本处理逻辑一致。

---

## **Step 1：提取蛋白与配体并转为 pdbqt**

将蛋白与配体放入指定文件夹，如：

```
clean_proteins/
ligands/
```

配体自动生成 pdbqt：

```
prepare_ligand4.py -l ligand.pdb -o ligand.pdbqt
```

---

## **Step 2：PDB 文件预处理与标准化**

### **Step 2.1 使用 pdb4amber 规范蛋白 PDB**

清理交替构象、重复原子、删除 H：

```bash
./autodock-commandiline/step2_1_clean_protein_2.sh
```


## **Step 2.2 将蛋白转为 pdbqt**

step2_2_clean_proteins_to_pdbqt.py

---

## **Step 2.3 配体构象与坐标扰动（可选）**

脚本会随机扰动配体坐标，提高盲对接搜索范围。

例如使用 RDKit 进行构象扰动：

```
step2_3_ligand_random.py
```

---

## **Step 3：设置盲对接盒子并运行 vina**

脚本自动根据蛋白边界计算全局搜索盒，或通过用户指定中心和大小：

```
step3_docking_batch.py
```

---

## **Step 4：分析对接结果并提取结合口袋**
