#!/bin/bash
# 批量运行 pdb4amber 清理 PDB 文件
# 使用fep环境的ambertools来运行pdb4amber进一步规范化蛋白pdb文件

# 输入目录
INPUT_DIR="./autodock-commandline/clean_proteins"

# 输出目录（建议单独放，避免覆盖原始文件）
# OUTPUT_DIR="${INPUT_DIR}/amber_prepared"
OUTPUT_DIR="${INPUT_DIR}/clean_proteins_2"
mkdir -p "$OUTPUT_DIR"

# 循环处理所有 pdb 文件
for pdb_file in "$INPUT_DIR"/*.pdb; do
    # 获取文件名（不带路径和后缀）
    base_name=$(basename "$pdb_file" .pdb)

    # 输出文件路径
    output_file="$OUTPUT_DIR/${base_name}_clean.pdb"

    echo "Processing $pdb_file -> $output_file"

    # 运行 pdb4amber
    /data/miniconda3/envs/ambertools/bin/pdb4amber \
        -i "$pdb_file" \
        -o "$output_file" \
        --nohyd
done

echo "全部处理完成，结果保存在 $OUTPUT_DIR"
