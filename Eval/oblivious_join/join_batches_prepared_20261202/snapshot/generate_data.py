#!/usr/bin/env python3
"""
随机数据生成脚本
读取 data_schema.txt 文件，根据要求生成随机数据并写入CSV文件
"""

import random
import sys
import os
import argparse
from pathlib import Path


def parse_single_table(lines, start_idx):
    """
    解析单个表的配置
    返回: (end_idx, output_file, num_rows, num_cols, column_configs)
    column_configs: [(min_val, max_val, unique), ...]
    """
    if start_idx >= len(lines):
        return None
    
    # 第一行：输出文件路径
    output_file = lines[start_idx]
    
    if start_idx + 1 >= len(lines):
        raise ValueError(f"Table starting at line {start_idx+1}: missing row/col count")
    
    # 第二行：行数, 列数
    row_col = lines[start_idx + 1].split(',')
    num_rows = int(row_col[0].strip())
    num_cols = int(row_col[1].strip())
    
    # 后续行：每列配置 (min, max, unique)
    column_configs = []
    idx = start_idx + 2
    while idx < len(lines) and lines[idx].strip():  # 遇到空行停止
        parts = lines[idx].split(',')
        if len(parts) < 3:
            raise ValueError(f"Column config line {idx+1} must have 3 parts: min, max, unique")
        
        min_val = int(parts[0].strip())
        max_val = int(parts[1].strip())
        unique_str = parts[2].strip().lower()
        unique = unique_str == 'true'
        
        column_configs.append((min_val, max_val, unique))
        idx += 1
    
    if len(column_configs) != num_cols:
        raise ValueError(f"Table {output_file}: Number of column configs ({len(column_configs)}) doesn't match num_cols ({num_cols})")
    
    # 返回结束索引（跳过空行）
    end_idx = idx
    while end_idx < len(lines) and not lines[end_idx].strip():
        end_idx += 1
    
    return (end_idx, output_file, num_rows, num_cols, column_configs)


def parse_schema(schema_file):
    """
    解析 schema 文件，支持多个表配置（用空行分隔）
    返回: [(output_file, num_rows, num_cols, column_configs), ...]
    """
    with open(schema_file, 'r') as f:
        lines = [line.strip() for line in f.readlines()]
    
    tables = []
    idx = 0
    while idx < len(lines):
        if not lines[idx]:  # 跳过空行
            idx += 1
            continue
        
        result = parse_single_table(lines, idx)
        if result is None:
            break
        
        end_idx, output_file, num_rows, num_cols, column_configs = result
        tables.append((output_file, num_rows, num_cols, column_configs))
        idx = end_idx
    
    if len(tables) == 0:
        raise ValueError("No valid table configurations found in schema file")
    
    return tables


def generate_unique_values(num_rows, min_val, max_val):
    """
    生成指定数量的唯一随机值
    """
    if num_rows > (max_val - min_val + 1):
        raise ValueError(f"Cannot generate {num_rows} unique values in range [{min_val}, {max_val}]")
    
    values = random.sample(range(min_val, max_val + 1), num_rows)
    return values


def generate_column_data(num_rows, min_val, max_val, unique):
    """
    生成一列数据
    """
    if unique:
        return generate_unique_values(num_rows, min_val, max_val)
    else:
        return [random.randint(min_val, max_val) for _ in range(num_rows)]


def generate_single_table(output_file, num_rows, num_cols, column_configs):
    """
    为单个表生成数据
    """
    # 创建输出目录（如果不存在）
    output_path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    # 生成数据
    columns_data = []
    for col_idx, (min_val, max_val, unique) in enumerate(column_configs):
        #print(f"Generating column {col_idx + 1}/{num_cols}: range [{min_val}, {max_val}], unique={unique}")
        col_data = generate_column_data(num_rows, min_val, max_val, unique)
        columns_data.append(col_data)
    
    # 写入CSV文件
    #print(f"Writing data to {output_file}...")
    with open(output_file, 'w') as f:
        for row_idx in range(num_rows):
            row_values = [str(columns_data[col_idx][row_idx]) for col_idx in range(num_cols)]
            f.write(','.join(row_values) + '\n')
    
    print(f"Successfully generated {num_rows} rows × {num_cols} cols to {output_file}")


def generate_data(schema_file, seed=None):
    """
    根据 schema 文件生成数据（支持多个表）
    """
    if seed is not None:
        random.seed(seed)
    
    # 解析 schema（可能包含多个表）
    tables = parse_schema(schema_file)
    
    print(f"Found {len(tables)} table(s) in schema file")
    
    # 为每个表生成数据
    for table_idx, (output_file, num_rows, num_cols, column_configs) in enumerate(tables):
        print(f"\nProcessing table {table_idx + 1}/{len(tables)}: {output_file}")
        generate_single_table(output_file, num_rows, num_cols, column_configs)
    
    print(f"\nAll {len(tables)} table(s) generated successfully!")


def main():
    parser = argparse.ArgumentParser(description='Generate random data based on schema file')
    parser.add_argument('schema_file', type=str, help='Path to schema file (required)')
    parser.add_argument('--seed', type=int, help='Random seed for reproducibility', default=42)
    
    args = parser.parse_args()
    
    schema_file = args.schema_file
    if not os.path.exists(schema_file):
        print(f"Error: Schema file '{schema_file}' not found", file=sys.stderr)
        sys.exit(1)
    
    try:
        generate_data(schema_file, seed=args.seed)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()

