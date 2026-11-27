import os
import pandas as pd
from Bio import PDB

def extract_plddt_from_pdb(pdb_path):
    """提取单个 PDB 文件的 pLDDT 信息"""
    parser = PDB.PDBParser(QUIET=True)
    try:
        structure = parser.get_structure('protein', pdb_path)
    except Exception as e:
        print(f"无法解析文件 {pdb_path}: {e}")
        return pd.DataFrame()

    plddt_data = []
    # 提取不带后缀的文件名作为 ID
    file_id = os.path.splitext(os.path.basename(pdb_path))[0]

    for model in structure:
        for chain in model:
            for residue in chain:
                if PDB.is_aa(residue):
                    # 获取残基编号
                    res_id = residue.get_id()[1]
                    # 获取该残基第一个原子的 B-factor (即 pLDDT)
                    atoms = residue.get_unpacked_list()
                    if atoms:
                        plddt = atoms[0].get_bfactor()
                        plddt_data.append({
                            'protein_id': file_id,
                            'chain': chain.id,
                            'residue_index': res_id,
                            'pLDDT': plddt
                        })
    return pd.DataFrame(plddt_data)

def batch_process_pdbs(input_folder, output_csv):
    """批量处理文件夹下的所有 PDB 并保存"""
    all_results = []
    
    # 列出文件夹中所有 .pdb 文件
    pdb_files = [f for f in os.listdir(input_folder) if f.endswith('.pdb')]
    
    if not pdb_files:
        print("未在指定文件夹中找到 PDB 文件。")
        return

    print(f"开始处理，共发现 {len(pdb_files)} 个文件...")

    for file_name in pdb_files:
        full_path = os.path.join(input_folder, file_name)
        df = extract_plddt_from_pdb(full_path)
        if not df.empty:
            all_results.append(df)
            print(f"已提取: {file_name}")

    # 合并所有数据框
    if all_results:
        final_df = pd.concat(all_results, ignore_index=True)
        # 计算相对位置 (用于后续 ggplot 可视化)
        final_df['relative_position'] = final_df.groupby('protein_id')['residue_index'].transform(
            lambda x: (x - x.min()) / (x.max() - x.min()) if x.max() != x.min() else 0
        )
        
        # 导出文件
        final_df.to_csv(output_csv, index=False)
        print(f"\n全部提取完成！保存至: {output_csv}")
    else:
        print("没有提取到任何有效数据。")

# --- 使用示例 ---
input_dir = "Poaceae_esmfold_res"     # 你的 PDB 文件夹路径
output_file = "Poaceae_esmfold_plddt_results.csv"  # 结果文件名
batch_process_pdbs(input_dir, output_file)


