import os
import pandas as pd
from pathlib import Path

def extract_plddt_from_pdb(pdb_path):
    """从 PDB 文件的 B-factor 列提取平均 pLDDT"""
    plddts = []
    try:
        with open(pdb_path, 'r') as f:
            for line in f:
                # 只处理原子行 (ATOM)
                if line.startswith("ATOM"):
                    # B-factor 位于第 61-66 字符
                    try:
                        val = float(line[60:66].strip())
                        plddts.append(val)
                    except ValueError:
                        continue
        
        if not plddts:
            return None
        
        avg_plddt = sum(plddts) / len(plddts)
        
        # 兼容性处理：如果是 ESMFold 输出的小数 (0-1)，自动转为百分制
        if avg_plddt <= 1.0:
            avg_plddt *= 100
            
        return avg_plddt
    except Exception as e:
        print(f"解析 {pdb_path} 出错: {e}")
        return None

def main(input_dirs, output_csv):
    data = []
    
    for d in input_dirs:
        path = Path(d)
        if not path.exists():
            print(f"跳过不存在的目录: {d}")
            continue
            
        print(f"正在扫描: {d}...")
        # 搜索目录下所有 .pdb 文件
        for pdb_file in path.rglob("*.pdb"):
            # 过滤掉非最优模型（如果是 AF2 原始输出，只统计 rank_001）
            # 如果你已经用之前的脚本提取过了，这行可以注释掉
    #        if "rank" in pdb_file.name and "rank_001" not in pdb_file.name:
    #            continue
                
            score = extract_plddt_from_pdb(pdb_file)
            if score is not None:
                data.append({
                    "Folder": d,
                    "FileName": pdb_file.name,
                    "pLDDT": round(score, 2)
                })

    # 保存结果
    df = pd.DataFrame(data)
    df.to_csv(output_csv, index=False)
    print(f"\n统计完成！结果已保存至: {output_csv}")
    
    # 打印简单的统计摘要
    print("\n--- 质量概览 ---")
    print(f"总计蛋白数: {len(df)}")
    print(f"平均 pLDDT: {df['pLDDT'].mean():.2f}")
    print(f"高质量 (pLDDT > 90): {len(df[df['pLDDT'] > 90])}")
    print(f"低质量 (pLDDT < 50): {len(df[df['pLDDT'] < 50])}")

if __name__ == "__main__":
    # 填入你存放 PDB 的文件夹列表
    target_folders = ['trim20']
    main(target_folders, "odb_trim20_pLDDT.csv")
