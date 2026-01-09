#!/usr/bin/env python3
""" 隧道分析（整合CAVER+底物可及性评分） 输出: tunnel_summary.csv (含tunnel_access_score) """
import os
import sys
import pandas as pd
import subprocess
import numpy as np
from scripts.utils import calculate_tunnel_access_score

def run_caver(wt_pdb, output_dir):
    print("🕳️ 运行CAVER 3.0隧道分析...")
    os.makedirs(output_dir, exist_ok=True)
    caver_cmd = [
        "caver", "-input", wt_pdb, "-starting_point", "resname FE",
        "-tunnel_length_min", "10", "-bottleneck_radius_min", "1.4",
        "-probe_radius", "1.2", "-output", output_dir, "-num_threads", str(os.cpu_count())
    ]
    try:
        subprocess.run(caver_cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"❌ CAVER运行失败: {e.stderr}")
        sys.exit(1)
    csv = os.path.join(output_dir, 'tunnels.csv')
    if not os.path.exists(csv):
        print("⚠️ CAVER未生成tunnels.csv, 尝试解析其它输出...")
        sys.exit(1)
    return parse_caver_output(csv)

def parse_caver_output(caver_csv):
    df = pd.read_csv(caver_csv)
    df['score'] = df['length'] * df['bottleneck_radius']
    best = df.loc[df['score'].idxmax()]
    tunnel_info = {
        'tunnel_id': int(best.get('tunnel_id', 0)),
        'tunnel_length': float(best.get('length', 0)),
        'bottleneck_radius': float(best.get('bottleneck_radius', 0)),
        'bottleneck_residues': best.get('bottleneck_residues', ''),
        'score': float(best.get('score', 0))
    }
    print(f"✅ 最优隧道: ID={tunnel_info['tunnel_id']}, 长度={tunnel_info['tunnel_length']}Å, 瓶颈半径={tunnel_info['bottleneck_radius']}Å")
    return tunnel_info

def predict_tunnel_mutations(tunnel_data, hotspots_df, output_csv):
    print("🔧 设计隧道优化突变...")
    bottleneck_res = str(tunnel_data.get('bottleneck_residues',''))
    bottleneck_pos = []
    for p in bottleneck_res.replace(' ','').split(','):
        if ':' in p:
            try:
                bottleneck_pos.append(int(p.split(':')[1]))
            except:
                pass
        else:
            try:
                bottleneck_pos.append(int(p))
            except:
                pass
    tunnel_hotspots = hotspots_df[hotspots_df['position'].isin(bottleneck_pos)]
    mutations = []
    aa_bias = ["N","D","T","S","A","G"]
    for _, row in tunnel_hotspots.iterrows():
        pos = int(row['position'])
        htype = row['hotspot_type']
        for aa in aa_bias:
            mutations.append({
                'id': f"tunnel_mut_{pos}_{aa}",
                'position': pos,
                'mutation': aa,
                'hotspot_type': htype,
                'tunnel_bottleneck': True,
                'tunnel_length': tunnel_data['tunnel_length'],
                'bottleneck_radius': tunnel_data['bottleneck_radius'],
                'tunnel_access_score': calculate_tunnel_access_score(tunnel_data)
            })
    df = pd.DataFrame(mutations)
    df.to_csv(output_csv, index=False)
    print(f"✅ 隧道优化突变: {len(df)}个")
    return df

def main():
    wt_pdb = 'results/structures/wt_structure.pdb'
    hotspots_csv = 'results/hotspots.csv'
    output_dir = 'results/tunnels'
    if not os.path.exists(wt_pdb):
        print(f"❌ 缺失WT结构: {wt_pdb}"); sys.exit(1)
    tunnel_data = run_caver(wt_pdb, output_dir)
    tunnel_data['tunnel_access_score'] = calculate_tunnel_access_score(tunnel_data)
    hotspots_df = pd.read_csv(hotspots_csv) if os.path.exists(hotspots_csv) else pd.DataFrame(columns=['position','hotspot_type'])
    tunnel_mut_df = predict_tunnel_mutations(tunnel_data, hotspots_df, f"{output_dir}/tunnel_mutations.csv")
    # 合并到candidates_template.csv
    cand_file = 'results/candidates_template.csv'
    if os.path.exists(cand_file):
        original_candidates = pd.read_csv(cand_file)
        # 对齐字段：确保共同列存在
        for col in ['id','position','mutation','hotspot_type','num_mutations','ddg','docking_score','pdb_path']:
            if col not in tunnel_mut_df.columns:
                tunnel_mut_df[col] = pd.NA
        combined = pd.concat([original_candidates, tunnel_mut_df[original_candidates.columns]], ignore_index=True)
        combined.to_csv(cand_file, index=False)
    # 保存隧道摘要
    pd.DataFrame([tunnel_data]).to_csv('results/tunnel_summary.csv', index=False)
    print(f"🎉 阶段E完成: 隧道摘要与突变已保存")
if __name__ == '__main__':
    main()
