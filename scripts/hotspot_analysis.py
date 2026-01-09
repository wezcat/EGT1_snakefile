#!/usr/bin/env python3
""" 热点分析（整合HotSpot Wizard+EVcouplings+权重计算） 输出: hotspots.csv (含权重), candidates_template.csv """
import os
import sys
import pandas as pd
import subprocess
from pathlib import Path
from scripts.utils import BLACKLISTED_RESIDUES, calculate_hotspot_weights, get_wt_sequence

def run_hotspot_wizard(pdb_file, output_csv):
    print("🔍 运行HotSpot Wizard 3.0分析...")
    try:
        import requests
        with open(pdb_file, 'rb') as fh:
            response = requests.post(
                "https://loschmidt.chemi.muni.cz/hotspotwizard/api/analyze",
                files={"pdb": fh},
                data={"mode": "stability/function", "chain": "A"},
                timeout=60
            )
        response.raise_for_status()
        results = response.json()
        hotspots = []
        for site in results.get("sites", []):
            pos = int(site.get("position"))
            if pos in BLACKLISTED_RESIDUES:
                continue
            htype = site.get("type","")
            if "active" in htype.lower():
                hotspot_type = "active"
            elif "stability" in htype.lower():
                hotspot_type = "stability"
            elif "allosteric" in htype.lower():
                hotspot_type = "allosteric"
            else:
                hotspot_type = "distal"
            hotspots.append({
                "position": pos,
                "hotspot_type": hotspot_type,
                "score": site.get("score", 0),
                "description": site.get("description", "")
            })
        df = pd.DataFrame(hotspots)
        df.to_csv(output_csv, index=False)
        print(f"✅ HotSpot Wizard输出: {output_csv} ({len(df)}个热点)")
        return df
    except Exception as e:
        print(f"⚠️ HotSpot Wizard Web API失败: {e}")
        print("💡 使用本地热点预测（基于序列保守性）")
        evcouplings_csv = "results/evcouplings/evcouplings.csv"
        if os.path.exists(evcouplings_csv):
            ec_df = pd.read_csv(evcouplings_csv)
            hotspots = []
            for _, row in ec_df.iterrows():
                pos = int(row["position"])
                if pos in BLACKLISTED_RESIDUES:
                    continue
                score = float(row.get("coupling_score", row.get("score", 0)))
                if score > 0.8:
                    hotspot_type = "active"
                elif score > 0.5:
                    hotspot_type = "stability"
                else:
                    hotspot_type = "distal"
                hotspots.append({
                    "position": pos,
                    "hotspot_type": hotspot_type,
                    "score": score,
                    "description": "EVcouplings保守位点"
                })
            df = pd.DataFrame(hotspots)
            df.to_csv(output_csv, index=False)
            print(f"✅ 本地热点预测输出: {output_csv} ({len(df)}个热点)")
            return df
        else:
            print("❌ 无EVcouplings结果，无法生成热点列表")
            sys.exit(1)

def generate_mpnn_input(hotspots_df, wt_pdb, output_dir, num_seq=80):
    print("🎯 生成ProteinMPNN突变体库...")
    os.makedirs(output_dir, exist_ok=True)
    weight_map = calculate_hotspot_weights("results/hotspots.csv")
    hotspot_positions = list(weight_map.keys())
    bias_json = {str(p): weight_map[p] for p in hotspot_positions}
    bias_file = f"{output_dir}/mpnn_bias.json"
    with open(bias_file, "w") as f:
        json.dump(bias_json, f)
    # 调用ProteinMPNN（命令行接口可能不同，请根据安装调整）
    mpnn_cmd = [
        "python", "-m", "protein_mpnn.run", "--pdb", wt_pdb, "--out_folder", output_dir,
        "--num_seq_per_target", str(num_seq), "--sampling_temp", "0.1", "--fixed_residues", "370,463,467"
    ]
    try:
        subprocess.run(mpnn_cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"❌ ProteinMPNN运行失败: {e.stderr}")
        print("💡 补救方案: 手动生成突变体")
        return None
    # ProteinMPNN常见输出为 seqs.csv 或 sequences.csv
    for fname in [f"{output_dir}/seqs.csv", f"{output_dir}/sequences.csv", f"{output_dir}/seqs_out.csv"]:
        if os.path.exists(fname):
            seqs = pd.read_csv(fname)
            print(f"✅ ProteinMPNN生成: {len(seqs)}个突变体")
            return seqs
    print("⚠️ 未找到MPNN输出文件，回退到手动生成")
    return None

def generate_manual_mutants(hotspots_df, output_dir, num_seq=80):
    print("📝 手动生成热点突变体库...")
    mutants = []
    hotspot_positions = hotspots_df["position"].tolist()[:20]
    aa_list = ["A","C","D","E","F","G","I","K","L","M","N","P","Q","R","S","T","V","W","Y"]
    for i in range(num_seq):
        pos = hotspot_positions[i % len(hotspot_positions)]
        aa = aa_list[i % len(aa_list)]
        mutants.append({
            "id": f"manual_mut_{i+1}",
            "position": pos,
            "mutation": aa,
            "hotspot_type": hotspots_df[hotspots_df["position"] == pos]["hotspot_type"].iloc[0]
        })
    df = pd.DataFrame(mutants)
    df.to_csv(f"{output_dir}/manual_seqs.csv", index=False)
    print(f"✅ 手动生成: {len(df)}个突变体")
    return df

def main():
    wt_pdb = "results/structures/wt_structure.pdb"
    sequence_file = "data/egt1_sequence.fasta"
    output_dir = "results/mutants"
    os.makedirs(output_dir, exist_ok=True)
    hotspots_df = run_hotspot_wizard(wt_pdb, "results/hotspots.csv")
    mpnn_out = generate_mpnn_input(hotspots_df, wt_pdb, output_dir, num_seq=80)
    if mpnn_out is not None:
        # 假设mpnn输出包含列: id, mut_pos, mut_aa 或 sequence info
        if 'mut_pos' in mpnn_out.columns and 'mut_aa' in mpnn_out.columns:
            candidates = mpnn_out.rename(columns={'mut_pos':'position','mut_aa':'mutation'})
            candidates['id'] = candidates.get('id', ['mpnn_'+str(i) for i in range(len(candidates))])
            candidates = candidates[['id','position','mutation']]
        else:
            # fallback to manual mapping: create one-point mutants from sequences (best-effort)
            candidates = mpnn_out.copy()
            if 'sequence' in candidates.columns:
                # create mapping (this is heuristic; user may replace with specialized parser)
                sequences = candidates['sequence'].tolist()
                wt_seq = get_wt_sequence(sequence_file)
                rows = []
                for i, seq in enumerate(sequences):
                    # find first difference
                    pos = None; mut = None
                    for idx, (a,b) in enumerate(zip(wt_seq, seq)):
                        if a != b:
                            pos = idx+1; mut = b; break
                    if pos is None:
                        continue
                    rows.append({'id': f'mpnn_{i+1}', 'position': pos, 'mutation': mut})
                candidates = pd.DataFrame(rows)
            else:
                candidates = generate_manual_mutants(hotspots_df, output_dir, 80)
    else:
        candidates = generate_manual_mutants(hotspots_df, output_dir, 80)
    # 通用字段填充
    candidates['num_mutations'] = 1
    candidates['ddg'] = float('nan')
    candidates['docking_score'] = float('nan')
    candidates['pdb_path'] = ''
    # 过滤黑名单并保存模板
    candidates = candidates[~candidates['position'].isin(BLACKLISTED_RESIDUES)]
    candidates.to_csv('results/candidates_template.csv', index=False)
    print(f"🎉 阶段C完成: results/candidates_template.csv ({len(candidates)}个突变体)")
if __name__ == '__main__':
    main()
