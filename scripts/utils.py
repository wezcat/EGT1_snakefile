#!/usr/bin/env python3
""" 通用工具：残基处理、黑名单位点、熔断机制、Fe验证、热点权重计算 """
import os, sys, json, time, subprocess
import pandas as pd
import numpy as np
from Bio import SeqIO
from pathlib import Path
import MDAnalysis as mda

# 🔒 全局Fe-His三体硬编码保护 (1-based索引)
BLACKLISTED_RESIDUES = {370, 463, 467}
print(f"🔒 Fe-His保护列表: {sorted(BLACKLISTED_RESIDUES)}")

def get_wt_sequence(fasta_file="data/egt1_sequence.fasta"):
    """从FASTA获取野生型序列（增强容错）"""
    try:
        if not os.path.exists(fasta_file):
            raise FileNotFoundError(f"FASTA文件不存在: {fasta_file}")
        record = next(SeqIO.parse(fasta_file, "fasta"))
        return str(record.seq)
    except Exception as e:
        print(f"❌ 读取FASTA失败: {e}")
        print("💡 补救方案: 检查data目录下是否存在egt1_sequence.fasta，或手动传入序列")
        sys.exit(1)

def get_wildtype_residue(position, wt_seq=None):
    """获取指定位置的野生型残基 (1-based → 0-based)"""
    if wt_seq is None:
        wt_seq = get_wt_sequence()
    idx = int(position) - 1
    if 0 <= idx < len(wt_seq):
        return wt_seq[idx]
    else:
        print(f"⚠️ 无效残基位置: {position} (序列长度: {len(wt_seq)})")
        return "X"

def apply_meltdown(df, min_required, fallback_threshold, diverse_by='hotspot_type'):
    """熔断机制：放宽阈值→保持多样性→保底选择（优化多样性分配）"""
    if len(df) >= min_required:
        return df
    print(f"⚠️ 熔断触发: {len(df)} < {min_required}")
    # 1. 放宽阈值
    relaxed = df[df['ddg'] < fallback_threshold]
    if len(relaxed) >= min_required:
        print(f"✅ 熔断: 放宽阈值至{fallback_threshold}, {len(relaxed)}个通过")
        return relaxed.head(min_required)
    # 2. 保持多样性（按比例分配）
    if len(relaxed) > 0 and diverse_by in df.columns:
        unique_types = relaxed[diverse_by].unique()
        per_type = max(1, min_required // max(1, len(unique_types)))
        diverse = pd.concat([ group.head(per_type) for _, group in relaxed.groupby(diverse_by) ]).head(min_required)
        if len(diverse) >= min_required:
            print(f"✅ 熔断: 保持{diverse_by}多样性, {len(diverse)}个通过")
            return diverse
    # 3. 保底选择（优先保留热点突变）
    if 'hotspot_type' in df.columns:
        order_map = {'active':0, 'stability':1, 'allosteric':2, 'distal':3}
        backup = df.sort_values('hotspot_type', key=lambda x: x.map(order_map)).head(min_required)
    else:
        backup = df.head(min_required)
    print(f"⚠️ 熔断: 无充分筛选标准, 选择Top {min_required} (优先热点突变)")
    return backup

def verify_fe_geometry(pdb_file, cutoff=(1.8, 2.6), angle_min=70):
    """ 验证Fe-His几何构型（优化角度计算，支持循环验证） """
    try:
        if not os.path.exists(pdb_file):
            raise FileNotFoundError(f"PDB文件不存在: {pdb_file}")
        u = mda.Universe(pdb_file)
        fe = u.select_atoms("name FE")
        his_ne2 = u.select_atoms("resid 370 463 467 and name NE2")
        if len(fe) == 0 or len(his_ne2) != 3:
            print(f"❌ Fe或His原子缺失: FE={len(fe)}, NE2={len(his_ne2)}")
            return False, {}
        # 距离计算
        distances = [float(np.linalg.norm(atom.position - fe.positions[0])) for atom in his_ne2]
        mean_dist, sd_dist = float(np.mean(distances)), float(np.std(distances))
        # 角度计算（Fe-NE2-CG）
        angles = []
        for resid in [370, 463, 467]:
            fe_atom = u.select_atoms(f"name FE")
            ne2_atom = u.select_atoms(f"resid {resid} and name NE2")
            cg_atom = u.select_atoms(f"resid {resid} and name CG")
            if len(fe_atom) == 1 and len(ne2_atom) == 1 and len(cg_atom) == 1:
                v1 = fe_atom.positions[0] - ne2_atom.positions[0]
                v2 = cg_atom.positions[0] - ne2_atom.positions[0]
                denom = np.linalg.norm(v1) * np.linalg.norm(v2)
                if denom == 0:
                    continue
                angle = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2)/denom, -1, 1))))
                angles.append(angle)
        mean_angle = float(np.mean(angles)) if angles else 0.0
        valid_dist = all(cutoff[0] <= d <= cutoff[1] for d in distances)
        valid_sd = sd_dist <= 0.4
        valid_angle = mean_angle >= angle_min
        is_valid = valid_dist and valid_sd and valid_angle
        result = {
            'fe_his_mean': mean_dist,
            'fe_his_sd': sd_dist,
            'fe_his_angles': mean_angle,
            'distances': distances,
            'is_valid': is_valid,
            'valid_dist': valid_dist,
            'valid_sd': valid_sd,
            'valid_angle': valid_angle
        }
        print(f"🔍 Fe几何: mean={mean_dist:.2f}Å (SD={sd_dist:.2f}), angle={mean_angle:.1f}° → {'✅通过' if is_valid else '❌失败'}")
        return is_valid, result
    except Exception as e:
        print(f"❌ Fe验证异常: {e}")
        return False, {}

def check_blacklist(df, check_col='position'):
    """验证DataFrame中无黑名单位点突变（支持多列检查）"""
    if check_col not in df.columns:
        print(f"⚠️ 列{check_col}不存在，跳过黑名单检查")
        return True
    violations = df[df[check_col].isin(BLACKLISTED_RESIDUES)]
    if len(violations) > 0:
        print(f"❌ 严重错误: {len(violations)}个突变针对Fe-His保护位点!")
        print(violations.to_string())
        sys.exit(1)
    return True

def calculate_hotspot_weights(hotspot_csv="results/hotspots.csv"):
    """计算热点权重（用于MPNN偏向设计）"""
    if not os.path.exists(hotspot_csv):
        print(f"⚠️ 热点文件不存在: {hotspot_csv}，使用默认权重")
        return {}
    df = pd.read_csv(hotspot_csv)
    weight_map = {}
    for _, row in df.iterrows():
        pos = int(row['position'])
        htype = row.get('hotspot_type', '')
        if htype == 'active':
            weight_map[pos] = 2.5
        elif htype == 'stability':
            weight_map[pos] = 2.0
        elif htype == 'allosteric':
            weight_map[pos] = 1.5
        else:
            weight_map[pos] = 1.0
    return weight_map

def calculate_tunnel_access_score(tunnel_data, ligand_radius=1.8):
    """计算隧道-底物可及性评分（keyhole模型）"""
    bottleneck_radius = tunnel_data.get('bottleneck_radius', 0)
    tunnel_length = tunnel_data.get('tunnel_length', 0)
    if bottleneck_radius == 0 or tunnel_length == 0:
        return 0.0
    radius_ratio = min(bottleneck_radius / ligand_radius, 1.2)
    length_norm = min(tunnel_length / 30, 1.0)
    access_score = radius_ratio * length_norm
    return round(min(access_score, 1.0), 3)

def check_tool_dependency(tool_name):
    """检查工具依赖（优化离线支持）"""
    try:
        if tool_name in ['python', 'conda', 'snakemake', 'git', 'caver', 'gnina', 'pymol', 'obabel']:
            # 尝试运行命令行检查
            cmd = [tool_name, '--version'] if tool_name not in ['pymol','gnina','obabel','caver'] else [tool_name, '-h']
            result = subprocess.run(cmd, capture_output=True, text=True)
            return result.returncode == 0
        else:
            __import__(tool_name)
            return True
    except (subprocess.CalledProcessError, FileNotFoundError, ImportError):
        return False
