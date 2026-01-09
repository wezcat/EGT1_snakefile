#!/usr/bin/env python3
""" PyMOL动态调整His二面角修复Fe几何（基于当前距离自适应） 输入: wt_structure_raw.pdb → 输出: 调整后PDB """
import sys
import pymol
from pymol import cmd
import MDAnalysis as mda
import numpy as np
from scripts.utils import verify_fe_geometry

def get_fe_his_distances(pdb_file):
    u = mda.Universe(pdb_file)
    fe = u.select_atoms("name FE")
    his_ne2 = u.select_atoms("resid 370 463 467 and name NE2")
    distances = [np.linalg.norm(atom.position - fe.positions[0]) for atom in his_ne2]
    return distances

def adjust_dihedral_based_on_distance(pdb_file, output_pdb):
    pymol.pymol_argv = ['pymol', '-qc']
    pymol.finish_launching(['pymol', '-qc'])
    cmd.load(pdb_file, "wt")
    cmd.set("retain_order", 1)
    distances = get_fe_his_distances(pdb_file)
    print(f"📊 当前Fe-His距离: {[f'{d:.2f}' for d in distances]}Å")
    for i, resid in enumerate([370, 463, 467]):
        dist = distances[i]
        if dist > 2.4:
            chi1 = -40.0
        elif dist < 2.0:
            chi1 = -80.0
        else:
            chi1 = -60.0
        try:
            # 选择合理的原子路径以设置二面角（如果路径不存在，忽略）
            cmd.set_dihedral(f"wt///{resid}/CA", f"wt///{resid}/CB", f"wt///{resid}/CG", f"wt///{resid}/ND1", chi1)
        except Exception as e:
            print(f"⚠️ 设置二面角失败: {e}")
    cmd.save(output_pdb, "wt")
    print(f"✅ 调整后结构保存: {output_pdb}")
    fe_ok, fe_data = verify_fe_geometry(output_pdb)
    if fe_ok:
        print("🎉 Fe几何验证通过!")
    else:
        print("⚠️ 调整后仍未满足标准，建议人工或用AlphaFill/模板结构替换")
    return fe_ok

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("用法: python adjust_his_dihedral.py <input_pdb> <output_pdb>")
        sys.exit(1)
    input_pdb = sys.argv[1]
    output_pdb = sys.argv[2]
    ok = adjust_dihedral_based_on_distance(input_pdb, output_pdb)
    if not ok:
        sys.exit(1)
