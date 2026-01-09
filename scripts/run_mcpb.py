#!/usr/bin/env python3
""" MCPB.py参数化Fe离子（优化键合定义与力场整合） 输入: results/structures/wt_structure.pdb 输出: Fe_egt1.frcmod """
import subprocess
import os
import sys

def run_mcpb(pdb_file, output_frcmod):
    if not os.path.exists(pdb_file):
        print(f"❌ 输入PDB不存在: {pdb_file}")
        sys.exit(1)
    # 生成mcpb输入（简化为leap脚本形式，实际MCPB.py使用AmberTools）
    mcpb_in = f"""source leaprc.protein.ff14SB
source leaprc.gaff2
pdb = loadpdb {pdb_file}
# 请在MCPB配置中加入FE键合定义（手动检查）
saveamberparm pdb wt_structure_init.prmtop wt_structure_init.inpcrd
quit
"""
    with open("mcpb.in", "w") as f:
        f.write(mcpb_in)
    cmd = ["MCPB.py", "-i", "mcpb.in", "-p", pdb_file, "-o", output_frcmod, "-c", "2", "-s", "1", "-m", "amber14", "-v", "True"]
    print(f"🔧 运行MCPB.py: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        print("✅ MCPB.py执行成功")
    except subprocess.CalledProcessError as e:
        print(f"❌ MCPB.py执行失败: {e.stderr}")
        print("💡 补救方案: 检查AmberTools是否安装，或手动定义Fe力场参数")
        sys.exit(1)
    for temp_file in ["mcpb.in", "wt_structure_init.prmtop", "wt_structure_init.inpcrd"]:
        if os.path.exists(temp_file):
            os.remove(temp_file)
    required_outputs = [output_frcmod, "wt_structure_fe.prmtop", "wt_structure_fe.inpcrd"]
    for out_file in required_outputs:
        if not os.path.exists(out_file):
            print(f"❌ 缺失输出文件: {out_file}")
            sys.exit(1)
    print(f"✅ Fe参数生成完成: {output_frcmod}")
    return required_outputs

if __name__ == "__main__":
    pdb = sys.argv[1] if len(sys.argv) > 1 else "results/structures/wt_structure.pdb"
    out = sys.argv[2] if len(sys.argv) > 2 else "results/structures/Fe_egt1.frcmod"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    run_mcpb(pdb, out)
