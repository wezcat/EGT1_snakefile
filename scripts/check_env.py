#!/usr/bin/env python3
"""工具依赖检查（支持离线预加载）"""
import subprocess
import sys
from scripts.utils import check_tool_dependency

REQUIRED_TOOLS = [
    ('python', '3.12'),
    ('conda', None),
    ('snakemake', '9.14'),
    ('git', '2.30'),
    ('pymol', '2.5'),
    ('obabel', '3.1'),
    ('gnina', '1.0'),
    ('caver', '3.0'),
    ('biopython', None),
    ('pandas', None),
    ('numpy', None),
    ('mdanalysis', None),
    ('openmm', None),
    ('pyrosetta', None),
    ('evcouplings', None),
    ('protein_mpnn', None),
]

def main():
    print("🔧 Egt1 Pipeline 工具依赖检查")
    print("="*50)
    missing = []
    for tool, min_version in REQUIRED_TOOLS:
        ok = check_tool_dependency(tool)
        if ok:
            print(f"✅ {tool} {'(≥'+min_version+')' if min_version else ''}")
        else:
            print(f"❌ {tool} {'(需≥'+min_version+')' if min_version else ''}")
            missing.append(tool)
    print("="*50)
    if not missing:
        print("🎉 所有工具依赖满足!")
        with open("check_env.log", "w") as f:
            f.write("ALL OK")
        sys.exit(0)
    else:
        print(f"⚠️ 缺失{len(missing)}个工具依赖: {', '.join(missing)}")
        print("💡 补救方案: 使用conda install 或 pip install 安装缺失依赖。")
        with open("check_env.log", "w") as f:
            f.write("MISSING: " + ", ".join(missing))
        sys.exit(1)

if __name__ == "__main__":
    main()
