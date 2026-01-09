#!/usr/bin/env python3
""" Egt1酶计算设计Pipeline一键运行脚本 执行流程: 环境检查 → Fe几何修复 → Fe力场参数化 → 热点分析 → 突变体生成 → 对接/ddG筛选 → 隧道分析 → MD模拟 → 组合设计 → 最终排名 """
import os, sys, subprocess
from pathlib import Path

def run_command(cmd, desc, critical=False):
    print('\n' + '='*60)
    print(f"📌 步骤: {desc}")
    print('命令:', ' '.join(cmd))
    print('='*60)
    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        print(f"✅ {desc} 完成")
        if result.stdout:
            print('输出摘要:', result.stdout[:500])
        return True
    except subprocess.CalledProcessError as e:
        print(f"❌ {desc} 失败: {e.stderr}")
        if critical:
            print('💥 关键步骤失败，终止Pipeline'); sys.exit(1)
        else:
            print('⚠️ 非关键步骤失败，继续执行后续流程')
            return False

def main():
    for d in ["data","results","results/structures","results/mutants","results/tunnels","results/md/initial","results/md/validation"]:
        Path(d).mkdir(parents=True, exist_ok=True)
    # 1. 环境检查（关键）
    run_command([sys.executable, "scripts/check_env.py"], "环境检查", critical=True)
    # 2. Fe几何修复（如果有raw pdb）
    input_pdb = "data/wt_structure_raw.pdb"
    adjusted_pdb = "results/structures/wt_structure.pdb"
    if Path(input_pdb).exists():
        run_command([sys.executable, "scripts/adjust_his_dihedral.py", input_pdb, adjusted_pdb], "Fe-His几何修复", critical=True)
    else:
        print(f"⚠️ 未找到 {input_pdb}，期望用户提供原始PDB，跳过几何修复（请确保 results/structures/wt_structure.pdb 存在）")
    # 3. Fe力场参数化（关键）
    run_command([sys.executable, "scripts/run_mcpb.py", adjusted_pdb, "results/structures/Fe_egt1.frcmod"], "Fe离子力场参数化", critical=True)
    # 4. 热点分析与突变体生成
    run_command([sys.executable, "scripts/hotspot_analysis.py"], "热点分析与突变体生成")
    # 5. 突变体筛选: 生成mutant pdbs + 对接 + ddG估算
    run_command([sys.executable, "scripts/mutant_screening.py"], "突变体对接与ΔΔG筛选（阶段D）")
    # 6. 隧道分析
    run_command([sys.executable, "scripts/tunnel_analysis.py"], "隧道分析与隧道优化突变设计")
    # 7. 初始MD筛选（Top10，10ns）
    run_command([sys.executable, "scripts/setup_md.py", "--input", "results/docking_scores.csv", "--output", "results/md/initial/md_summary.csv", "--stage", "initial", "--top_n", "10"], "初始MD模拟筛选（10ns）")
    # 8. 验证MD模拟（稳定突变体，50ns）
    run_command([sys.executable, "scripts/setup_md.py", "--input", "results/md/initial/md_summary.csv", "--output", "results/md/validation/md_summary.csv", "--stage", "validation"], "验证MD模拟（50ns）")
    # 9. 组合突变设计
    run_command([sys.executable, "scripts/combinatorial_design.py"], "组合突变设计（含协同效应预测）")
    # 10. 最终排名与报告生成
    run_command([sys.executable, "python", "scripts/final_ranking.py"], "最终评分排名与报告生成")
    print('\n🎉 Pipeline执行完成！关键输出文件:')
    print('- 最终排名: results/final_ranking.csv')
    print('- 详细报告: results/final_report.pdf')
    print('- 隧道分析结果: results/tunnel_summary.csv')
    print('- 组合突变库: results/combination_candidates.csv')

if __name__ == "__main__":
    main()
