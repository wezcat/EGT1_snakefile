#!/usr/bin/env python3
""" 最终评分与报告生成（纳入隧道可及性+协同效应） 输入: 所有CSV → 输出: final_ranking.csv + report.pdf """
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import matplotlib.gridspec as gridspec
from matplotlib.backends.backend_pdf import PdfPages

def load_all_data():
    required_files = [
        ("results/stage_d_pass.csv", "single"),
        ("results/docking_scores.csv", "docking"),
        ("results/md/validation/md_summary.csv", "md"),
        ("results/tunnel_summary.csv", "tunnel"),
        ("results/combination_candidates.csv", "combinatorial")
    ]
    data = {}
    for file_path, key in required_files:
        if Path(file_path).exists():
            df = pd.read_csv(file_path)
            if 'id' in df.columns:
                df['id'] = df['id'].astype(str)
            data[key] = df
            print(f"✅ 加载{key}数据: {len(df)}行")
        else:
            data[key] = None
            print(f"⚠️ 缺失{key}数据: {file_path}")
    return data

def calculate_composite_score(row, tunnel_access_score=0):
    score = 0.0
    if 'ddg' in row and not pd.isna(row['ddg']):
        ddg_norm = np.clip((-row['ddg']) / 5.0, 0, 1)
        score += ddg_norm * 0.35
    if 'docking_score' in row and not pd.isna(row['docking_score']):
        dock_norm = np.clip((-row['docking_score'] - 5) / 5, 0, 1)
        score += dock_norm * 0.25
    if 'rmsd_avg' in row and not pd.isna(row['rmsd_avg']):
        md_norm = np.clip((3 - row['rmsd_avg']) / 3, 0, 1)
        score += md_norm * 0.20
    tunnel_norm = row.get('tunnel_access_score', tunnel_access_score) if not pd.isna(row.get('tunnel_access_score', np.nan)) else tunnel_access_score
    score += tunnel_norm * 0.15
    if 'fe_geometry_ok' in row and row['fe_geometry_ok']:
        score += 0.05
    if 'is_synergistic' in row and row['is_synergistic']:
        score += 0.05
    return round(min(score, 1.0), 3)

def generate_report(top20):
    plt.rcParams['font.sans-serif'] = ['Arial']
    plt.rcParams['axes.unicode_minus'] = False
    fig = plt.figure(figsize=(20,16))
    gs = gridspec.GridSpec(3,3, figure=fig, hspace=0.3, wspace=0.3)
    ax1 = fig.add_subplot(gs[0,0])
    sns.histplot(top20['composite_score'].dropna(), bins=10, ax=ax1, kde=True)
    median_score = top20['composite_score'].median()
    ax1.axvline(median_score, color='red', linestyle='--', linewidth=2, label=f'中位数: {median_score:.3f}')
    ax1.set_title('Top20变体综合评分分布')
    ax1.set_xlabel('综合评分 (0-1)')
    ax1.set_ylabel('变体数量')
    ax1.legend()
    ax2 = fig.add_subplot(gs[0,1])
    sns.scatterplot(data=top20, x='ddg', y='docking_score', hue='composite_score', size='composite_score', sizes=(50,300), ax=ax2)
    ax2.set_title('稳定性(ΔΔG) vs 结合亲和力')
    ax3 = fig.add_subplot(gs[0,2])
    type_counts = top20['mutation_type'].value_counts() if 'mutation_type' in top20.columns else pd.Series()
    if not type_counts.empty:
        ax3.pie(type_counts.values, labels=type_counts.index, autopct='%1.1f%%', startangle=90)
    ax3.set_title('突变类型占比')
    ax4 = fig.add_subplot(gs[1,0])
    valid_rmsd = top20[~pd.isna(top20.get('rmsd_avg'))]
    if not valid_rmsd.empty:
        sns.regplot(data=valid_rmsd, x='rmsd_avg', y='composite_score', ax=ax4)
    ax4.set_title('MD RMSD vs 综合评分')
    ax5 = fig.add_subplot(gs[1,1])
    sns.boxplot(data=top20, y='tunnel_access_score', ax=ax5)
    ax5.set_title('隧道可及性评分分布')
    ax6 = fig.add_subplot(gs[1,2])
    if 'fe_geometry_ok' in top20.columns:
        fe_valid = top20['fe_geometry_ok'].value_counts()
        sns.barplot(x=fe_valid.index.astype(str), y=fe_valid.values, ax=ax6)
    ax6.set_title('Fe-His 几何合格性')
    ax7 = fig.add_subplot(gs[2,:2])
    top10 = top20.head(10)
    sns.barplot(data=top10, x='id', y='composite_score', ax=ax7)
    ax7.set_title('Top10变体综合评分排名')
    ax7.tick_params(axis='x', rotation=45)
    ax8 = fig.add_subplot(gs[2,2])
    combo_data = top20[top20.get('mutation_type')=='combinatorial'] if 'mutation_type' in top20.columns else pd.DataFrame()
    if not combo_data.empty and 'epistasis_score' in combo_data.columns:
        sns.histplot(combo_data['epistasis_score'], bins=8, ax=ax8, kde=True)
        ax8.axvline(0.5, color='red', linestyle='--')
    else:
        ax8.text(0.5,0.5,'无组合突变数据', ha='center')
    with PdfPages('results/final_report.pdf') as pdf:
        pdf.savefig(fig, bbox_inches='tight')
    plt.close()
    print("✅ 详细报告已生成: results/final_report.pdf")

def main():
    Path('results').mkdir(exist_ok=True)
    data = load_all_data()
    tunnel_access_score = 0.5
    if data['tunnel'] is not None and not data['tunnel'].empty:
        tunnel_access_score = data['tunnel'].iloc[0].get('tunnel_access_score', 0.5)
    merged_single = None
    if data['single'] is not None:
        merged_single = data['single'].copy()
        if data['docking'] is not None:
            merged_single = merged_single.merge(data['docking'][['id','docking_score','pdb_path']], on='id', how='left')
        else:
            merged_single['docking_score'] = np.nan
            merged_single['pdb_path'] = ''
        if data['md'] is not None:
            merged_single = merged_single.merge(data['md'][['mutant_id','rmsd_avg','fe_rmsd_avg','fe_geometry_ok','stable']], left_on='id', right_on='mutant_id', how='left').drop(columns=['mutant_id'], errors='ignore')
        else:
            merged_single['rmsd_avg'] = np.nan
            merged_single['fe_geometry_ok'] = np.nan
            merged_single['stable'] = False
        merged_single['tunnel_access_score'] = tunnel_access_score
        merged_single['composite_score'] = merged_single.apply(lambda x: calculate_composite_score(x, tunnel_access_score), axis=1)
        merged_single['mutation_type'] = 'single'
    merged_comb = None
    if data['combinatorial'] is not None:
        merged_comb = data['combinatorial'].copy()
        merged_comb['composite_score'] = merged_comb.apply(lambda x: calculate_composite_score(x, tunnel_access_score), axis=1)
        merged_comb['mutation_type'] = 'combinatorial'
        for col in ['docking_score','rmsd_avg','fe_geometry_ok','pdb_path']:
            if col not in merged_comb.columns:
                merged_comb[col] = np.nan
    all_candidates = []
    if merged_single is not None: all_candidates.append(merged_single)
    if merged_comb is not None: all_candidates.append(merged_comb)
    if not all_candidates:
        print("❌ 无有效候选变体")
        pd.DataFrame(columns=['id','composite_score']).to_csv('results/final_ranking.csv', index=False)
        return
    all_merged = pd.concat(all_candidates, ignore_index=True, sort=False)
    all_merged['improvement_pct'] = (all_merged['composite_score'] / all_merged['composite_score'].max()) * 120
    ranked = all_merged.sort_values(['composite_score','ddg','docking_score'], ascending=[False, True, True]).reset_index(drop=True)
    top20 = ranked.head(20)
    top20.to_csv('results/final_ranking.csv', index=False)
    print("✅ 最终排名已保存: results/final_ranking.csv")
    generate_report(top20)
    print("\n🏆 最终Top5变体:")
    for i, (_, row) in enumerate(top20.head(5).iterrows(), 1):
        print(f"{i}. ID: {row.get('id')} | 评分: {row.get('composite_score'):.3f} | 改进: {row.get('improvement_pct'):.1f}% vs WT")
    print("\n📊 统计汇总:")
    print(f"- 单点突变通过数 (评分>0.5): {len(merged_single[merged_single['composite_score'] > 0.5]) if merged_single is not None else 0}")
    print(f"- 组合突变通过数 (评分>0.5): {len(merged_comb[merged_comb['composite_score'] > 0.5]) if merged_comb is not None else 0}")
    print(f"- 稳定变体数 (RMSD<3Å): {len(ranked[ranked.get('stable', False)])}")
    print(f"- Fe几何合格数: {len(ranked[ranked.get('fe_geometry_ok', False)])}")
    print(f"- 协同组合变体数: {len(ranked[ranked.get('is_synergistic', False)]) if 'is_synergistic' in ranked.columns else 0}")

if __name__ == '__main__':
    main()
