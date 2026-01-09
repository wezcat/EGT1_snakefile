#!/usr/bin/env python3
""" 分子动力学模拟设置（优化力场与稳定性分析） 输入: docking_scores.csv 或 results/md/initial/md_summary.csv """
import os
import sys
import argparse
import pandas as pd
import numpy as np
from openmm.app import *
from openmm import *
from openmm.unit import *
from MDAnalysis import Universe
from MDAnalysis.analysis import rms, pca
from scripts.utils import verify_fe_geometry

def setup_md_system(pdb_file, frcmod_file, output_dir, simulation_ns=50):
    os.makedirs(output_dir, exist_ok=True)
    pdb = PDBFile(pdb_file)
    forcefield = ForceField('amber14-all.xml', 'amber14/tip3p.xml')
    if os.path.exists(frcmod_file):
        try:
            forcefield.loadFile(frcmod_file)
            print(f"✅ 加载Fe专用力场: {frcmod_file}")
        except Exception as e:
            print(f"⚠️ 加载Fe力场失败: {e}")
    system = forcefield.createSystem(
        pdb.topology, nonbondedMethod=PME, nonbondedCutoff=1.0*nanometers,
        constraints=HBonds, rigidWater=True
    )
    integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 4*femtoseconds)
    platform = Platform.getPlatformByName('CUDA') if 'CUDA' in [p.getName() for p in Platform.getPlatforms()] else Platform.getPlatformByName('CPU')
    simulation = Simulation(pdb.topology, system, integrator, platform)
    simulation.context.setPositions(pdb.positions)
    print("⚡ 能量最小化...")
    simulation.minimizeEnergy(maxIterations=5000)
    simulation.context.setVelocitiesToTemperature(300*kelvin)
    simulation.reporters.append(DCDReporter(f"{output_dir}/trajectory.dcd", 1000))
    simulation.reporters.append(StateDataReporter(
        f"{output_dir}/md.log", 1000, step=True, potentialEnergy=True, temperature=True, density=True
    ))
    steps = int(simulation_ns * 1e9 / (4 * 1e-15))
    print(f"🎬 运行{simulation_ns}ns MD模拟（{steps}步）...")
    simulation.step(steps)
    print(f"✅ MD模拟完成: {output_dir}/trajectory.dcd")
    return {
        "trajectory": f"{output_dir}/trajectory.dcd",
        "log": f"{output_dir}/md.log",
        "topology": pdb_file
    }

def analyze_md_results(md_data):
    print("📊 分析MD模拟结果...")
    u = Universe(md_data["topology"], md_data["trajectory"])
    rmsd_calc = rms.RMSD(u, select='backbone')
    rmsd_calc.run()
    rmsd_avg = float(np.mean(rmsd_calc.results.rmsd[:, 2])) if hasattr(rmsd_calc.results, 'rmsd') else np.nan
    fe_atoms = u.select_atoms("name FE")
    fe_rmsd_avg = np.nan
    try:
        if len(fe_atoms) > 0:
            rmsd_fe = rms.RMSD(u, select='name FE')
            rmsd_fe.run()
            fe_rmsd_avg = float(np.mean(rmsd_fe.results.rmsd[:, 2]))
    except Exception:
        fe_rmsd_avg = np.nan
    rmsf = rms.RMSF(u, select='backbone')
    rmsf.run()
    rmsf_avg = float(np.mean(rmsf.results.rmsf))
    pca_analysis = pca.PCA(u, select='backbone')
    pca_analysis.run()
    pca_variance = float(pca_analysis.cumulated_variance[0]) if hasattr(pca_analysis, 'cumulated_variance') else np.nan
    fe_ok, fe_data = verify_fe_geometry(md_data["topology"])
    result = {
        "mutant_id": os.path.basename(md_data["topology"]).replace('.pdb',''),
        "rmsd_avg": round(rmsd_avg,3) if not np.isnan(rmsd_avg) else np.nan,
        "fe_rmsd_avg": round(fe_rmsd_avg,3) if not np.isnan(fe_rmsd_avg) else np.nan,
        "rmsf_avg": round(rmsf_avg,3),
        "pca_variance": round(pca_variance,3) if not np.isnan(pca_variance) else np.nan,
        "fe_geometry_ok": fe_ok,
        "stable": (rmsd_avg < 3.0) if not np.isnan(rmsd_avg) else False
    }
    print(f"✅ 分析结果: RMSD={result['rmsd_avg']}Å, Fe-RMSD={result['fe_rmsd_avg']}Å, 稳定={'是' if result['stable'] else '否'}")
    return result

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="docking_scores.csv or md previous summary")
    parser.add_argument("--output", required=True, help="md_summary.csv")
    parser.add_argument("--stage", choices=["initial", "validation"], default="initial")
    parser.add_argument("--top_n", type=int, default=10)
    parser.add_argument("--frcmod", default="results/structures/Fe_egt1.frcmod")
    args = parser.parse_args()
    docking_df = pd.read_csv(args.input)
    if args.stage == 'initial':
        top_mutants = docking_df.nsmallest(args.top_n, 'docking_score')
        simulation_ns = 10
    else:
        if 'stable' in docking_df.columns:
            top_mutants = docking_df[docking_df['stable'] == True]
        else:
            top_mutants = docking_df
        simulation_ns = 50
    print(f"🎯 阶段{args.stage}: 模拟{len(top_mutants)}个突变体（{simulation_ns}ns）")
    md_results = []
    for _, row in top_mutants.iterrows():
        pdb_file = row.get('pdb_path') or row.get('pdb')
        if not pdb_file or not os.path.exists(pdb_file):
            print(f"⚠️ PDB不存在: {pdb_file}")
            continue
        mutant_id = row.get('id') or os.path.basename(pdb_file).replace('.pdb','')
        output_dir = f"results/md/{args.stage}/{mutant_id}"
        md_data = setup_md_system(pdb_file, args.frcmod, output_dir, simulation_ns)
        analysis = analyze_md_results(md_data)
        md_results.append(analysis)
    pd.DataFrame(md_results).to_csv(args.output, index=False)
    print(f"🎉 MD分析完成: {args.output}")

if __name__ == '__main__':
    main()
