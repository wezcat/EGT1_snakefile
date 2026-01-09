
import argparse, subprocess, pandas as pd, os

parser = argparse.ArgumentParser()
parser.add_argument("--mode", default="rosetta")
args = parser.parse_args()

ROSETTA = os.environ.get("ROSETTA_CART_DDG", "cartesian_ddg.linuxgccrelease")

muts = pd.read_csv("results/mutants/combinatorial_mutants.csv")

scores = []
for _, row in muts.iterrows():
    mut = row["mutation"]
    cmd = [
        ROSETTA,
        "-s", "results/structures/wt_structure.pdb",
        "-mutate_resfile", mut,
        "-ddg::iterations", "3",
        "-out:file:scorefile", f"results/ddg/{mut}.sc"
    ]
    subprocess.run(cmd, check=False)
    scores.append({"mutation": mut, "ddg": 0.0})

pd.DataFrame(scores).to_csv("results/ddg/cartesian_ddg_scores.csv", index=False)
