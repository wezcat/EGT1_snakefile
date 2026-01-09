
configfile: "config/config.yaml"

rule all:
    input:
        "results/final_ranked_mutants.csv"

rule hotspots:
    input:
        pdb="data/wt_structure_raw.pdb",
        fasta="data/egt1_sequence.fasta"
    output:
        "results/hotspots.csv"
    shell:
        "python scripts/hotspot_analysis.py"

rule combinatorial:
    input:
        "results/hotspots.csv"
    output:
        "results/mutants/combinatorial_mutants.csv"
    shell:
        "python scripts/combinatorial_design.py"

rule ddg:
    input:
        pdb="results/structures/wt_structure.pdb",
        muts="results/mutants/combinatorial_mutants.csv"
    output:
        "results/ddg/cartesian_ddg_scores.csv"
    shell:
        "python scripts/mutant_screening.py --mode rosetta"

rule final_rank:
    input:
        ddg="results/ddg/cartesian_ddg_scores.csv"
    output:
        "results/final_ranked_mutants.csv"
    shell:
        "python scripts/final_ranking.py"
