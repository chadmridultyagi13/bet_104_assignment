import glob
import subprocess

configfile: "config.yaml"

TARGET_RESIDUE = config["target_aa"]
PROTEIN_IDS = [f.split("/")[-1].replace(".ss.out", "") for f in glob.glob("stride_data/*.ss.out")]

rule all:
    input:
        expand("triplet_data/triplet_for_{aa}_in_{pdb}.tsv", pdb=PROTEIN_IDS, aa=[TARGET_RESIDUE])

rule extract_context:
    input:
        ss = "stride_data/{pdb}.ss.out"
    output:
        tsv = "triplet_data/triplet_for_{aa}_in_{pdb}.tsv"
    log:
        "logs/triplets/{pdb}_{aa}.log"
    params:
        aa = "{aa}"
    run:
        with open(log[0], "w") as lf:
            subprocess.run(
                ["python", "scripts/build_triplets.py", input.ss, output.tsv, params.aa],
                check=True, stderr=lf
            )
