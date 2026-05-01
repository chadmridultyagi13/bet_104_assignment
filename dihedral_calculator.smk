configfile: "config.yaml"
import glob
import os
import subprocess

TARGET_RESIDUE = config["target_aa"]
PROTEIN_IDS = [f.split("/")[-1].replace(".ss.out", "") for f in glob.glob("stride_data/*.ss.out")]

rule all:
    input:
        "measurements/angles.tsv"

rule calculate_angles:
    input:
        expand("triplet_data/triplet_for_{aa}_in_{pdb}.tsv", pdb=PROTEIN_IDS, aa=[TARGET_RESIDUE])
    output:
        "measurements/angles.tsv"
    log:
        "logs/dihedrals.log"
    params:
        aa=TARGET_RESIDUE,
        proteins_dir=os.environ.get("PROTEINS_DIR", "protein_pdbs")
    run:
        with open(log[0], "w") as lf:
            subprocess.run(
                ["python", "scripts/measure_dihedrals.py",
                 "triplet_data", output[0], params.aa, params.proteins_dir],
                check=True, stderr=lf
            )
