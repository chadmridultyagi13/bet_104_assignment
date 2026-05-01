import os
import glob

STRIDE_EXEC = os.environ.get("STRIDE_EXEC", "stride")
PROTEINS_DIR = os.environ.get("PROTEINS_DIR", "protein_pdbs")

PDB_LIST = [os.path.basename(f).replace(".pdb.gz", "") for f in glob.glob(f"{PROTEINS_DIR}/*.pdb.gz")]

rule all:
    input:
        expand("stride_data/{pdb}.ss.out", pdb=PDB_LIST)

rule unzip_pdb:
    input:
        pdb = f"{PROTEINS_DIR}/{{pdb}}.pdb.gz"
    output:
        unzipped = temp("decompressed/{pdb}.pdb")
    log:
        "logs/unzip/{pdb}.log"
    shell:
        "zcat {input.pdb} > {output.unzipped} 2> {log}"

rule run_stride:
    input:
        unzipped = "decompressed/{pdb}.pdb"
    output:
        ss_out = "stride_data/{pdb}.ss.out"
    log:
        "logs/stride/{pdb}.log"
    params:
        binary = STRIDE_EXEC
    shell:
        "{params.binary} {input.unzipped} > {output.ss_out} 2> {log}"
