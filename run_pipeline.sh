#!/bin/bash
CORES=8
export PROTEINS_DIR="${1:-protein_pdbs}"
export STRIDE_EXEC="${2:-/usr/local/bin/stride}"
echo " PDB to STRIDE"
snakemake -s stride_runner.smk --cores $CORES --keep-going
echo "STRIDE to Contexts"
snakemake -s triplet_extractor.smk --cores $CORES --keep-going
echo "Contexts to Angle list"
snakemake -s dihedral_calculator.smk --cores $CORES --keep-going
echo "Plot"
Rscript scripts/render_plot.R
echo "Done. Output: measurements/angle_plot.png"
