# Helix Tripeptide Dihedral Analysis

Quantifies the rotational relationship between consecutive sidechain vectors in alpha-helical tripeptides, with the goal of determining whether the steric bulk of the preceding residue systematically biases Arginine sidechain orientation.

---

## Background

Within a folded alpha-helix, consecutive CA atoms are separated by ~3.8 Å and the helix repeats every 3.6 residues. The direction in which a sidechain points relative to its neighbor is geometrically constrained but not fixed — bulkier neighbors may force the ARG sidechain to rotate away. This pipeline tests that hypothesis at proteome scale by computing a signed dihedral angle for every X–ARG–X tripeptide found in a helix across ~50,000 PDB structures.

---

## Data Flow

```
protein_pdbs/*.pdb.gz
        │
        ▼  stride_runner.smk
stride_data/*.ss.out
        │
        ▼  triplet_extractor.smk   (build_triplets.py)
triplet_data/triplet_for_ARG_in_{pdb}.tsv
        │
        ▼  dihedral_calculator.smk  (measure_dihedrals.py)
measurements/angles.tsv
        │
        ▼  render_plot.R
measurements/angle_plot.png
```

---

## File Reference

```
.
├── config.yaml              target residue
├── run_pipeline.sh          end-to-end entry point
├── stride_runner.smk        Stage 1 workflow (decompress + STRIDE)
├── triplet_extractor.smk    Stage 2 workflow (parse ASG lines)
├── dihedral_calculator.smk  Stage 3 workflow (load PDB, compute angles)
├── scripts/
│   ├── build_triplets.py    StrideParser class — reads .ss.out → TSV
│   ├── measure_dihedrals.py DihedralMeasurer class — reads TSV + PDB → angles
│   └── render_plot.R        ggplot2 density curves
├── protein_pdbs/            input compressed structures
├── decompressed/            temporary unzipped PDBs
├── stride_data/             STRIDE annotations
├── triplet_data/            per-PDB context TSVs
└── measurements/            final outputs
```

---

## Setup

**Install Python dependencies**

```bash
pip install biopython numpy pandas tqdm snakemake
```

**Install R dependencies**

```r
install.packages(c("ggplot2", "dplyr", "readr"))
```

**Confirm STRIDE is accessible**

```bash
which stride        # or pass the full path as the second argument
```

---

## Running

```bash
chmod +x run_pipeline.sh
./run_pipeline.sh [PROTEINS_DIR] [STRIDE_EXEC]
```

Defaults: `protein_pdbs/` and `/usr/local/bin/stride`. All four stages run with 8 cores each.

---

## Modules

### `build_triplets.py`

Implements `StrideParser` — a class that lazily parses ASG lines from a STRIDE output file via a `@property`. Calling `get_tripeptides(target_aa)` walks a sliding window over the residue list and emits three-row blocks (prev / center / next) for every matching center residue. Output is a headerless TSV with 14 fields per row.

### `measure_dihedrals.py`

Implements `DihedralMeasurer` — a class that holds pipeline state across all context TSVs. The `run()` method iterates TSV files, loads PDB structures via BioPython, and calls the `signed_angle()` static method for each qualifying tripeptide. `save()` writes `measurements/angles.tsv`. Supports method chaining: `DihedralMeasurer(...).run().save(path)`.

### `render_plot.R`

Reads `measurements/angles.tsv`, normalises angles to [−180°, 180°], and draws one density curve per size class using a predefined `SIZE_COLORS` palette and a reusable `base_theme`. Saves `measurements/angle_plot.png`.

---

## Output Format

`measurements/angles.tsv` — tab-separated, one row per tripeptide:

| Column | Type | Description |
|--------|------|-------------|
| `pdb` | string | PDB identifier |
| `left_aa` | char | 1-letter code of the preceding residue |
| `size_class` | string | Tiny / Small / Intermediate / Large / Bulky |
| `angle` | float | Signed dihedral angle in degrees (−180 to 180) |

---

## Environment Variables

| Variable | Default | Used by |
|----------|---------|---------|
| `PROTEINS_DIR` | `protein_pdbs` | `stride_runner.smk`, `dihedral_calculator.smk` |
| `STRIDE_EXEC` | `/usr/local/bin/stride` | `stride_runner.smk` |

---

## Configuration

```yaml
# config.yaml
target_aa: ARG
```
