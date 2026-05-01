import sys
import os
import gzip
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from tqdm import tqdm


class DihedralMeasurer:

    SIZE_MAP = {
        "K": "Large",  "R": "Bulky",        "D": "Intermediate", "E": "Large",
        "G": "Tiny",   "A": "Tiny",         "V": "Small",        "L": "Intermediate",
        "I": "Intermediate", "M": "Large",  "P": "Small",        "S": "Small",
        "T": "Small",  "N": "Intermediate", "Q": "Large",        "C": "Small",
        "F": "Bulky",  "Y": "Bulky",        "W": "Bulky",        "H": "Large"
    }

    def __init__(self, triplet_dir, proteins_dir, target_aa):
        self.triplet_dir = triplet_dir
        self.proteins_dir = proteins_dir
        self.target_aa = target_aa
        self.results = []

    @staticmethod
    def signed_angle(v1, v2, axis):
        v1 = v1 / np.linalg.norm(v1)
        v2 = v2 / np.linalg.norm(v2)
        axis = axis / np.linalg.norm(axis)
        return np.degrees(np.arctan2(np.dot(np.cross(v1, v2), axis), np.dot(v1, v2)))

    def _load_structure(self, pdb_id):
        path = os.path.join(self.proteins_dir, f"{pdb_id}.pdb.gz")
        if not os.path.exists(path):
            return None
        with gzip.open(path, "rt") as fh:
            return PDBParser(QUIET=True).get_structure(pdb_id, fh)

    def _get_residue(self, structure, chain_id, resnum):
        try:
            for model in structure:
                for res in model[chain_id]:
                    if res.id[1] == resnum:
                        return res
        except Exception:
            return None
        return None

    @staticmethod
    def _ca_coord(res):
        return res["CA"].get_coord() if res and "CA" in res else None

    @staticmethod
    def _sc_centroid(res):
        backbone = {"N", "CA", "C", "O"}
        coords = [a.get_coord() for a in res if a.get_name() not in backbone]
        return np.mean(coords, axis=0) if coords else None

    def _process_triplet(self, structure, prev_row, cent_row, next_row):
        chain = cent_row[1]
        res_p = self._get_residue(structure, chain, int(prev_row[2]))
        res_c = self._get_residue(structure, chain, int(cent_row[2]))
        res_n = self._get_residue(structure, chain, int(next_row[2]))
        if not all([res_p, res_c, res_n]):
            return None
        ca_p, ca_c, ca_n = self._ca_coord(res_p), self._ca_coord(res_c), self._ca_coord(res_n)
        sc_p, sc_c = self._sc_centroid(res_p), self._sc_centroid(res_c)
        if any(x is None for x in [ca_p, ca_c, ca_n, sc_p, sc_c]):
            return None
        axis = ca_c - ca_p
        if np.linalg.norm(axis) == 0:
            return None
        try:
            angle = self.signed_angle(sc_p - ca_p, sc_c - ca_c, axis)
        except Exception:
            return None
        aa1 = prev_row[9]
        size = self.SIZE_MAP.get(aa1, "Unknown")
        return [prev_row[12], aa1, size, angle] if size != "Unknown" else None

    def run(self):
        files = [f for f in os.listdir(self.triplet_dir) if f.endswith(".tsv")]
        for fname in tqdm(files, desc="Processing triplets"):
            path = os.path.join(self.triplet_dir, fname)
            if os.path.getsize(path) == 0:
                continue
            try:
                df = pd.read_csv(path, sep="\t", header=None)
            except Exception:
                continue
            if df.empty:
                continue
            pdb_id = df.iloc[0, 12]
            structure = self._load_structure(pdb_id)
            if structure is None:
                continue
            for i in range(0, len(df) - 2, 3):
                try:
                    p, c, n = df.iloc[i], df.iloc[i + 1], df.iloc[i + 2]
                except IndexError:
                    continue
                if c[0] != self.target_aa or c[11] != "HHH":
                    continue
                result = self._process_triplet(structure, p, c, n)
                if result:
                    self.results.append(result)
        return self

    def save(self, output_path):
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df = pd.DataFrame(self.results, columns=["pdb", "left_aa", "size_class", "angle"])
        df.to_csv(output_path, sep="\t", index=False)
        print(f"Saved: {output_path}  |  Total angles: {len(df)}")


def main():
    triplet_dir = sys.argv[1]
    out_file = sys.argv[2]
    target_aa = sys.argv[3]
    proteins_dir = sys.argv[4] if len(sys.argv) > 4 else "protein_pdbs"

    DihedralMeasurer(triplet_dir, proteins_dir, target_aa).run().save(out_file)


if __name__ == "__main__":
    main()
