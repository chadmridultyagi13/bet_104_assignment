import sys
import re
import os
import pandas as pd


class StrideParser:

    THREE_TO_ONE = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
    }

    def __init__(self, filepath):
        self.filepath = filepath
        self.pdb_id = os.path.basename(filepath).split(".")[0]
        self._residues = None

    def _parse_asg(self, line):
        cols = line.split()
        if len(cols) < 10:
            return None
        m = re.match(r"\d+", cols[3])
        if not m:
            return None
        try:
            return {
                "res3": cols[1], "chain": cols[2],
                "resnum": int(m.group()), "idx": int(cols[4]),
                "ss_code": cols[5], "ss_name": cols[6],
                "phi": float(cols[7]), "psi": float(cols[8]),
                "area": float(cols[9]),
            }
        except (ValueError, IndexError):
            return None

    @property
    def residues(self):
        if self._residues is None:
            self._residues = []
            with open(self.filepath) as fh:
                for line in fh:
                    if line.startswith("ASG"):
                        rec = self._parse_asg(line)
                        if rec:
                            self._residues.append(rec)
        return self._residues

    def get_tripeptides(self, target_aa):
        rows = []
        for i in range(1, len(self.residues) - 1):
            center = self.residues[i]
            if center["res3"] != target_aa:
                continue
            prev = self.residues[i - 1]
            nxt = self.residues[i + 1]
            seq = "".join(self.THREE_TO_ONE.get(r["res3"], "X") for r in (prev, center, nxt))
            ss_tri = prev["ss_code"] + center["ss_code"] + nxt["ss_code"]
            pos = (f"{center['chain']}:{prev['resnum']},"
                   f"{center['chain']}:{center['resnum']},"
                   f"{center['chain']}:{nxt['resnum']}")
            for res in (prev, center, nxt):
                rows.append([
                    res["res3"], res["chain"], res["resnum"], res["idx"],
                    res["ss_code"], res["ss_name"], res["phi"], res["psi"], res["area"],
                    self.THREE_TO_ONE.get(res["res3"], "X"), seq, ss_tri, self.pdb_id, pos
                ])
        return rows


def main():
    stride_file = sys.argv[1]
    out_file = sys.argv[2]
    target_aa = sys.argv[3]

    parser = StrideParser(stride_file)
    rows = parser.get_tripeptides(target_aa)
    pd.DataFrame(rows).to_csv(out_file, sep="\t", index=False, header=False)


if __name__ == "__main__":
    main()
