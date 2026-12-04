"""Cross-runtime PROPKA consistency on identical synthetic peptide coordinates."""
import argparse
import json
import math
from pathlib import Path

CASES = {"agdk": "AGDKA", "acid_his": "ADEHA", "basic_cys": "ARKYC"}


def generate(root):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    root.mkdir(parents=True, exist_ok=True)
    for name, sequence in CASES.items():
        peptide = Chem.AddHs(Chem.MolFromSequence(sequence))
        params = AllChem.ETKDGv3()
        params.randomSeed = 2026
        params.maxIterations = 500
        if AllChem.EmbedMolecule(peptide, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(peptide, params) != 0:
                raise RuntimeError(f"Embedding failed: {name}")
        AllChem.MMFFOptimizeMolecule(peptide)
        (root / f"{name}.pdb").write_text(
            Chem.MolToPDBBlock(Chem.RemoveHs(peptide)), encoding="utf-8")


def predict(root, label):
    from importlib.metadata import version
    import hashlib
    import sys
    from pandoc.phprep import predict_protein_states
    results = {}
    for name in CASES:
        pdb = (root / f"{name}.pdb").read_bytes()
        rows, _ = predict_protein_states(pdb.decode("utf-8"), root / label / name, 7.4)
        if not rows or any(not math.isfinite(r["pKa"]) for r in rows):
            raise RuntimeError(f"Missing/nonfinite pKa results: {name}")
        results[name] = {"sha256": hashlib.sha256(pdb).hexdigest(),
                         "rows": sorted(rows, key=lambda row: row["residue"])}
    report = {"python": sys.version.split()[0], "propka": version("propka"),
              "numpy": version("numpy"), "cases": results}
    (root / f"{label}.json").write_text(json.dumps(report, indent=2), encoding="utf-8")


def compare(root):
    a, b = [json.loads((root / f"{label}.json").read_text(encoding="utf-8"))
            for label in ("py313", "py314")]
    assert a["python"].startswith("3.13.") and b["python"].startswith("3.14.")
    assert a["propka"] == b["propka"] == "3.5.1"
    assert a["numpy"] == b["numpy"]
    assert set(a["cases"]) == set(b["cases"]) == set(CASES)
    for name in CASES:
        x, y = a["cases"][name], b["cases"][name]
        assert x["sha256"] == y["sha256"], f"Input differs: {name}"
        assert x["rows"] == y["rows"], f"Prediction/assignment differs: {name}: {x['rows']} vs {y['rows']}"
        print(f"{name}: {len(x['rows'])} residue predictions identical at PROPKA report precision")
    print("PROPKA 3.13/3.14 numerical and protonation-state consistency passed (synthetic fixtures).")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("action", choices=["generate", "py313", "py314", "compare"])
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    root = args.directory.resolve()
    if args.action == "generate":
        generate(root)
    elif args.action == "compare":
        compare(root)
    else:
        predict(root, args.action)
