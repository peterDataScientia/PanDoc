"""Real installed CLI matrix smoke test (not a biological benchmark)."""
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from pandoc import core

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix="PanDock CLI Smoke ") as temp:
    root = Path(temp) / "matrix project"
    def cli(*args):
        result = subprocess.run([str(exe), *map(str, args)], cwd=root if root.exists() else temp,
                                text=True, capture_output=True, timeout=180)
        print(result.stdout, result.stderr, flush=True)
        if result.returncode:
            raise RuntimeError(f"CLI exited {result.returncode}: {args}")
        return result.stdout
    assert "PanDockLab 0.4.0" in cli("--version")
    cli("init", root)
    peptide = Chem.AddHs(Chem.MolFromSequence("AG"))
    assert AllChem.EmbedMolecule(peptide, randomSeed=2026) == 0
    AllChem.MMFFOptimizeMolecule(peptide)
    receptor = core.prepare_receptor(Chem.MolToPDBBlock(Chem.RemoveHs(peptide)), root / "prepared")
    for name in ("protein_a.pdbqt", "protein_b.pdbqt"):
        (root / "proteins" / name).write_bytes(Path(receptor).read_bytes())
    for name, smiles in (("ethanol", "CCO"), ("propanol", "CCCO")):
        core.write_ligand(core.molecule(smiles=smiles), root / "ligands" / (name + ".pdbqt"))
    (root / "grids.csv").write_text("receptor,center_x,center_y,center_z,size_x,size_y,size_z\n"
                                  "protein_a.pdbqt,0,0,0,12,12,12\n"
                                  "protein_b.pdbqt,0,0,0,12,12,12\n")
    cli("submit", "--workers", "2", "--threads", "1", "--exhaustiveness", "1",
        "--poses", "2", "--seeds", "2026")
    assert "COMPLETED" in cli("watch")
    cli("results")
    job = next((root / ".pandock" / "campaigns").iterdir())
    with (job / "results.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len({(r["receptor"], r["ligand"], r["seed"]) for r in rows}) == 4
    for row in rows:
        assert (job / row["sdf"]).is_file()
        assert (job / row["pdbqt"]).is_file()
    files = {p: p.stat().st_mtime_ns for p in (job / "tasks").glob("*/results.json")}
    assert len(files) == 4
    cli("resume", "--foreground")
    assert all(p.stat().st_mtime_ns == ts for p, ts in files.items())
    # Remove one completed result to force exactly one task to recover.
    lost = next(iter(files))
    lost.unlink()
    cli("resume", "--foreground")
    assert lost.exists()
    assert all(p.stat().st_mtime_ns == ts for p, ts in files.items() if p != lost)
    cli("results")
    print("Installed CLI: 2 x 2 matrix, detached execution, pose export and selective resume passed.")
