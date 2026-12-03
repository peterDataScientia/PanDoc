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
import os

exe = Path(sys.argv[1]).resolve()
# Ensure this script tests the installed executable outside the checkout.
with tempfile.TemporaryDirectory(prefix="PanDock CLI Smoke ") as temp:
    root = Path(temp) / "matrix project"
    def cli(*args):
        result = subprocess.run([str(exe), *map(str, args)], cwd=root if root.exists() else temp,
                                text=True, capture_output=True, timeout=180)
        print(result.stdout, result.stderr, flush=True)
        if result.returncode:
            raise RuntimeError(f"CLI exited {result.returncode}: {args}")
        return result.stdout
    from importlib.metadata import version
    assert "PanDockLab " + version("pandocklab") in cli("--version")
    help_text = cli("--help")
    assert "_run" not in help_text and "_task" not in help_text and "prepare" in help_text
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

    # Full CLI pipeline from raw molecular inputs in a separate project.
    root = Path(temp) / "preparation project"
    cli("init", root)
    peptide = Chem.AddHs(Chem.MolFromSequence("AGDKA"))
    assert AllChem.EmbedMolecule(peptide, randomSeed=2026) == 0
    AllChem.MMFFOptimizeMolecule(peptide)
    pdb = Chem.MolToPDBBlock(Chem.RemoveHs(peptide))
    for name in ("model_a.pdb", "model_b.pdb"):
        (root / "structures" / name).write_text(pdb)
    cli("inspect", "--input", "structures")
    cli("prepare", "receptors", "--input", "structures", "--ph", "7.4", "--repair")
    assert not list((root / "proteins").glob("*.pdbqt")), "Approval was bypassed"
    for name in ("model_a", "model_b"):
        assert (root / "proteins" / "_review" / name / "review.csv").is_file()
    cli("review", "--approve")
    assert len(list((root / "proteins").glob("*.pdbqt"))) == 2
    (root / "compounds" / "ligands.csv").write_text("name,smiles\nethanol,CCO\npropanol,CCCO\n")
    cli("prepare", "ligands", "--input", "compounds", "--ph", "7.4")
    ligands = list((root / "ligands").glob("*.pdbqt"))
    assert len(ligands) >= 2
    (root / "residues.csv").write_text("receptor,residues\nmodel_a.pdbqt,A:2 A:3\nmodel_b.pdbqt,A:2 A:3\n")
    cli("grid", "--residue-map", "residues.csv", "--padding", "4")
    cli("submit", "--workers", "2", "--exhaustiveness", "1", "--poses", "2", "--foreground")
    cli("results")
    job = next((root / ".pandock" / "campaigns").iterdir())
    with (job / "results.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len({(r["receptor"], r["ligand"], r["seed"]) for r in rows}) == 2 * len(ligands)
    assert all((job / row["sdf"]).is_file() for row in rows)
    print("Installed full CLI pipeline: inspection, PROPKA review, Meeko receptor/ligand preparation, Molscrub, grids, Vina and export passed.")
