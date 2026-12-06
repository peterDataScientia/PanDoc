"""Explicit, reproducible native-ligand workflows for the local CLI."""
import csv
import math
import re
from pathlib import Path
from . import campaign


def fetch(root, kind, ids, name=None):
    import requests
    if name and (len(ids) != 1 or not re.fullmatch(r"[A-Za-z0-9_-]+", name)):
        raise ValueError("--name requires one ID and a safe filename")
    for ident in ids:
        if kind == "pdb":
            if not re.fullmatch(r"[A-Za-z0-9]{4}", ident):
                raise ValueError("Invalid PDB ID")
            url = f"https://files.rcsb.org/download/{ident.upper()}.cif"
            target = root / "structures" / f"{name or ident.upper()}.cif"
        else:
            if not ident.isdecimal():
                raise ValueError("PubChem requires numeric CID")
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{ident}/SDF"
            target = root / "compounds" / f"{name or ident}.sdf"
        try:
            response = requests.get(url, timeout=60)
            response.raise_for_status()
        except requests.RequestException as exc:
            raise ValueError(f"Download failed: {ident}: {exc}") from exc
        if not response.content:
            raise ValueError("Empty download")
        target.parent.mkdir(exist_ok=True)
        with target.open("xb") as f:
            f.write(response.content)
        print(target)


def native(source, mapping, output, alternate):
    from . import core, cli_prepare
    from rdkit import Chem
    output.mkdir(parents=True, exist_ok=True)
    paths = {p.stem: p for p in cli_prepare.structures(source)}
    with mapping.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        stem, residue = r["receptor"], r["residue"]
        pdb = cli_prepare.read_structure(paths[stem])
        selected = core.select(pdb, {residue}, alternate=alternate)
        component = residue.split(":")[-1]
        definition = core.fetch_ccd(component)
        check = core.ccd_atom_name_check(selected, definition)
        if check["status"] != "match":
            raise ValueError(f"{stem}: CCD atom mapping not verified: {check}")
        mol = core.reference_from_pdb(selected, definition["smiles"])
        mol.SetProp("_Name", stem)
        target = output / (stem + ".sdf")
        if target.exists():
            raise ValueError(f"Existing reference: {target}")
        with Chem.SDWriter(str(target)) as writer:
            writer.write(mol)
        print(target)


def references(folder, receptor):
    matches = [p for p in folder.glob("*.sdf") if p.stem == receptor or p.stem.startswith(receptor + "_")]
    if len(matches) != 1:
        raise ValueError(f"{receptor}: expected exactly one reference SDF")
    return matches[0]


def grid_native(receptors, refs, output, padding):
    from rdkit import Chem
    if not math.isfinite(padding) or padding <= 0:
        raise ValueError("Positive finite padding required")
    rows = []
    for p in campaign.files(receptors):
        mol = Chem.MolFromMolFile(str(references(refs, p.stem)))
        if mol is None or not mol.GetNumConformers() or not mol.GetConformer().Is3D():
            raise ValueError(f"Invalid 3D reference: {p.stem}")
        xyz = Chem.RemoveHs(mol).GetConformer().GetPositions()
        lo, hi = xyz.min(axis=0), xyz.max(axis=0)
        size = hi-lo+2*padding
        if not all(math.isfinite(x) for x in size) or any(size > 60):
            raise ValueError("Invalid grid size")
        rows.append([p.name, *((lo+hi)/2), *size])
    if output.exists() and len(output.read_text().splitlines()) > 1:
        raise ValueError("Grid already populated; choose another output")
    with output.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(campaign.GRID_FIELDS)
        w.writerows(rows)


def export_all(root, output):
    fields = ["campaign_id", "receptor", "ligand", "seed", "rank", "score_kcal_mol", "pdbqt", "sdf", "task_id"]
    count = 0
    with output.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fields)
        w.writeheader()
        for manifest in sorted((root / ".pandock/campaigns").glob("*/manifest.json")):
            job = manifest.parent
            path, _ = campaign.export(job)
            with path.open(newline="", encoding="utf-8") as source:
                for row in csv.DictReader(source):
                    row.update(campaign_id=job.name, pdbqt=str(job / row["pdbqt"]), sdf=str(job / row["sdf"]))
                    w.writerow(row)
                    count += 1
    print(f"{count} pose rows | {output}")


def validate(job, refs, cutoff):
    from rdkit import Chem
    from . import core
    if not math.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Positive RMSD cutoff required")
    path, _ = campaign.export(job)
    groups = {}
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("No completed poses")
    for row in rows:
        ref = Chem.MolFromMolFile(str(references(refs, Path(row["receptor"]).stem)))
        pose = Chem.SDMolSupplier(str(job / row["sdf"]))[int(row["rank"])-1]
        if ref is None or pose is None:
            raise ValueError("Invalid molecular record")
        value = core.reference_rmsd(ref, pose)
        row.update(rmsd_A=value, validation="PASS" if value <= cutoff else "FAIL")
        groups.setdefault(row["task_id"], []).append(row)
    with (job / "validation.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for task, poses in groups.items():
        best = min(poses, key=lambda x: x["rmsd_A"])
        top = min(poses, key=lambda x: int(x["rank"]))
        print(f"{best['receptor']} | seed {best['seed']} | rank 1 {top['rmsd_A']:.3f} A | best rank {best['rank']} {best['rmsd_A']:.3f} A | {best['validation']}")
    return 0
