"""Reviewed molecular preparation for the local CLI, using the GUI core."""
from __future__ import annotations

import csv
import math
import re
import shutil
import tempfile
from pathlib import Path

from . import campaign


def check_ph(ph):
    if not math.isfinite(ph) or not 0 <= ph <= 14:
        raise ValueError("pH must be finite and between 0 and 14")


def structures(path):
    path = Path(path).resolve()
    paths = [path] if path.is_file() else sorted(p for p in path.iterdir()
                                                if p.is_file() and p.suffix.lower() in {".pdb", ".cif", ".mmcif"})
    if not paths or any(p.suffix.lower() not in {".pdb", ".cif", ".mmcif"} for p in paths):
        raise ValueError("Provide PDB/mmCIF files or a directory containing them")
    if len({p.stem.casefold() for p in paths}) != len(paths):
        raise ValueError("Duplicate structure basenames")
    return paths


def read_structure(path):
    from . import core
    return core.normalize_structure(path.read_text(encoding="utf-8-sig"), path.suffix)


def inspect(path, output):
    from . import structure_checks
    output.mkdir(parents=True, exist_ok=True)
    for p in structures(path):
        report = structure_checks.check(read_structure(p), raw=True)
        campaign.write_json(output / (p.stem + ".json"), report)
        errors = sum(i["severity"] == "Error" for i in report["issues"])
        print(f"{p.name}: {report['residue_count']} residues; {errors} errors")


def analyze_receptors(source, output, ph, repair=False, protein_only=False, alternate=None, chains=None, retain=None, heme_coordination=None):
    from . import core, phprep, structure_checks
    check_ph(ph)
    if protein_only and retain:
        raise ValueError("--protein-only conflicts with --retain-cofactors")
    output.mkdir(parents=True, exist_ok=True)
    root = output / "_review"
    root.mkdir(exist_ok=True)
    failures = 0
    for path in structures(source):
        dest = root / path.stem
        try:
            if dest.exists() or (output / (path.stem + ".pdbqt")).exists():
                raise ValueError("Existing review/output; use a fresh output directory")
            dest.mkdir()
            pdb = read_structure(path)
            inventory = core.inspect(pdb)
            if chains:
                inventory = [r for r in inventory if r["chain"] in chains]
                if not set(chains).issubset({r["chain"] for r in inventory if r["kind"] == "Protein"}):
                    raise ValueError("Requested protein chain missing")
            keep = {r["residue"] for r in inventory if r["kind"] == "Protein" or (retain and (r["name"] in retain or r["residue"] in retain))}
            excluded = [r["residue"] for r in inventory if r["residue"] not in keep]
            if excluded and not (protein_only or retain):
                raise ValueError("Nonprotein components present; explicitly select --protein-only or --retain-cofactors")
            if retain and any(not any(r["residue"] in keep and token in (r["name"], r["residue"]) for r in inventory) for token in retain):
                raise ValueError("Requested cofactor missing")
            if any(r["alternatives"] for r in inventory if r["residue"] in keep) and not alternate:
                raise ValueError("Alternate conformers present; specify --alternate after review")
            selected = core.select(pdb, keep, alternate=alternate or "A")
            heme_sites = []
            if any(r["name"] == "HEM" and r["residue"] in keep for r in inventory):
                from . import heme_vina
                heme_sites = heme_vina.sites(selected, heme_coordination or "auto")
                campaign.write_json(dest / "heme_sites.json", heme_sites)
            (dest / "selected.pdb").write_text(selected, encoding="utf-8")
            if repair and retain and not heme_sites:
                raise ValueError("Repair protein separately before retaining cofactors; linked chemistry requires curated review")
            if repair and heme_sites:
                from . import heme_prep
                if any(r["kind"] != "Protein" and r["name"] != "HEM" and r["residue"] in keep for r in inventory):
                    raise ValueError("Repair with HEM and other retained cofactors is unsupported")
                final = heme_prep._merge_prepared_protein_and_heme(
                    core.repair_heavy_atoms(heme_prep._protein_without_component(selected, "HEM")),
                    heme_prep._component_only(selected, "HEM"))
                heme_sites = heme_vina.sites(final, heme_coordination or "auto")
                campaign.write_json(dest / "heme_sites.json", heme_sites)
            else:
                final = core.repair_heavy_atoms(selected) if repair else selected
            (dest / "reviewed_input.pdb").write_text(final, encoding="utf-8")
            changes = structure_checks.changes(selected, final)
            checks = structure_checks.check(final)
            campaign.write_json(dest / "structure_report.json",
                                {"source": str(path), "source_sha256": campaign.sha256(path),
                                 "excluded_residues": excluded, "alternate": alternate,
                                 "repair": repair, "input_checks": structure_checks.check(selected),
                                 "final_checks": checks, "changes": changes,
                                 "versions": core.versions()})
            if any(c["change"] == "Removed or renamed heavy atom" for c in changes):
                raise ValueError("Repair removed or renamed a deposited heavy atom; curated review required")
            if any(i["severity"] == "Error" for i in checks["issues"]):
                raise ValueError("Blocking structural errors; inspect structure_report.json")
            rows, _ = phprep.predict_protein_states(final, dest, ph)
            campaign.write_json(dest / "prediction.json", {"pH": ph, "rows": rows, "heme_coordination": heme_coordination, "heme_sites": heme_sites,
                                "input_sha256": campaign.sha256(dest / "reviewed_input.pdb")})
            with (dest / "review.csv").open("w", newline="", encoding="utf-8") as f:
                fields = ["residue", "residue_name", "pKa", "pH", "suggested_state",
                          "review_required", "selected_state"]
                writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
                writer.writeheader()
                for row in rows:
                    state = row["template"] or ("" if row["review_required"] else "KEEP")
                    for site in heme_sites:
                        if row["residue"] == site["residue"] and row["residue_name"] == "HIS":
                            state = site["template"]
                    writer.writerow({**row, "selected_state": state})
            print(f"REVIEW REQUIRED | {path.name} | {dest / 'review.csv'}", flush=True)
        except Exception as exc:
            failures += 1
            print(f"FAILED | {path.name} | {exc}", flush=True)
    return 1 if failures else 0


def reviewed_templates(prediction, review_path, histidine=None):
    from . import phprep
    with review_path.open(newline="", encoding="utf-8-sig") as f:
        records = list(csv.DictReader(f))
    selected = {r["residue"]: r["selected_state"].strip().upper() for r in records}
    rows = prediction["rows"]
    if len(records) != len(selected) or set(selected) != {r["residue"] for r in rows}:
        raise ValueError("Review must contain exactly one row per predicted residue")
    choices = {"ASP": {"ASP", "ASH"}, "GLU": {"GLU", "GLH"},
               "LYS": {"LYS", "LYN"}, "HIS": {"HID", "HIE", "HIP"}}
    overrides = {}
    for row in rows:
        residue, name = row["residue"], row["residue_name"]
        state = selected[residue]
        if name == "HIS" and not state and histidine:
            state = histidine
        if name not in choices:
            if row["review_required"]:
                raise ValueError(f"{residue}: unsupported proposed ionization; curated preparation required")
            if state != "KEEP":
                raise ValueError(f"{residue}: only KEEP supported")
        elif state not in choices[name]:
            raise ValueError(f"{residue}: choose explicitly from {sorted(choices[name])}")
        else:
            overrides[residue] = state
    return phprep.template_assignments(rows, overrides), overrides


def finish_receptors(output, histidine=None):
    from . import core
    root = output / "_review"
    directories = sorted(p for p in root.iterdir() if p.is_dir())
    if not directories:
        raise ValueError("No receptor reviews found")
    failures = 0
    for directory in directories:
        try:
            target = output / (directory.name + ".pdbqt")
            if target.exists():
                approval = campaign.read_json(directory / "approval.json")
                if campaign.sha256(target) != approval["pdbqt_sha256"]:
                    raise ValueError("Existing prepared output differs from approval; use a fresh output directory")
                if campaign.sha256(directory / "review.csv") != approval["review_sha256"]:
                    raise ValueError("Review changed after preparation; use a fresh output directory")
                print(f"ALREADY PREPARED | {target}", flush=True)
                continue
            prediction = campaign.read_json(directory / "prediction.json")
            inp = directory / "reviewed_input.pdb"
            if campaign.sha256(inp) != prediction["input_sha256"]:
                raise ValueError("Reviewed structure changed; analyze again")
            pdb = inp.read_text(encoding="utf-8")
            templates, overrides = reviewed_templates(prediction, directory / "review.csv", histidine)
            templates = core.normalize_terminal_templates(pdb, templates)
            prep = Path(tempfile.mkdtemp(prefix="prep-", dir=directory))
            if prediction.get("heme_sites"):
                from . import heme_vina
                for site in prediction["heme_sites"]:
                    if site["donor"] != "SG" and overrides.get(site["residue"], site["template"]) != site["template"]:
                        raise ValueError("Reviewed histidine state conflicts with Fe coordination")
                path = heme_vina.prepare(pdb, prep, templates, prediction["heme_sites"])
            else:
                path = core.prepare_receptor(pdb, prep, template_assignments=templates, heme_coordination_residue=prediction.get("heme_coordination"))
            campaign.write_json(directory / "approval.json", {"pH": prediction["pH"],
                                "review_sha256": campaign.sha256(directory / "review.csv"),
                                "selected_states": overrides, "templates": templates,
                                "histidine_policy": histidine, "versions": core.versions(),
                                "pdbqt_sha256": campaign.sha256(path), "prep_directory": prep.name})
            shutil.copyfile(path, target)
            print(f"PREPARED | {target}", flush=True)
        except Exception as exc:
            failures += 1
            print(f"FAILED | {directory.name} | {exc}", flush=True)
    return 1 if failures else 0


def ligand_records(source):
    from rdkit import Chem
    source = Path(source).resolve()
    paths = [source] if source.is_file() else sorted(p for p in source.iterdir() if p.suffix.lower() in {".csv", ".sdf", ".smi"})
    if not paths:
        raise ValueError("No CSV, SMI or SDF inputs")
    for path in paths:
        if path.suffix.lower() == ".csv":
            with path.open(newline="", encoding="utf-8-sig") as f:
                for i, row in enumerate(csv.DictReader(f), 1):
                    yield row.get("name") or f"{path.stem}_{i}", row.get("smiles"), None
        elif path.suffix.lower() == ".smi":
            for i, line in enumerate(path.read_text().splitlines(), 1):
                if line.strip() and not line.lstrip().startswith("#"):
                    parts = line.split(maxsplit=1)
                    yield parts[1] if len(parts) > 1 else f"{path.stem}_{i}", parts[0], None
        elif path.suffix.lower() == ".sdf":
            for i, mol in enumerate(Chem.SDMolSupplier(str(path), removeHs=False), 1):
                name = mol.GetProp("_Name") if mol is not None and mol.HasProp("_Name") else f"{path.stem}_{i}"
                yield name or f"{path.stem}_{i}", Chem.MolToSmiles(Chem.RemoveHs(mol)) if mol is not None else None, mol
        else:
            raise ValueError("Unsupported ligand format")


def prepare_ligands(source, output, ph, as_is=False, max_states=16):
    from rdkit import Chem
    from . import core, phprep
    if not as_is:
        check_ph(ph)
    if not 1 <= max_states <= 64:
        raise ValueError("max-states must be 1-64")
    output.mkdir(parents=True, exist_ok=True)
    report_path = output / "ligand_preparation.json"
    if report_path.exists():
        raise ValueError("Existing ligand preparation report; use a fresh output directory")
    report = []
    for index, (name, smiles, mol) in enumerate(ligand_records(source), 1):
        safe = re.sub(r"[^A-Za-z0-9_-]", "_", name)[:60]
        stem = f"L{index:05d}_{safe}"
        try:
            if not smiles:
                raise ValueError("Unreadable or missing ligand chemistry")
            base = Chem.MolFromSmiles(smiles)
            if base is None or len(Chem.GetMolFrags(base)) != 1:
                raise ValueError("Use a single connected molecule; separate salts first")
            if as_is:
                prepared = core.molecule(sdf=Chem.MolToMolBlock(mol)) if mol is not None else core.molecule(smiles=smiles)
                states = [{"index": 1, "smiles": Chem.MolToSmiles(Chem.RemoveHs(prepared)),
                           "formal_charge": Chem.GetFormalCharge(prepared), "mol": prepared}]
            else:
                states = phprep.enumerate_ligand_states(smiles, ph, max_states)
            with tempfile.TemporaryDirectory(dir=output) as temp:
                entries = []
                for state in states:
                    path = Path(temp) / f"{stem}_s{state['index']:02d}.pdbqt"
                    if (output / path.name).exists() or (output / path.with_suffix(".sdf").name).exists():
                        raise ValueError("Output collision")
                    core.write_ligand(state["mol"], path)
                    entries.append({k: v for k, v in state.items() if k != "mol"} |
                                   {"pdbqt": path.name, "sha256": campaign.sha256(path)})
                for path in Path(temp).iterdir():
                    shutil.copyfile(path, output / path.name)
            report.append({"name": name, "source_smiles": smiles, "state": "prepared", "states": entries})
            print(f"PREPARED | {name} | {len(entries)} state(s)", flush=True)
        except Exception as exc:
            report.append({"name": name, "source_smiles": smiles, "state": "failed", "error": str(exc)})
            print(f"FAILED | {name} | {exc}", flush=True)
        campaign.write_json(report_path, {"pH": None if as_is else ph, "as_is": as_is,
                            "max_states": max_states, "versions": core.versions(), "ligands": report})
    if not report:
        raise ValueError("No ligand records")
    return int(any(r["state"] == "failed" for r in report))


def grid_from_residues(receptors, residue_map, output, padding):
    if not math.isfinite(padding) or padding <= 0:
        raise ValueError("Positive finite padding required")
    rp = campaign.files(receptors)
    with Path(residue_map).open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    mapping = {r["receptor"]: r["residues"].split() for r in rows}
    if len(mapping) != len(rows) or set(mapping) != {p.name for p in rp}:
        raise ValueError("Residue map requires exactly one row per receptor")
    grids = []
    for path in rp:
        ids = set(mapping[path.name])
        found = set()
        xyz = []
        for line in path.read_text().splitlines():
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            ident = (line[21:22].strip() or "_") + ":" + line[22:26].strip() + line[26:27].strip()
            if ident in ids and line.split()[-1] not in {"H", "HD", "HS"}:
                found.add(ident)
                xyz.append([float(line[i:i+8]) for i in (30, 38, 46)])
        if not ids or found != ids or not xyz:
            raise ValueError(f"{path.name}: missing selected residues {sorted(ids - found)}")
        lo, hi = [min(v) for v in zip(*xyz)], [max(v) for v in zip(*xyz)]
        center = [(a+b)/2 for a,b in zip(lo,hi)]
        size = [b-a+2*padding for a,b in zip(lo,hi)]
        if not all(math.isfinite(x) for x in center+size) or any(x > 60 for x in size):
            raise ValueError("Invalid or oversized grid")
        grids.append([path.name, *center, *size])
    if output.exists() and len(output.read_text().splitlines()) > 1:
        raise ValueError("Grid already populated; choose another --output")
    with output.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(campaign.GRID_FIELDS)
        w.writerows(grids)
    print(f"Grid CSV: {output}; inspect dimensions before docking")
