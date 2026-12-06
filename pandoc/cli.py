"""PanDockLab CLI: prepared PDBQT matrix screening, no server required."""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

from . import campaign


def version():
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parents[1]))
    if (base / "desktop" / "VERSION").is_file():
        return (base / "desktop" / "VERSION").read_text().strip()
    from importlib.metadata import version as distribution_version
    return distribution_version("pandocklab")


def project_root(value):
    root = Path(value).resolve()
    if not (root / ".pandock").is_dir():
        raise ValueError("Not a PanDock project. Use pandock init, then cd into the project.")
    return root


def select(root, ident):
    dirs = sorted((root / ".pandock" / "campaigns").glob("*/manifest.json"),
                  key=lambda p: campaign.read_json(p)["created"], reverse=True)
    if ident:
        dirs = [p for p in dirs if p.parent.name == ident]
    if not dirs:
        raise ValueError("No matching campaign")
    return dirs[0].parent


def report(data):
    print(f"{data['id']} | {data['state'].upper()} | {data['completed']}/{data['total']} complete | "
          f"{data['running']} running | {data['failed']} failed | {data['pending']} pending | {data.get('elapsed_seconds', 0):.0f}s elapsed", flush=True)
    for task in data.get("details", []):
        print(f"  {task['receptor']} / {task['ligand']} / seed {task['seed']} | {task.get('stage', 'running')} | {task.get('vina_percent', 'unavailable')}%")


def main(argv=None):
    # Internal worker entrypoints are intentionally absent from public help.
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in {"_run", "_task"}:
        try:
            if argv[0] == "_run" and len(argv) == 2:
                return campaign.run(argv[1])
            if argv[0] == "_task" and len(argv) == 3:
                return campaign.execute_task(argv[1], argv[2])
            raise ValueError("Invalid internal worker invocation")
        except Exception as exc:
            print("PanDockLab worker: " + str(exc), file=sys.stderr)
            return 1
    parser = argparse.ArgumentParser(prog="pandock", description="PanDockLab molecular preparation and local matrix docking")
    parser.add_argument("--version", action="version", version="PanDockLab " + version())
    parser.add_argument("--project", default=".", help="Project directory (default current directory)")
    sub = parser.add_subparsers(dest="action", required=True)
    init = sub.add_parser("init", help="Create project folders and grid CSV template")
    init.add_argument("directory")
    inspect = sub.add_parser("inspect", help="Inspect PDB/mmCIF structures and write QC reports")
    inspect.add_argument("--input", required=True)
    inspect.add_argument("--output", default="inspection")
    prep = sub.add_parser("prepare", help="Prepare receptors and ligands")
    kinds = prep.add_subparsers(dest="kind", required=True)
    rec = kinds.add_parser("receptors", help="Analyze structures and predict protonation for review")
    rec.add_argument("--input", required=True)
    rec.add_argument("--output", default="proteins")
    rec.add_argument("--ph", type=float, required=True)
    rec.add_argument("--repair", action="store_true", help="Repair missing heavy atoms, not missing loops")
    rec.add_argument("--protein-only", action="store_true", help="Explicitly exclude every nonprotein component")
    rec.add_argument("--alternate", help="Reviewed alternate-conformer preference")
    lig = kinds.add_parser("ligands", help="Prepare CSV/SMI/SDF ligands with Meeko")
    lig.add_argument("--input", required=True)
    lig.add_argument("--output", default="ligands")
    mode = lig.add_mutually_exclusive_group(required=True)
    mode.add_argument("--ph", type=float, help="Enumerate ligand microstates at pH")
    mode.add_argument("--as-is", action="store_true", help="Keep supplied chemical state")
    lig.add_argument("--max-states", type=int, default=16)
    review = sub.add_parser("review", help="Finalize receptors after reviewing protonation CSV files")
    review.add_argument("--output", default="proteins")
    review.add_argument("--approve", action="store_true", required=True, help="Confirm reviewed residue states")
    review.add_argument("--histidine", choices=["HID", "HIE", "HIP"], help="Explicit policy for blank HIS choices only")
    grid = sub.add_parser("grid", help="Create receptor-specific grids from mapped binding-site residues")
    grid.add_argument("--receptors", default="proteins")
    gm = grid.add_mutually_exclusive_group(required=True)
    gm.add_argument("--residue-map")
    gm.add_argument("--from-native", nargs="?", const="native_sdf")
    grid.add_argument("--output", default="grids.csv")
    grid.add_argument("--padding", type=float, default=5.0)
    submit = sub.add_parser("submit", help="Submit every receptor x ligand x seed")
    submit.add_argument("--receptors", default="proteins")
    submit.add_argument("--ligands", default="ligands")
    submit.add_argument("--grids", default="grids.csv")
    submit.add_argument("--workers", type=int, default=1)
    submit.add_argument("--threads", type=int, default=1)
    submit.add_argument("--exhaustiveness", type=int, default=8)
    submit.add_argument("--poses", type=int, default=9)
    submit.add_argument("--seeds", type=int, nargs="+", default=[2026])
    submit.add_argument("--foreground", action="store_true")
    sub.add_parser("jobs", help="List project campaigns")
    for name in ("status", "watch", "results", "resume", "cancel"):
        p = sub.add_parser(name, help={"status":"Show campaign status","watch":"Monitor campaign progress","results":"Export scores and pose paths","resume":"Retry incomplete searches","cancel":"Stop scheduling new searches"}[name])
        p.add_argument("id", nargs="?", help="Campaign ID; defaults to newest")
        if name == "resume":
            p.add_argument("--foreground", action="store_true")
    fetch = sub.add_parser("fetch", help="Download PDB or PubChem records")
    fetch.add_argument("source", choices=["pdb", "pubchem"])
    fetch.add_argument("ids", nargs="+")
    fetch.add_argument("--name")
    native = kinds.add_parser("native", help="Extract reviewed native ligand residues using CCD")
    native.add_argument("--input", default="structures")
    native.add_argument("--map", required=True)
    native.add_argument("--output", default="native_sdf")
    native.add_argument("--alternate", default="A")
    rec.add_argument("--chain", nargs="+")
    rec.add_argument("--retain-cofactors", nargs="+")
    rec.add_argument("--heme-coordination", "--heme-coordination-residue", dest="heme_coordination_residue", help="auto or reviewed chain:residue for rigid HEM/Vina preparation")
    submit.add_argument("--pairs")
    redock = sub.add_parser("redock", parents=[], help="Submit explicit native receptor–ligand pairs")
    for action in submit._actions:
        if action.dest != "help":
            redock._add_action(action)
    validation = sub.add_parser("validate", help="Calculate fixed-frame symmetry-aware RMSD")
    validation.add_argument("id", nargs="?")
    validation.add_argument("--reference", default="native_sdf")
    validation.add_argument("--rmsd-cutoff", type=float, default=2.0)
    results_parser = sub.choices["results"]
    results_parser.add_argument("--all", action="store_true")
    results_parser.add_argument("--output", default="results_all.csv")
    args = parser.parse_args(argv)
    try:
        if args.action == "init":
            root = Path(args.directory).resolve()
            for folder in ("proteins", "ligands", "structures", "compounds", ".pandock/campaigns"):
                (root / folder).mkdir(parents=True, exist_ok=True)
            grid = root / "grids.csv"
            if not grid.exists():
                grid.write_text(",".join(campaign.GRID_FIELDS) + "\n", encoding="utf-8")
            print("Project: " + str(root))
            print("Add original structures and compounds, or prepared PDBQT files. Run pandock --help for the preparation-to-docking workflow.")
            return 0
        root = project_root(args.project)
        from . import cli_workflow as workflow
        if args.action == "fetch":
            workflow.fetch(root, args.source, args.ids, args.name)
            return 0
        if args.action == "validate":
            return workflow.validate(select(root, args.id), root / args.reference, args.rmsd_cutoff)
        if args.action == "results" and args.all:
            workflow.export_all(root, root / args.output)
            return 0
        if args.action in {"inspect", "prepare", "review", "grid"}:
            from . import cli_prepare as prep
            if args.action == "inspect":
                prep.inspect(root / args.input, root / args.output)
                return 0
            if args.action == "prepare":
                if args.kind == "native":
                    workflow.native(root / args.input, root / args.map, root / args.output, args.alternate)
                    return 0
                if args.kind == "receptors":
                    return prep.analyze_receptors(root / args.input, root / args.output,
                                                  args.ph, args.repair, args.protein_only, args.alternate, args.chain, args.retain_cofactors, args.heme_coordination_residue)
                return prep.prepare_ligands(root / args.input, root / args.output,
                                            args.ph, args.as_is, args.max_states)
            if args.action == "review":
                return prep.finish_receptors(root / args.output, args.histidine)
            if args.action == "grid":
                if args.from_native:
                    workflow.grid_native(root / args.receptors, root / args.from_native, root / args.output, args.padding)
                    return 0
                prep.grid_from_residues(root / args.receptors, root / args.residue_map,
                                        root / args.output, args.padding)
                return 0
        if args.action in {"submit", "redock"}:
            if args.action == "redock" and not args.pairs:
                raise ValueError("redock requires --pairs CSV (receptor,ligand)")
            job = campaign.create(root, root / args.receptors, root / args.ligands, root / args.grids,
                                  args.seeds, args.exhaustiveness, args.poses, args.workers, args.threads, root / args.pairs if args.pairs else None)
            report(campaign.status(job))
            print("Campaign directory: " + str(job), flush=True)
            if args.foreground:
                return campaign.run(job)
            print("Controller PID: " + str(campaign.launch(job)))
            return 0
        if args.action == "jobs":
            for item in sorted((root / ".pandock" / "campaigns").glob("*/manifest.json")):
                report(campaign.status(item.parent))
            return 0
        job = select(root, args.id)
        if args.action == "status":
            report(campaign.status(job))
        elif args.action == "watch":
            while True:
                data = campaign.status(job)
                report(data)
                if data["state"] not in {"queued", "running"}:
                    return 0 if data["state"] == "completed" else 1
                time.sleep(2)
        elif args.action == "results":
            path, count = campaign.export(job)
            report(campaign.status(job))
            print(f"{count} pose rows | {path}")
        elif args.action == "cancel":
            (job / "cancel.request").touch()
            print("Cancellation requested; active searches finish, no new searches start.")
        elif args.action == "resume":
            if campaign.active(job):
                raise ValueError("Campaign is already running")
            (job / "cancel.request").unlink(missing_ok=True)
            if args.foreground:
                return campaign.run(job)
            print("Controller PID: " + str(campaign.launch(job)))
        return 0
    except KeyboardInterrupt:
        print("Interrupted. Inspect campaign status before resuming.", file=sys.stderr)
        return 130
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        print("PanDockLab: " + str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
