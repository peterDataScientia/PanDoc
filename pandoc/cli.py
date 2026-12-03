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
    return (base / "desktop" / "VERSION").read_text().strip()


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
          f"{data['running']} running | {data['failed']} failed | {data['pending']} pending", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pandock", description="PanDockLab local matrix docking")
    parser.add_argument("--version", action="version", version="PanDockLab " + version())
    parser.add_argument("--project", default=".", help="Project directory (default current directory)")
    sub = parser.add_subparsers(dest="action", required=True)
    init = sub.add_parser("init", help="Create project folders and grid CSV template")
    init.add_argument("directory")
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
        p = sub.add_parser(name)
        p.add_argument("id", nargs="?", help="Campaign ID; defaults to newest")
        if name == "resume":
            p.add_argument("--foreground", action="store_true")
    run = sub.add_parser("_run", help=argparse.SUPPRESS)
    run.add_argument("root")
    task = sub.add_parser("_task", help=argparse.SUPPRESS)
    task.add_argument("root")
    task.add_argument("id")
    args = parser.parse_args(argv)
    try:
        if args.action == "_run":
            return campaign.run(args.root)
        if args.action == "_task":
            return campaign.execute_task(args.root, args.id)
        if args.action == "init":
            root = Path(args.directory).resolve()
            for folder in ("proteins", "ligands", ".pandock/campaigns"):
                (root / folder).mkdir(parents=True, exist_ok=True)
            grid = root / "grids.csv"
            if not grid.exists():
                grid.write_text(",".join(campaign.GRID_FIELDS) + "\n", encoding="utf-8")
            print("Project: " + str(root))
            print("Add prepared PDBQT files and one grid row per receptor, then cd into the project.")
            return 0
        root = project_root(args.project)
        if args.action == "submit":
            job = campaign.create(root, root / args.receptors, root / args.ligands, root / args.grids,
                                  args.seeds, args.exhaustiveness, args.poses, args.workers, args.threads)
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
