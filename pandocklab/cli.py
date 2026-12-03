"""Console entry point."""
import argparse
import json
from pathlib import Path
from importlib.metadata import version
from .local import dock, batch

def main():
    parser = argparse.ArgumentParser(prog="pandocklab")
    parser.add_argument("--version", action="version", version=version("pandocklab"))
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("dock", "batch"):
        p = commands.add_parser(name)
        if name == "dock":
            p.add_argument("--receptor", required=True)
            p.add_argument("--ligand", required=True)
        else:
            p.add_argument("--receptors", required=True, type=Path)
            p.add_argument("--ligands", required=True, type=Path)
            p.add_argument("--workers", type=int, default=1)
        p.add_argument("--center", nargs=3, type=float, required=True)
        p.add_argument("--size", nargs=3, type=float, required=True)
        p.add_argument("--output", required=True)
        p.add_argument("--cpu", type=int, default=1)
        p.add_argument("--seed", type=int, default=42)
        p.add_argument("--exhaustiveness", type=int, default=8)
        p.add_argument("--poses", type=int, default=9)
    args = vars(parser.parse_args())
    command = args.pop("command")
    try:
        if command == "dock":
            rows = dock(**args)
        else:
            args["receptors"] = args["receptors"].glob("*.pdbqt")
            args["ligands"] = args["ligands"].glob("*.pdbqt")
            rows = batch(**args)
        print(json.dumps(rows, indent=2))
        return int(any(r.get("state") == "failed" for r in rows))
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, f"pandocklab: {exc}\n")

if __name__ == "__main__":
    raise SystemExit(main())
