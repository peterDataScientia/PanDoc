"""Local docking with the existing PanDockLab worker."""
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def _input(path):
    p = Path(path).resolve(strict=True)
    if not p.is_file() or p.suffix.lower() != ".pdbqt":
        raise ValueError(f"Expected a prepared PDBQT file: {p}")
    return str(p)

def dock(receptor, ligand, *, center, size, output, cpu=1, seed=42,
         exhaustiveness=8, poses=9):
    """Run one prepared receptor/ligand pair locally; return actual pose rows."""
    from pandoc.core import validate_config
    receptor, ligand = _input(receptor), _input(ligand)
    if cpu < 1:
        raise ValueError("cpu must be positive")
    config = dict(receptor=receptor, ligands=[dict(id="ligand", name=Path(ligand).stem,
                  path=ligand)], center=list(center), size=list(size), cpu=cpu,
                  seeds=[seed], exhaustiveness=exhaustiveness, poses=poses)
    validate_config(config)
    directory = Path(output).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "config.json").write_text(json.dumps(config, indent=2))
    with (directory / "worker.log").open("w") as log:
        proc = subprocess.run([sys.executable, "-m", "pandoc.worker", str(directory)],
                              stdout=log, stderr=subprocess.STDOUT)
    status_path = directory / "status.json"
    status = json.loads(status_path.read_text()) if status_path.exists() else {}
    if proc.returncode or status.get("state") != "completed":
        raise RuntimeError(f"Docking failed: {status.get('error', 'see worker.log')} ({directory})")
    return json.loads((directory / "results.json").read_text())

def batch(receptors, ligands, *, center, size, output, workers=1, cpu=1,
          seed=42, exhaustiveness=8, poses=9):
    """Cartesian product of prepared files; record successes and failures."""
    receptors = sorted({_input(p) for p in receptors})
    ligands = sorted({_input(p) for p in ligands})
    if not receptors or not ligands or workers < 1 or cpu < 1:
        raise ValueError("Nonempty inputs and positive workers/cpu required")
    try:
        available = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        available = os.cpu_count() or 1
    if workers * cpu > available:
        raise ValueError(f"workers * cpu exceeds available CPUs ({available})")
    # Different receptors may require different boxes; supply a mapping by absolute path.
    from collections.abc import Mapping
    jobs = []
    for r in receptors:
        for l in ligands:
            c = center[r] if isinstance(center, Mapping) else center
            s = size[r] if isinstance(size, Mapping) else size
            jobs.append((r, l, c, s))
    root = Path(output).resolve()
    root.mkdir(parents=True, exist_ok=False)
    def execute(item):
        i, (r, l, c, s) = item
        job = root / f"job_{i:08d}"
        row = dict(receptor=r, ligand=l, directory=job.name)
        try:
            results = dock(r, l, center=c, size=s, output=job, cpu=cpu,
                           seed=seed, exhaustiveness=exhaustiveness, poses=poses)
            return dict(row, state="completed", best_score_kcal_mol=min(x["score_kcal_mol"] for x in results), error="")
        except Exception as exc:
            return dict(row, state="failed", best_score_kcal_mol=None, error=str(exc))
    rows = []
    with (root / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["receptor","ligand","directory","state","best_score_kcal_mol","error"])
        writer.writeheader()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for row in pool.map(execute, enumerate(jobs, 1)):
                rows.append(row)
                writer.writerow(row)
                f.flush()
    return rows
