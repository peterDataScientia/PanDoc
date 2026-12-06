"""Persistent, local matrix docking campaigns using the existing PanDock worker."""
from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time
import uuid
from contextlib import contextmanager
from pathlib import Path

MAX_SEARCHES = 100_000
GRID_FIELDS = ("receptor", "center_x", "center_y", "center_z", "size_x", "size_y", "size_z")


def write_json(path, value):
    tmp = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(path)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def cpus():
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def files(folder):
    folder = Path(folder).resolve()
    paths = [folder] if folder.is_file() and folder.suffix.lower() == ".pdbqt" else sorted(folder.glob("*.pdbqt"), key=lambda p: p.name.casefold())
    if not paths or any(not p.is_file() or p.stat().st_size == 0 for p in paths):
        raise ValueError("Expected nonempty .pdbqt files in " + str(folder))
    if len({p.name.casefold() for p in paths}) != len(paths):
        raise ValueError("Duplicate case-insensitive file names")
    return paths


def grids(path, receptors):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        reader.fieldnames = [x.strip().lower() for x in (reader.fieldnames or [])]
        if not set(GRID_FIELDS).issubset(reader.fieldnames):
            raise ValueError("Grid CSV requires " + ",".join(GRID_FIELDS))
        result = {}
        for row in reader:
            name = row["receptor"].strip()
            matches = [p.name for p in receptors if name.casefold() in {p.name.casefold(), p.stem.casefold()}]
            if len(matches) != 1:
                continue  # Unrelated grid rows are permitted for receptor subsets.
            name = matches[0]
            if name in result:
                raise ValueError("Duplicate grid: " + name)
            values = [float(row[key]) for key in GRID_FIELDS[1:]]
            if not all(math.isfinite(x) for x in values) or not all(0 < x <= 60 for x in values[3:]):
                raise ValueError("Invalid grid: " + name)
            result[name] = values
    if set(result) != {p.name for p in receptors}:
        raise ValueError("Exactly one grid per selected receptor is required")
    return result


def create(project, receptors, ligands, grid_csv, seeds, exhaustiveness, poses, workers, threads, pairs=None):
    rp, lp = files(receptors), files(ligands)
    boxes = grids(grid_csv, rp)
    if not 1 <= len(seeds) <= 5 or len(set(seeds)) != len(seeds) or any(not 1 <= s <= 2147483647 for s in seeds):
        raise ValueError("Use 1-5 distinct positive 32-bit seeds")
    if not 1 <= exhaustiveness <= 64 or not 1 <= poses <= 20:
        raise ValueError("Exhaustiveness 1-64; poses 1-20")
    if workers < 1 or threads < 1 or workers * threads > cpus() or threads > exhaustiveness:
        raise ValueError("Workers x threads must fit available CPUs; threads <= exhaustiveness")
    selected = None
    if pairs is not None:
        with Path(pairs).open(newline="", encoding="utf-8-sig") as f:
            selected = [[r["receptor"].strip(), r["ligand"].strip()] for r in csv.DictReader(f)]
        if not selected or len(set(map(tuple, selected))) != len(selected) or any(a not in {p.name for p in rp} or b not in {p.name for p in lp} for a,b in selected):
            raise ValueError("Pairs CSV requires unique existing receptor,ligand filenames")
    total = (len(selected) if selected is not None else len(rp) * len(lp)) * len(seeds)
    if total > MAX_SEARCHES:
        raise ValueError(f"Campaign limit: {MAX_SEARCHES} searches; divide larger screens")
    root = Path(project).resolve() / ".pandock" / "campaigns" / uuid.uuid4().hex
    root.mkdir(parents=True)
    (root / "inputs").mkdir()
    (root / "tasks").mkdir()
    def snapshot(paths, prefix):
        records = []
        for i, path in enumerate(paths, 1):
            ident = f"{prefix}{i:05d}"
            dest = root / "inputs" / (ident + ".pdbqt")
            shutil.copyfile(path, dest)
            records.append({"id": ident, "name": path.name, "file": dest.name, "sha256": sha256(dest)})
        return records
    try:
        manifest = {"schema": 1, "id": root.name, "receptors": snapshot(rp, "R"),
                    "ligands": snapshot(lp, "L"), "grids": boxes, "seeds": seeds,
                    "exhaustiveness": exhaustiveness, "poses": poses, "workers": workers,
                    "threads": threads, "total": total, "created": time.time(), "pairs": selected}
        write_json(root / "manifest.json", manifest)
        write_json(root / "controller.json", {"state": "queued"})
    except BaseException:
        shutil.rmtree(root, ignore_errors=True)
        raise
    return root


def tasks(manifest):
    pairs = manifest.get("pairs")
    selected = set(map(tuple, pairs)) if pairs is not None else None
    for receptor in manifest["receptors"]:
        for ligand in manifest["ligands"]:
            if selected is not None and (receptor["name"], ligand["name"]) not in selected:
                continue
            for seed in manifest["seeds"]:
                yield f"{receptor['id']}_{ligand['id']}_{seed}", receptor, ligand, seed


def completed_rows(directory):
    try:
        status = read_json(directory / "status.json")
        if status.get("state") != "completed" or status.get("completed") != 1:
            return None
        rows = read_json(directory / "results.json")
        if not isinstance(rows, list) or not rows or not all(math.isfinite(float(r["score_kcal_mol"])) for r in rows):
            return None
        if not all((directory / r["sdf"]).is_file() and
                   (directory / r["sdf"]).with_suffix(".pdbqt").is_file() for r in rows):
            return None
        return rows
    except (OSError, ValueError, KeyError, TypeError):
        return None


@contextmanager
def controller_lock(root):
    """OS releases the exclusive lock even after a crash."""
    with (root / "controller.lock").open("a+b") as f:
        f.seek(0, 2)
        if f.tell() == 0:
            f.write(b"0")
            f.flush()
        f.seek(0)
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield
        finally:
            if os.name == "nt":
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(f, fcntl.LOCK_UN)


def active(root):
    try:
        with controller_lock(root):
            return False
    except OSError:
        return True


def status(root):
    manifest = read_json(root / "manifest.json")
    controller = read_json(root / "controller.json")
    running = active(root)
    counts = dict(completed=0, failed=0, running=0, pending=0)
    for ident, _, _, _ in tasks(manifest):
        directory = root / "tasks" / ident
        if completed_rows(directory) is not None:
            counts["completed"] += 1
        else:
            try:
                state = read_json(directory / "status.json").get("state")
            except (OSError, ValueError):
                state = None
            if state == "failed":
                counts["failed"] += 1
            elif state in ("queued", "running") and running:
                counts["running"] += 1
            else:
                counts["pending"] += 1
    state = controller["state"]
    if not running and state == "running":
        state = "interrupted"
    if not running and state == "queued" and (root / "launch.json").is_file():
        from .jobs import _worker_alive
        try:
            if not _worker_alive(int(read_json(root / "launch.json")["pid"])):
                state = "interrupted"
        except (OSError, ValueError, KeyError):
            state = "interrupted"
    details = []
    for ident, receptor, ligand, seed in tasks(manifest):
        try:
            path = root / "tasks" / ident
            info = read_json(path / "status.json")
            if running and info.get("state") == "running":
                details.append({"task": ident, "receptor": receptor["name"], "ligand": ligand["name"], "seed": seed, **info})
        except (OSError, ValueError):
            pass
    end = controller.get("finished", time.time())
    return {"id": root.name, "state": state, "total": manifest["total"],
            "elapsed_seconds": max(0, end - controller.get("started", manifest["created"])),
            "details": details, **counts}


def command(*args):
    if getattr(sys, "frozen", False):
        return [sys.executable, *args]
    return [sys.executable, "-m", "pandoc.cli", *args]


def launch(root):
    if active(root):
        raise ValueError("Campaign already running")
    (root / "launch.json").unlink(missing_ok=True)
    write_json(root / "controller.json", {"state": "queued"})
    flags = (getattr(subprocess, "DETACHED_PROCESS", 0) |
             getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0))
    kwargs = {"creationflags": flags} if os.name == "nt" else {"start_new_session": True}
    with (root / "controller.log").open("a", encoding="utf-8") as log:
        process = subprocess.Popen(command("_run", str(root)), stdin=subprocess.DEVNULL,
                                   stdout=log, stderr=log, **kwargs)
    write_json(root / "launch.json", {"pid": process.pid})
    return process.pid


def run_search(root, manifest, task):
    ident = task[0]
    directory = root / "tasks" / ident
    if completed_rows(directory) is not None:
        return
    directory.mkdir(exist_ok=True)
    # Independent task process owns its lock even if the controller crashes.
    with (directory / "worker.log").open("a", encoding="utf-8") as log:
        code = subprocess.run(command("_task", str(root), ident), stdin=subprocess.DEVNULL,
                              stdout=log, stderr=log).returncode
    if code and not active(directory) and completed_rows(directory) is None:
        try:
            state = read_json(directory / "status.json")
        except (OSError, ValueError):
            state = {}
        if state.get("state") != "failed":
            write_json(directory / "status.json", {"state": "failed", "completed": 0,
                        "error": f"Task process exit {code}; inspect worker.log"})


def execute_task(root, ident):
    from .worker import run as worker_run
    root = Path(root).resolve()
    manifest = read_json(root / "manifest.json")
    parts = ident.split("_")
    if len(parts) != 3:
        raise ValueError("Unknown task")
    receptor = next((r for r in manifest["receptors"] if r["id"] == parts[0]), None)
    ligand = next((l for l in manifest["ligands"] if l["id"] == parts[1]), None)
    seed = int(parts[2])
    if receptor is None or ligand is None or seed not in manifest["seeds"] or ident != f"{receptor['id']}_{ligand['id']}_{seed}" or (manifest.get("pairs") is not None and [receptor["name"], ligand["name"]] not in manifest["pairs"]):
        raise ValueError("Unknown task")
    directory = root / "tasks" / ident
    directory.mkdir(exist_ok=True)
    with controller_lock(directory):
        if completed_rows(directory) is not None or (root / "cancel.request").exists():
            return 0
        for p in directory.iterdir():
            if p.is_file() and p.name not in {"worker.log", "controller.lock"}:
                p.unlink()
        box = manifest["grids"][receptor["name"]]
        config = {"receptor": str(root / "inputs" / receptor["file"]),
                  "ligands": [{"id": ligand["id"], "name": ligand["name"],
                               "path": str(root / "inputs" / ligand["file"])}],
                  "center": box[:3], "size": box[3:], "seeds": [seed],
                  "exhaustiveness": manifest["exhaustiveness"], "poses": manifest["poses"],
                  "cpu": manifest["threads"], "reference": None}
        write_json(directory / "config.json", config)
        write_json(directory / "status.json", {"state": "queued", "completed": 0})
        worker_run(directory)
        return 0 if completed_rows(directory) is not None else 1


def run(root):
    root = Path(root).resolve()
    with controller_lock(root):
        manifest = read_json(root / "manifest.json")
        try:
            if any(active(p) for p in (root / "tasks").iterdir() if p.is_dir()):
                raise ValueError("Previous task processes are still running; wait until they finish before resuming")
            if manifest["workers"] * manifest["threads"] > cpus():
                raise ValueError("Campaign CPU allocation exceeds this machine")
            for item in manifest["receptors"] + manifest["ligands"]:
                if sha256(root / "inputs" / item["file"]) != item["sha256"]:
                    raise ValueError("Input checksum mismatch: " + item["name"])
            write_json(root / "controller.json", {"state": "running", "started": time.time()})
            remaining = (t for t in tasks(manifest) if completed_rows(root / "tasks" / t[0]) is None)
            # Bound in-flight work rather than scheduling the entire matrix.
            with concurrent.futures.ThreadPoolExecutor(max_workers=manifest["workers"]) as pool:
                inflight = set()
                while True:
                    while len(inflight) < manifest["workers"] and not (root / "cancel.request").exists():
                        task = next(remaining, None)
                        if task is None:
                            break
                        inflight.add(pool.submit(run_search, root, manifest, task))
                    if not inflight:
                        break
                    done, inflight = concurrent.futures.wait(inflight, return_when=concurrent.futures.FIRST_COMPLETED)
                    for future in done:
                        future.result()
            counts = status_unlocked(root, manifest)
            final = "completed" if counts == manifest["total"] else (
                "cancelled" if (root / "cancel.request").exists() else "partial")
            write_json(root / "controller.json", {"state": final, "started": read_json(root / "controller.json").get("started"), "finished": time.time()})
            return 0 if final == "completed" else 1
        except Exception as exc:
            write_json(root / "controller.json", {"state": "failed", "error": str(exc)})
            raise


def status_unlocked(root, manifest):
    return sum(completed_rows(root / "tasks" / ident) is not None for ident, *_ in tasks(manifest))


def export(root):
    manifest = read_json(root / "manifest.json")
    out = root / "results.csv"
    temp = root / ("results." + uuid.uuid4().hex + ".tmp")
    fields = ["receptor", "ligand", "seed", "rank", "score_kcal_mol", "pdbqt", "sdf", "task_id"]
    count = 0
    with temp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for ident, receptor, ligand, seed in tasks(manifest):
            directory = root / "tasks" / ident
            for row in completed_rows(directory) or []:
                sdf = directory / row["sdf"]
                writer.writerow({"receptor": receptor["name"], "ligand": ligand["name"],
                                 "seed": seed, "rank": row["rank"], "score_kcal_mol": row["score_kcal_mol"],
                                 "pdbqt": str(sdf.with_suffix(".pdbqt").relative_to(root)),
                                 "sdf": str(sdf.relative_to(root)), "task_id": ident})
                count += 1
    temp.replace(out)
    return out, count
