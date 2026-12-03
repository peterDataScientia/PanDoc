"""Fetch official pinned Vina binaries for the distribution build."""
import hashlib
import runpy
from pathlib import Path
from urllib.request import urlopen, Request

root = Path(__file__).resolve().parents[1]
backend = runpy.run_path(str(root / "pandoc" / "vina_backend.py"))
out = root / "pandoc" / "_vina"
out.mkdir(exist_ok=True)
for name, size in backend["ASSETS"].values():
    dest = out / name
    with urlopen(Request(backend["BASE"] + name, headers={"User-Agent": "PanDockLab-release-build"}), timeout=90) as response:
        data = response.read(size + 1)
    if len(data) != size:
        raise RuntimeError(f"Unexpected asset length: {name}")
    dest.write_bytes(data)
    (out / (name + ".sha256")).write_text(hashlib.sha256(data).hexdigest() + "\n", encoding="ascii")
    print(name, hashlib.sha256(data).hexdigest(), flush=True)
