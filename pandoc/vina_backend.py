"""Resolve the pinned upstream Vina executable without changing search settings."""
import hashlib
import importlib.util
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path
from urllib.request import urlopen

VERSION = "1.2.7"
BASE = "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/"
# Exact byte lengths from the official release asset API. Upstream did not publish digests.
ASSETS = {
    ("Linux", "x86_64"): ("vina_1.2.7_linux_x86_64", 4056088),
    ("Linux", "aarch64"): ("vina_1.2.7_linux_aarch64", 4414616),
    ("Darwin", "x86_64"): ("vina_1.2.7_mac_x86_64", 1215392),
    ("Darwin", "aarch64"): ("vina_1.2.7_mac_aarch64", 1171704),
    ("Windows", "x86_64"): ("vina_1.2.7_win.exe", 1233920),
}

def resolve():
    """Return executable path, or None when installed Python bindings are used."""
    override = os.environ.get("PANDOC_VINA_EXE")
    if override:
        return override
    if importlib.util.find_spec("vina") is not None and os.name != "nt":
        return None
    system = platform.system()
    machine = platform.machine().lower()
    machine = {"amd64": "x86_64", "arm64": "aarch64"}.get(machine, machine)
    if system == "Windows":
        existing = shutil.which("vina.exe")
        if existing:
            return existing
    asset = ASSETS.get((system, machine))
    if not asset:
        raise RuntimeError("Unsupported native Vina platform; set PANDOC_VINA_EXE explicitly.")
    name, size = asset
    # Prefer release-bundled assets; otherwise require an explicitly installed engine.
    bundled = Path(__file__).resolve().parent / "_vina" / name
    if bundled.is_file():
        manifest = bundled.parent / (name + ".sha256")
        if not manifest.is_file():
            raise RuntimeError("Bundled Vina checksum missing")
        expected = manifest.read_text(encoding="ascii").strip()
        if bundled.stat().st_size != size or hashlib.sha256(bundled.read_bytes()).hexdigest() != expected:
            raise RuntimeError("Bundled Vina integrity check failed")
        # Wheel extraction may drop executable permissions. Copy to a user cache atomically.
        cache = Path(os.environ.get("PANDOCKLAB_CACHE", str(Path.home() / ".cache" / "pandocklab"))) / VERSION
        cache.mkdir(parents=True, exist_ok=True)
        target = cache / name
        if not target.is_file() or hashlib.sha256(target.read_bytes()).hexdigest() != expected:
            fd, tmp = tempfile.mkstemp(dir=cache)
            os.close(fd)
            try:
                shutil.copyfile(bundled, tmp)
                os.chmod(tmp, 0o700)
                os.replace(tmp, target)
            finally:
                Path(tmp).unlink(missing_ok=True)
        if os.name != "nt":
            target.chmod(0o700)
        return str(target)
    existing = shutil.which("vina")
    if existing:
        return existing
    raise RuntimeError("No bundled Vina found. Install official Vina 1.2.7 or set PANDOC_VINA_EXE; source checkouts can run python scripts/vendor_vina.py.")
