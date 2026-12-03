"""Extend the generated onedir PyInstaller spec with a shared console EXE."""
from pathlib import Path
import re

spec = Path("PanDoc.spec")
source = spec.read_text(encoding="utf-8")
start = source.index("exe = EXE(")
end = source.index("coll = COLLECT(", start)
block = source[start:end].strip()
console = block.replace("exe = EXE(", "cli_exe = EXE(", 1)
console, n1 = re.subn(r"name=['\"]PanDoc['\"]", "name='pandock'", console, count=1)
console, n2 = re.subn(r"console=False", "console=True", console, count=1)
if (n1, n2) != (1, 1):
    raise RuntimeError("Unexpected PyInstaller spec structure")
collect = source[end:]
collect, n3 = re.subn(r"(COLLECT\(\s*exe,)", r"\1\n    cli_exe,", collect, count=1)
if n3 != 1:
    raise RuntimeError("Cannot attach shared console executable")
spec.write_text(source[:end] + console + "\n" + collect, encoding="utf-8")
